"""End-to-end (real scripts, no container) run of the patient-level chain on the fixtures.

The pipeline wiring of patient-level mode (N5) is:

    per-tumor MAF -> MAF_NORMALISE_CHROM -> PATIENT_UNION_MAF
      -> GENERATE_MUTATED_PEPTIDES (one per patient, on the union MAF)
      -> PEPTIDE_RENAME_IDS (with that same union MAF) -> netMHC -> PEPTIDE_RESTORE_IDS
      -> every view's generate_input.py, with that same union MAF

These tests run that chain's SCRIPTS on tests/fixtures/multisample/{s1,s2,s3}.maf (the stub
pipeline test cannot: generateMutFasta and netMHCpan need their containers), with a stand-in
for generateMutFasta (one FASTA record per MAF row, header = the legacy identifier) and for
netMHCpan (one TSV row per record). What is asserted is the property the wiring exists for:
the neoantigens of a variant private to ONE tumor are in every view's inputs, and the legacy
ids the peptide step emits are the ones generate_input.py computes from the same union MAF.
"""

import os
import pathlib
import subprocess
import sys

import pytest

HERE = pathlib.Path(__file__).parent
BIN = HERE.parent.parent / "bin"
FIXTURES = HERE.parent / "fixtures" / "multisample"
sys.path.insert(0, str(BIN))
import rename_peptide_ids as rp  # noqa: E402

# PhyloWGS create_phylowgs_inputs.py is_good_chrom(): bare 1-22, X, Y only (N2b).
PHYLOWGS_CHROMS = {str(i) for i in range(1, 23)} | {"X", "Y"}


def run(*argv):
    # bin/ on PYTHONPATH because the scripts import each other exactly as they do in the
    # container (the pipeline puts the module binaries directory on PATH).
    env = dict(os.environ, PYTHONPATH=str(BIN))
    return subprocess.run([sys.executable, "-s", *[str(a) for a in argv]],
                          capture_output=True, text=True, env=env)


def union(tmp_path, mafs, patient="patientX"):
    out = tmp_path / f"{patient}.union.maf"
    metrics = tmp_path / f"{patient}.union_metrics.tsv"
    res = run(BIN / "union_maf.py", "--mafs", *mafs, "--patient", patient,
              "--out", out, "--metrics", metrics)
    assert res.returncode == 0, res.stderr
    return out, dict(ln.split("\t", 1) for ln in metrics.read_text().splitlines()[1:])


def mut_fasta_from_maf(maf, out):
    """Stand-in for generateMutFasta: one MUT record per MAF row, legacy header."""
    rows = rp.read_maf(maf)
    lines = []
    for i, r in enumerate(rows):
        lines.append(f">{rp.legacy_key(r)}_M")
        lines.append("AAAAAAAAA" + "ACDEFGHIK"[i % 9])
    pathlib.Path(out).write_text("\n".join(lines) + "\n")
    return rows


def fake_netmhc_tsv(fasta, out):
    """Stand-in for netMHCpan + FORMATNETMHCPAN: one row per FASTA record, Identity column."""
    records = rp.read_fasta(fasta)
    lines = ["\t".join(["pos", "HLA", "peptide", "Identity", "Aff(nM)"])]
    for pos, (ident, seq) in enumerate(records):
        lines.append("\t".join([str(pos), "HLA-A*02:01", seq[:9], ident, "100.0"]))
    pathlib.Path(out).write_text("\n".join(lines) + "\n")
    return [ident for ident, _ in records]


def peptide_chain(tmp_path, maf, tag):
    """rename -> (fake netMHC) -> restore; returns the Identity values generate_input would see."""
    fasta = tmp_path / f"{tag}.MUT.sequences.fa"
    mut_fasta_from_maf(maf, fasta)
    renamed = tmp_path / f"{tag}.renamed.fa"
    sidecar = tmp_path / f"{tag}.peptide_ids.tsv"
    collisions = tmp_path / f"{tag}.peptide_id_collisions.tsv"
    res = run(BIN / "rename_peptide_ids.py", "--fasta", fasta, "--maf", maf,
              "--out-fasta", renamed, "--sidecar", sidecar, "--collisions", collisions,
              "--fail-on-collision")
    assert res.returncode == 0, res.stderr + res.stdout
    tsv = tmp_path / f"{tag}.MUT.PAN.tsv"
    new_ids = fake_netmhc_tsv(renamed, tsv)
    assert all(i.startswith("V") for i in new_ids), new_ids[:3]
    restored = tmp_path / f"{tag}.restored.tsv"
    res = run(BIN / "restore_peptide_ids.py", "--tsv", tsv, "--sidecar", sidecar,
              "--out", restored)
    assert res.returncode == 0, res.stderr + res.stdout
    identities = [ln.split("\t")[3] for ln in restored.read_text().splitlines()[1:]]
    return identities, sidecar


def legacy_ids_of_private_variants(primary, others):
    """Legacy MUT ids of the variants only the primary MAF carries."""
    other_keys = set()
    for path in others:
        other_keys |= {rp.variant_of(r) for r in rp.read_maf(path)}
    return {rp.legacy_key(r) + "_M" for r in rp.read_maf(primary)
            if rp.variant_of(r) not in other_keys}


def test_private_variant_neoantigens_present_in_every_view(tmp_path):
    """A variant only the primary called is in the union inputs every view is given.

    Contrast (the bug the union MAF fixes): a view fed its OWN tumor's MAF has no peptide,
    and so no netMHC row and no neoantigen, for those variants.
    """
    mafs = [FIXTURES / "s1.maf", FIXTURES / "s2.maf", FIXTURES / "s3.maf"]
    union_maf, metrics = union(tmp_path, mafs, "patientU")
    assert metrics["n_annotation_conflicts"] == "0"
    assert metrics["n_private_per_tumor"].split(",")[0] != "0"

    private = legacy_ids_of_private_variants(mafs[0], mafs[1:])
    assert private, "fixture no longer has a primary-private variant"

    union_ids, _sidecar = peptide_chain(tmp_path, union_maf, "union")
    # Every view of the patient is handed THIS one file (one netMHC run per patient), so
    # whatever is in it is in every view's generate_input input.
    assert private <= set(union_ids)

    for later in mafs[1:]:
        own_ids, _ = peptide_chain(tmp_path, later, f"own_{later.stem}")
        assert not (private & set(own_ids)), (
            f"{later.name}: a per-tumor netMHC run cannot carry the primary's private variants")


def test_chr_prefixed_maf_reaches_the_peptide_step_as_bare_ids(tmp_path):
    """Review Focus 2: a chr-prefixed tumor MAF ends up with bare, PhyloWGS-shaped ids.

    normalise -> union -> rename gives exactly the ids of the already-bare fixture, so the
    peptide step and generate_input (which keys on the union MAF) cannot disagree.
    """
    chr_maf = tmp_path / "s1_chr.maf"
    lines = (FIXTURES / "s1.maf").read_text().splitlines()
    head = lines[0].split("\t")
    ci = head.index("Chromosome")
    out = [lines[0]]
    for ln in lines[1:]:
        cells = ln.split("\t")
        cells[ci] = "chr" + cells[ci]
        out.append("\t".join(cells))
    chr_maf.write_text("\n".join(out) + "\n")

    normalised = tmp_path / "s1_chr.normalised.maf"
    res = run(BIN / "normalise_maf_chrom.py", "--maf", chr_maf, "--out", normalised,
              "--metrics", tmp_path / "s1_chr.chrom_metrics.tsv")
    assert res.returncode == 0, res.stderr

    # what PhyloWGS gets: is_good_chrom accepts bare names only, so a chr-prefixed row would be
    # dropped from the joint fit entirely and no tree would ever name that ssm.
    norm_chroms = {r["Chromosome"] for r in rp.read_maf(normalised)}
    assert norm_chroms <= PHYLOWGS_CHROMS, f"MAF_NORMALISE_CHROM left {sorted(norm_chroms - PHYLOWGS_CHROMS)}"

    union_chr, _ = union(tmp_path, [normalised, FIXTURES / "s2.maf"], "patientC")
    union_bare, _ = union(tmp_path, [FIXTURES / "s1.maf", FIXTURES / "s2.maf"], "patientB")

    chroms = {r["Chromosome"] for r in rp.read_maf(union_chr)}
    assert chroms <= PHYLOWGS_CHROMS, f"not PhyloWGS-shaped: {sorted(chroms - PHYLOWGS_CHROMS)}"

    ids_chr, _ = peptide_chain(tmp_path, union_chr, "chr")
    ids_bare, _ = peptide_chain(tmp_path, union_bare, "bare")
    assert ids_chr == ids_bare
    # and the ids are the ones generate_input computes from the same union MAF
    assert set(ids_chr) == {rp.legacy_key(r) + "_M" for r in rp.read_maf(union_chr)}


def test_collision_in_the_union_fails_the_peptide_step(tmp_path):
    """Two variants sharing a legacy id fail the rename (and so the run), never silently."""
    rows = rp.read_maf(FIXTURES / "s1.maf")
    head = (FIXTURES / "s1.maf").read_text().splitlines()[0].split("\t")
    victim = dict(rows[0])
    # Same legacy key, different variant: keep chrom/class, shift position by 100 kb in a way
    # that leaves every legacy-key component equal (first two digits, digit sum, last two).
    pos = str(victim["Start_Position"])
    twin = dict(victim)
    twin["Start_Position"] = pos[0:2] + pos[2:-2][::-1] + pos[-2:]
    assert rp.legacy_key(twin) == rp.legacy_key(victim)
    assert rp.variant_of(twin) != rp.variant_of(victim)

    maf = tmp_path / "collide.maf"
    body = ["\t".join(head)]
    for r in [victim, twin] + rows[1:5]:
        body.append("\t".join(str(r.get(c, "")) for c in head))
    maf.write_text("\n".join(body) + "\n")

    fasta = tmp_path / "collide.MUT.sequences.fa"
    mut_fasta_from_maf(maf, fasta)
    res = run(BIN / "rename_peptide_ids.py", "--fasta", fasta, "--maf", maf,
              "--out-fasta", tmp_path / "o.fa", "--sidecar", tmp_path / "o.tsv",
              "--collisions", tmp_path / "o.collisions.tsv", "--fail-on-collision")
    assert res.returncode != 0
    assert "collision" in (res.stderr + res.stdout).lower()


@pytest.mark.parametrize("stem", ["s1", "s2", "s3"])
def test_fixture_mafs_have_no_quoted_empty_cells(stem):
    """The fixture fix this task shipped: a literal "" cell would be a false conflict."""
    assert '""' not in (FIXTURES / f"{stem}.maf").read_text()
