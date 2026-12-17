"""Tests for bin/split_peplist.py (line-count split of a netMHCpan peptide list).

The peptide list is what bin/dedupe_peptides.py writes (``unique.pep``: one peptide per line,
sorted, deduplicated) and what netMHCpan reads with ``-p -inptype 1``. Real-binary behaviour the
split has to respect (docs/superpowers/notes/2026-12-16-netmhc-scatter-evidence.md, N4b Step 1
probe): blank lines are SKIPPED by the binary, a duplicate line is scored TWICE, ``-l`` is ignored
so the line length decides, and an empty list exits 0 with no data rows.

The manifest must satisfy bin/merge_netmhc_tsv.py's contract, which is asserted here by importing
the merge's own reader and by merging per-chunk TSVs sliced out of the REAL peptide-list run in
tests/fixtures/netmhc/real_probe_pep/. All sequences are synthetic.
"""
import pathlib
import subprocess
import sys

import pytest

HERE = pathlib.Path(__file__).parent
ROOT = HERE.parent.parent
BIN = ROOT / "bin"
PROBE = ROOT / "tests" / "fixtures" / "netmhc" / "real_probe_pep"
sys.path.insert(0, str(BIN))
import merge_netmhc_tsv as mg  # noqa: E402
import split_peplist as sl  # noqa: E402


def peps(n, k=9):
    """n distinct k-mers, deterministic."""
    aa = "ACDEFGHIKLMNPQRSTVWY"
    out = []
    for i in range(n):
        body = "".join(aa[(i * 13 + j * 7) % 20] for j in range(k - 2))
        out.append(aa[i % 20] + aa[(i // 20) % 20] + body)
    assert len(set(out)) == n
    return out


def write_pep(path, peptides):
    path.write_text("".join(p + "\n" for p in peptides))
    return str(path)


def read_chunks(tmp_path, rows):
    return [pathlib.Path(tmp_path, r["file"]).read_text().splitlines() for r in rows]


# --- the split itself ---------------------------------------------------------------------

def test_peplist_split_chunks_cover_all_lines_in_order(tmp_path):
    want = peps(25)
    rows = sl.split_peplist(write_pep(tmp_path / "u.pep", want), "S.WT", 10, outdir=str(tmp_path))
    chunks = read_chunks(tmp_path, rows)
    assert [len(c) for c in chunks] == [10, 10, 5]
    assert [p for c in chunks for p in c] == want                  # order and content preserved
    assert [int(r["chunk_index"]) for r in rows] == [0, 1, 2]
    assert [int(r["n_peptides"]) for r in rows] == [10, 10, 5]
    assert [r["file"] for r in rows] == ["S.WT.chunk_0000.pep", "S.WT.chunk_0001.pep",
                                         "S.WT.chunk_0002.pep"]


def test_chunk_index_is_zero_padded_so_lexical_order_is_numeric(tmp_path):
    rows = sl.split_peplist(write_pep(tmp_path / "u.pep", peps(12)), "S", 1, outdir=str(tmp_path))
    names = [r["file"] for r in rows]
    assert names == sorted(names)
    assert names[0] == "S.chunk_0000.pep" and names[-1] == "S.chunk_0011.pep"


def test_exact_multiple_makes_no_trailing_empty_chunk(tmp_path):
    rows = sl.split_peplist(write_pep(tmp_path / "u.pep", peps(20)), "S", 10, outdir=str(tmp_path))
    assert [int(r["n_peptides"]) for r in rows] == [10, 10]


def test_chunk_size_larger_than_the_list_is_one_chunk(tmp_path):
    rows = sl.split_peplist(write_pep(tmp_path / "u.pep", peps(3)), "S", 10000,
                            outdir=str(tmp_path))
    assert len(rows) == 1 and int(rows[0]["n_peptides"]) == 3


def test_empty_list_is_one_empty_chunk(tmp_path):
    """An all-short FASTA gives an empty unique.pep; the real binary then prints no data row."""
    rows = sl.split_peplist(write_pep(tmp_path / "u.pep", []), "S", 10, outdir=str(tmp_path))
    assert len(rows) == 1 and int(rows[0]["n_peptides"]) == 0
    assert pathlib.Path(tmp_path, rows[0]["file"]).read_text() == ""


def test_blank_lines_are_skipped_and_counted(tmp_path):
    """The binary skips blank lines, so counting them would break the merge's closed form."""
    (tmp_path / "u.pep").write_text("AAAAAAAAA\n\n  \nCCCCCCCCC\n")
    metrics = {}
    rows = sl.split_peplist(str(tmp_path / "u.pep"), "S", 10, outdir=str(tmp_path),
                            metrics=metrics)
    assert [int(r["n_peptides"]) for r in rows] == [2]
    assert metrics["n_blank_lines"] == 2 and metrics["n_peptides"] == 2
    assert pathlib.Path(tmp_path, rows[0]["file"]).read_text() == "AAAAAAAAA\nCCCCCCCCC\n"


def test_missing_trailing_newline_keeps_the_last_peptide(tmp_path):
    (tmp_path / "u.pep").write_text("AAAAAAAAA\nCCCCCCCCC")
    rows = sl.split_peplist(str(tmp_path / "u.pep"), "S", 10, outdir=str(tmp_path))
    assert int(rows[0]["n_peptides"]) == 2
    assert pathlib.Path(tmp_path, rows[0]["file"]).read_text().endswith("CCCCCCCCC\n")


# --- loud failures ------------------------------------------------------------------------

def test_duplicate_peptide_raises(tmp_path):
    """The real binary scores a duplicate line twice; expand_netmhc then refuses the results."""
    p = write_pep(tmp_path / "u.pep", ["AAAAAAAAA", "CCCCCCCCC", "AAAAAAAAA"])
    with pytest.raises(ValueError, match="1 duplicate"):
        sl.split_peplist(p, "S", 10, outdir=str(tmp_path))


def test_non_residue_character_raises(tmp_path):
    p = write_pep(tmp_path / "u.pep", ["AAAAAAAAA", "CCC*CCCCC"])
    with pytest.raises(ValueError, match="residue"):
        sl.split_peplist(p, "S", 10, outdir=str(tmp_path))


def test_lowercase_raises(tmp_path):
    p = write_pep(tmp_path / "u.pep", ["aaaaaaaaa"])
    with pytest.raises(ValueError, match="residue"):
        sl.split_peplist(p, "S", 10, outdir=str(tmp_path))


def test_chunk_size_below_one_raises(tmp_path):
    p = write_pep(tmp_path / "u.pep", peps(3))
    with pytest.raises(ValueError, match="chunk size"):
        sl.split_peplist(p, "S", 0, outdir=str(tmp_path))


def test_refuses_to_overwrite_its_input(tmp_path):
    p = write_pep(tmp_path / "S.chunk_0000.pep", peps(3))
    with pytest.raises(ValueError, match="refusing to overwrite"):
        sl.split_peplist(p, "S", 10, outdir=str(tmp_path))


def test_cli_writes_chunks_and_manifest(tmp_path):
    p = write_pep(tmp_path / "u.pep", peps(7))
    r = subprocess.run([sys.executable, str(BIN / "split_peplist.py"), "--chunk-size", "3",
                        "--prefix", "S.WT", "--outdir", str(tmp_path), p],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert "chunks=3" in r.stderr
    assert sorted(f.name for f in tmp_path.glob("S.WT.chunk_*.pep")) == \
        ["S.WT.chunk_0000.pep", "S.WT.chunk_0001.pep", "S.WT.chunk_0002.pep"]
    assert (tmp_path / "S.WT.chunk_manifest.tsv").exists()


def test_cli_exits_non_zero_on_a_duplicate(tmp_path):
    p = write_pep(tmp_path / "u.pep", ["AAAAAAAAA", "AAAAAAAAA"])
    r = subprocess.run([sys.executable, str(BIN / "split_peplist.py"), "--chunk-size", "3",
                        "--prefix", "S", "--outdir", str(tmp_path), p],
                       capture_output=True, text=True)
    assert r.returncode != 0 and "duplicate" in r.stderr


# --- the manifest is the one bin/merge_netmhc_tsv.py reads ----------------------------------

def test_manifest_is_readable_by_the_merge(tmp_path):
    rows = sl.split_peplist(write_pep(tmp_path / "u.pep", peps(25)), "S", 10, outdir=str(tmp_path))
    man = mg.read_manifest(str(tmp_path / "S.chunk_manifest.tsv"))
    assert man == {int(r["chunk_index"]): int(r["n_peptides"]) for r in rows}
    assert list(sl.MANIFEST_COLS) == list(mg_manifest_cols())


def mg_manifest_cols():
    import split_peptides as sp
    return sp.MANIFEST_COLS


def test_merge_of_real_peptide_list_chunks_equals_the_unsplit_row_set(tmp_path):
    """Real binary, real formatter: slice the committed single-run TSV into per-chunk TSVs the way
    the per-chunk runs would (same rows, each chunk sorted by score within itself) and merge.

    Row ORDER inside an allele block is NOT asserted: in peptide-list mode every row is independent
    and bin/expand_netmhc.py re-sorts into the canonical FASTA-mode layout anyway. What must hold is
    the row SET, the closed-form row count per chunk and per allele, and that the merge accepts the
    peptide-list manifest at all.
    """
    pep_lines = (PROBE / "mixed.pep").read_text().splitlines()
    rows = sl.split_peplist(str(PROBE / "mixed.pep"), "S.MUT", 30, outdir=str(tmp_path))
    assert [int(r["n_peptides"]) for r in rows] == [30, 30, 6]

    real = (PROBE / "mixed_pep_netmhcpan.output.MUT.tsv").read_text().splitlines()
    header, data = real[0], real[1:]
    assert len(data) == 2 * len(pep_lines)
    tsvs = []
    for r in rows:
        members = set(pathlib.Path(tmp_path, r["file"]).read_text().split())
        keep = [ln for ln in data if ln.split("\t")[2] in members]
        t = tmp_path / f"S.chunk_{int(r['chunk_index']):04d}_netmhcpan.output.MUT.tsv"
        t.write_text("\n".join([header] + keep) + "\n")
        tsvs.append(str(t))
    name, merged = mg.merge_tsvs(tsvs, str(tmp_path / "S.MUT.chunk_manifest.tsv"))
    assert name == "S_netmhcpan.output.MUT.tsv"
    assert merged[0] == header
    assert sorted(merged[1:]) == sorted(data)
    assert len(merged) - 1 == len(data)


def test_merge_detects_a_lost_peptide_list_chunk(tmp_path):
    """Kill check for the peptide-list manifest: dropping a chunk must fail the merge."""
    pep_lines = (PROBE / "mixed.pep").read_text().splitlines()
    rows = sl.split_peplist(str(PROBE / "mixed.pep"), "S.MUT", 30, outdir=str(tmp_path))
    real = (PROBE / "mixed_pep_netmhcpan.output.MUT.tsv").read_text().splitlines()
    header, data = real[0], real[1:]
    tsvs = []
    for r in rows:
        members = set(pathlib.Path(tmp_path, r["file"]).read_text().split())
        t = tmp_path / f"S.chunk_{int(r['chunk_index']):04d}_netmhcpan.output.MUT.tsv"
        t.write_text("\n".join([header] + [ln for ln in data
                                           if ln.split("\t")[2] in members]) + "\n")
        tsvs.append(str(t))
    assert len(pep_lines) == 66
    with pytest.raises(ValueError, match="missing chunk index"):
        mg.merge_tsvs(tsvs[:-1], str(tmp_path / "S.MUT.chunk_manifest.tsv"))


# --- the whole dedupe route on REAL binary output (dedupe -> split -> merge -> expand) ------

def _chain(tmp_path, fasta, peplist_tsv, chunk_size, alleles="HLA-A02:01,HLA-B07:02"):
    """Run the subworkflow's dedupe route in python on committed real-binary output.

    PEPTIDE_DEDUPE -> SPLIT_PEPLIST -> (per-chunk netMHCpan -p, replayed by slicing the real
    peptide-list TSV) -> MERGE_NETMHC_TSV -> PEPTIDE_EXPAND. Sound because peptide-list mode scores
    every line independently: a chunk's real output is exactly the rows of the full run whose
    peptide is in that chunk (probed: `-l` ignored, no block structure, one row per (allele, line)).
    """
    import dedupe_peptides as dp
    import expand_netmhc as ex
    unique, expansion = dp.enumerate_unique([str(fasta)])
    pep = tmp_path / "unique.pep"
    dp.write_pep(pep, unique)
    exp_path = tmp_path / "expansion.tsv"
    dp.write_expansion(exp_path, expansion)
    rows = sl.split_peplist(str(pep), "S.MUT", chunk_size, outdir=str(tmp_path))
    real = pathlib.Path(peplist_tsv).read_text().splitlines()
    header, data = real[0], [ln for ln in real[1:] if ln]
    tsvs = []
    for r in rows:
        members = set(pathlib.Path(tmp_path, r["file"]).read_text().split())
        t = tmp_path / f"S.chunk_{int(r['chunk_index']):04d}_netmhcpan.output.MUT.tsv"
        t.write_text("\n".join([header] + [ln for ln in data
                                           if ln.split("\t")[2] in members]) + "\n")
        tsvs.append(str(t))
    name, merged = mg.merge_tsvs(tsvs, str(tmp_path / "S.MUT.chunk_manifest.tsv"))
    merged_path = tmp_path / name
    merged_path.write_text("\n".join(merged) + "\n")
    out = ex.expand(str(merged_path), str(exp_path), alleles=alleles)
    return rows, out, len(expansion)


def test_real_binary_dedupe_scatter_expand_equals_plain_values(tmp_path):
    """Real netMHCpan 4.1b, scattered: row set on all 16 columns equals the plain FASTA run."""
    ded = ROOT / "tests" / "fixtures" / "netmhc" / "dedupe"
    rows, out, n_expansion = _chain(tmp_path, ded / "real_big.fa", ded / "real_big.peplist.tsv", 50)
    assert len(rows) == 4 and [int(r["n_peptides"]) for r in rows] == [50, 50, 50, 48]
    plain = [ln.split("\t") for ln in
             (ded / "real_big.plain.tsv").read_text().splitlines()[1:] if ln]
    assert len(out) == len(plain) == 2 * n_expansion == 396
    assert sorted(map(tuple, out)) == sorted(map(tuple, plain))


def test_real_binary_dedupe_scatter_keeps_the_wtdict_first_row_affinity(tmp_path):
    """generate_input 1.6.1 L576 keeps the FIRST row's affinity per (record, length, allele)."""
    ded = ROOT / "tests" / "fixtures" / "netmhc" / "dedupe"
    _rows, out, _n = _chain(tmp_path, ded / "real_big.fa", ded / "real_big.peplist.tsv", 50)
    plain = [ln.split("\t") for ln in
             (ded / "real_big.plain.tsv").read_text().splitlines()[1:] if ln]

    def wtdict(rows):
        d = {}
        for r in rows:
            key = f"{r[10][:-2]}_{len(r[2])}_{r[1].split('-')[1].replace(':', '').replace('*', '')}"
            d.setdefault(key, r[15])
        return d
    got, want = wtdict(out), wtdict(plain)
    assert set(got) == set(want) and len(want) == 24
    assert got == want, [k for k in want if got[k] != want[k]]


def test_one_chunk_per_peptide_still_equals_plain_values(tmp_path):
    """Pathological chunking (1 peptide per chunk, 198 chunks) must change nothing."""
    ded = ROOT / "tests" / "fixtures" / "netmhc" / "dedupe"
    rows, out, _n = _chain(tmp_path, ded / "real_big.fa", ded / "real_big.peplist.tsv", 1)
    plain = [ln.split("\t") for ln in
             (ded / "real_big.plain.tsv").read_text().splitlines()[1:] if ln]
    assert len(rows) == 198
    assert sorted(map(tuple, out)) == sorted(map(tuple, plain))


def test_expand_allele_spelling_matches_the_real_peptide_list_header(tmp_path):
    """The real header prints `HLA-A*02:01`; the pipeline's HLA string is `HLA-A02:01`."""
    import dedupe_peptides as dp
    import expand_netmhc as ex
    real = (PROBE / "mixed_pep_netmhcpan.output.MUT.tsv").read_text().splitlines()
    assert {ln.split("\t")[1] for ln in real[1:] if ln} == {"HLA-A*02:01", "HLA-B*07:02"}
    _u, expansion = dp.enumerate_unique([str(ROOT / "tests" / "fixtures" / "netmhc" /
                                             "real_probe" / "mixed.fa")])
    exp_path = tmp_path / "expansion.tsv"
    dp.write_expansion(exp_path, expansion)
    out = ex.expand(str(PROBE / "mixed_pep_netmhcpan.output.MUT.tsv"), str(exp_path),
                    alleles="HLA-A02:01,HLA-B07:02")          # the -a spelling, not the printed one
    assert len(out) == 2 * len(expansion) == 140
    plain = [ln.split("\t") for ln in (ROOT / "tests" / "fixtures" / "netmhc" / "real_probe" /
                                       "mixed_netmhcpan.output.MUT.tsv").read_text()
             .splitlines()[1:] if ln]
    assert sorted(map(tuple, out)) == sorted(map(tuple, plain))     # x_peptide_roundtrip
    assert any("X" in r[2] for r in out)
    with pytest.raises(ValueError, match="missing"):
        ex.expand(str(PROBE / "mixed_pep_netmhcpan.output.MUT.tsv"), str(exp_path),
                  alleles="HLA-A02:01,HLA-B07:02,HLA-C07:01")


def test_subworkflow_route_table_matches_dedupe_applies():
    """The scatter subworkflow repeats the off|wt|all policy in Groovy; it must not drift.

    subworkflows/local/netmhc_scatter/main.nf documents the route per (mode, side) in a table and
    implements it in ``dedupeApplies``; this pins the table against the python policy the modules,
    the meta.yml table and the dedupe script all share.
    """
    import dedupe_peptides as dp
    text = (ROOT / "subworkflows" / "local" / "netmhc_scatter" / "main.nf").read_text()
    table = {}
    for ln in text.splitlines():
        cells = [c.strip() for c in ln.strip().lstrip("/").strip().strip("|").split("|")]
        if len(cells) == 3 and cells[0] in dp.MODES:
            table[cells[0]] = (cells[1], cells[2])          # (MUT route, WT route)
    assert set(table) == set(dp.MODES), table
    for mode, (mut, wt) in table.items():
        assert mut in ("plain", "dedupe") and wt in ("plain", "dedupe"), (mode, mut, wt)
        assert dp.dedupe_applies(mode, "M") is (mut == "dedupe"), mode
        assert dp.dedupe_applies(mode, "W") is (wt == "dedupe"), mode
