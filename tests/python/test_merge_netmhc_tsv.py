"""Tests for bin/merge_netmhc_tsv.py (merge of per-chunk formatted netMHCpan TSVs).

The expected output is always the UNSPLIT run: the test fake netMHCpan
(tests/fixtures/netmhc/fake_netmhcpan.py, real block layout, scores a pure function of
(peptide, allele)) run once on the whole FASTA and formatted with ``fmt`` below, a line-for-line
copy of the pinned neoantigen-utils 1.6.1 ``format_netmhcpan_output.netMHCpan_out_reformat``
(digit-leading rows, BindLevel stripped, whitespace -> tabs, fixed header). Chunk FASTAs come from
bin/split_peptides.py. All sequences and names are synthetic.
"""
import pathlib
import subprocess
import sys

import pytest

HERE = pathlib.Path(__file__).parent
ROOT = HERE.parent.parent
BIN = ROOT / "bin"
FAKE = ROOT / "tests" / "fixtures" / "netmhc" / "fake_netmhcpan.py"
sys.path.insert(0, str(BIN))
import merge_netmhc_tsv as mg  # noqa: E402
import split_peptides as sp  # noqa: E402

PAN_HEADER = ("pos\tMHC\tpeptide\tcore\tOF\tGp\tGl\tIp\tIl\ticore\tIdentity\t"
              "score_el\trank_el\tscore_ba\trank_ba\taffinity")
ALLELES = "HLA-A02:01,HLA-B07:02,HLA-C07:01"


def fmt(output_text):
    rows = []
    for line in output_text.splitlines():
        line = line.lstrip()
        if line and line[0].isdigit():
            m = (line.strip().replace(" <= WB", "").replace(" <= SB", "")
                 .replace(" WB ", " ").replace(" SB ", " "))
            rows.append("\t".join(m.split()))
    return [PAN_HEADER] + rows


def run_fake(fasta, alleles=ALLELES, cwd=None):
    r = subprocess.run([sys.executable, str(FAKE), "-s", "0", "-BA", "1", "-f", str(fasta),
                        "-a", alleles, "-l", "9,10", "-inptype", "0"],
                       capture_output=True, text=True, check=True, cwd=cwd)
    return r.stdout


def seq_of(n, seed=0):
    aa = "ACDEFGHIKLMNPQRSTVWY"
    return "".join(aa[(i * 7 + seed * 5 + i * i * seed) % 20] for i in range(n))


@pytest.fixture
def scatter(tmp_path):
    """Synthetic FASTA (incl. a long frameshift-like record, a 9-mer and an 8-mer), the unsplit
    fake run, and per-chunk formatted TSVs named like the subworkflow's FORMATNETMHCPAN outputs."""
    def make(n_records=8, chunk_size=50, lens=None, alleles=ALLELES):
        lens = lens or [25, 25, 9, 8, 60, 25, 30, 25][:n_records]
        fa = tmp_path / "s.MUT.sequences.fa"
        fa.write_text("".join(f">{i}K{chr(65 + i % 26)}A_MT_M\n{seq_of(n, i + 1)}\n"
                              for i, n in enumerate(lens)))
        unsplit = fmt(run_fake(fa, alleles))
        cdir = tmp_path / "chunks"
        cdir.mkdir()
        man_rows = sp.split_fasta([str(fa)], "S.MUT", chunk_size, outdir=str(cdir))
        tsvs = []
        for r in man_rows:
            idx = r["chunk_index"]
            t = tmp_path / f"S.chunk_{int(idx):04d}_netmhcpan.output.MUT.tsv"
            t.write_text("\n".join(fmt(run_fake(cdir / r["file"], alleles))) + "\n")
            tsvs.append(str(t))
        return unsplit, tsvs, str(cdir / "S.MUT.chunk_manifest.tsv")
    return make


def lines_of(path):
    return pathlib.Path(path).read_text().splitlines()


# --- the split/merge algebra on the fake (note 2026-12-16-netmhc-id-encoding.md section 4.2) ---

def test_naive_concatenation_differs_from_unsplit(scatter):
    unsplit, tsvs, _ = scatter()
    naive = [PAN_HEADER] + [ln for t in tsvs for ln in lines_of(t)[1:]]
    assert len(naive) == len(unsplit)
    assert sorted(naive) == sorted(unsplit)      # same multiset ...
    assert naive != unsplit                      # ... different order (allele blocks interleave)


def test_per_allele_split_concatenated_in_a_order_equals_unsplit(tmp_path, scatter):
    unsplit, _, _ = scatter()
    fa = tmp_path / "s.MUT.sequences.fa"
    per_allele = [PAN_HEADER]
    for a in ALLELES.split(","):
        per_allele += fmt(run_fake(fa, a))[1:]
    assert per_allele == unsplit


def test_merge_equals_unsplit(scatter):
    unsplit, tsvs, man = scatter()
    assert len(tsvs) == 6
    name, merged = mg.merge_tsvs(tsvs, man)
    assert name == "S_netmhcpan.output.MUT.tsv"
    assert merged == unsplit


def test_merge_out_of_order_inputs_still_equal_unsplit(scatter):
    unsplit, tsvs, man = scatter()
    _, merged = mg.merge_tsvs(list(reversed(tsvs)), man)
    assert merged == unsplit


def test_merge_orders_by_index_not_staging_dir_name(tmp_path, scatter):
    # 12 chunks staged the way `stageAs: 'chunk?/*'` + a lexical sort would see them:
    # chunk1, chunk10, chunk11, chunk12, chunk2, ... with chunk<k> holding index k-1.
    unsplit, tsvs, man = scatter(lens=[25] * 12, chunk_size=33)
    assert len(tsvs) == 12
    staged = []
    for k, t in enumerate(tsvs, start=1):
        d = tmp_path / f"chunk{k}"
        d.mkdir()
        dst = d / pathlib.Path(t).name
        dst.write_text(pathlib.Path(t).read_text())
        staged.append(str(dst))
    lexical = sorted(staged, key=lambda p: pathlib.Path(p).parent.name)
    assert lexical != staged
    _, merged = mg.merge_tsvs(lexical, man)
    assert merged == unsplit


def test_single_chunk_is_identity(scatter):
    unsplit, tsvs, man = scatter(chunk_size=10000)
    assert len(tsvs) == 1
    assert mg.merge_tsvs(tsvs, man)[1] == unsplit == lines_of(tsvs[0])


# --- completeness and closed-form row counts (Review Focus 3) ---

def test_missing_chunk_fails_naming_index(scatter):
    _, tsvs, man = scatter()
    with pytest.raises(ValueError, match=r"missing chunk index\(es\) \[3\]"):
        mg.merge_tsvs(tsvs[:3] + tsvs[4:], man)


def test_duplicate_chunk_fails(tmp_path, scatter):
    _, tsvs, man = scatter()
    d = tmp_path / "dup"
    d.mkdir()
    dup = d / pathlib.Path(tsvs[2]).name
    dup.write_text(pathlib.Path(tsvs[2]).read_text())
    with pytest.raises(ValueError, match=r"duplicate chunk index 2"):
        mg.merge_tsvs(tsvs + [str(dup)], man)


def test_chunk_not_in_manifest_fails(tmp_path, scatter):
    _, tsvs, man = scatter()
    extra = tmp_path / "S.chunk_0099_netmhcpan.output.MUT.tsv"
    extra.write_text(PAN_HEADER + "\n")
    with pytest.raises(ValueError, match=r"not in the manifest: \[99\]"):
        mg.merge_tsvs(tsvs + [str(extra)], man)


def test_lost_row_fails_closed_form(scatter):
    _, tsvs, man = scatter()
    ls = lines_of(tsvs[2])
    pathlib.Path(tsvs[2]).write_text("\n".join(ls[:-1]) + "\n")
    with pytest.raises(ValueError, match=r"chunk 2 .* expected"):
        mg.merge_tsvs(tsvs, man)


def test_lost_allele_in_one_chunk_fails(scatter):
    _, tsvs, man = scatter()
    ls = lines_of(tsvs[1])
    keep = [ls[0]] + [ln for ln in ls[1:] if ln.split("\t")[1] != "HLA-C*07:01"]
    pathlib.Path(tsvs[1]).write_text("\n".join(keep) + "\n")
    with pytest.raises(ValueError, match="chunk 1"):
        mg.merge_tsvs(tsvs, man)


def test_rows_absent_while_manifest_has_peptides_fails(tmp_path, scatter):
    # the vacuous state: every TSV header-only -> 0 alleles -> closed form 0 == 0
    _, tsvs, man = scatter()
    for t in tsvs:
        pathlib.Path(t).write_text(PAN_HEADER + "\n")
    with pytest.raises(ValueError, match="no data rows"):
        mg.merge_tsvs(tsvs, man)


def test_header_mismatch_fails(scatter):
    _, tsvs, man = scatter()
    ls = lines_of(tsvs[4])
    ls[0] = ls[0].replace("affinity", "aff")
    pathlib.Path(tsvs[4]).write_text("\n".join(ls) + "\n")
    with pytest.raises(ValueError, match="header"):
        mg.merge_tsvs(tsvs, man)


def test_inconsistent_allele_order_fails(scatter):
    _, tsvs, man = scatter()
    ls = lines_of(tsvs[0])
    by = {}
    for ln in ls[1:]:
        by.setdefault(ln.split("\t")[1], []).append(ln)
    order = list(by)
    pathlib.Path(tsvs[0]).write_text("\n".join([ls[0]] + [ln for a in reversed(order)
                                                          for ln in by[a]]) + "\n")
    with pytest.raises(ValueError, match="allele order"):
        mg.merge_tsvs(tsvs, man)


def test_unparseable_chunk_name_fails(tmp_path, scatter):
    _, tsvs, man = scatter()
    bad = tmp_path / "S_netmhcpan.output.MUT.tsv"
    bad.write_text(PAN_HEADER + "\n")
    with pytest.raises(ValueError, match="chunk index"):
        mg.merge_tsvs(tsvs + [str(bad)], man)


# --- multi-transcript refusal ---

@pytest.mark.parametrize("name", ["S.altMUT.fa", "S.altWT.fa", "S.transcript_map.tsv"])
def test_refuses_multi_transcript_files(tmp_path, scatter, name):
    _, tsvs, man = scatter()
    f = tmp_path / name
    f.write_text(">1\nAAAAAAAAAA\n")
    with pytest.raises(ValueError, match="multi-transcript"):
        mg.merge_tsvs(tsvs + [str(f)], man)


# --- CLI ---

def test_cli_writes_merged_and_exit_codes(tmp_path, scatter):
    unsplit, tsvs, man = scatter()
    out = tmp_path / "out"
    out.mkdir()
    r = subprocess.run([sys.executable, str(BIN / "merge_netmhc_tsv.py"), "--manifest", man]
                       + list(reversed(tsvs)), cwd=out, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert lines_of(out / "S_netmhcpan.output.MUT.tsv") == unsplit
    assert f"rows={len(unsplit) - 1}" in r.stderr
    r = subprocess.run([sys.executable, str(BIN / "merge_netmhc_tsv.py"), "--manifest", man]
                       + tsvs[1:], cwd=out, capture_output=True, text=True)
    assert r.returncode != 0 and "missing chunk index(es) [0]" in r.stderr


def test_cli_refuses_output_over_input(tmp_path, scatter):
    _, tsvs, man = scatter(chunk_size=10000)
    # an input already sitting at the derived output path (would be overwritten in place)
    src = pathlib.Path(tsvs[0])
    target = src.parent / "S_netmhcpan.output.MUT.tsv"
    target.symlink_to(src)
    r = subprocess.run([sys.executable, str(BIN / "merge_netmhc_tsv.py"), "--manifest", man,
                        str(src)], cwd=src.parent, capture_output=True, text=True)
    assert r.returncode != 0 and "refusing to overwrite input" in r.stderr


# --- zero-peptide chunks and allele sets (fix round) ---

def _with_zero_chunk(tmp_path, tsvs, man, content):
    zero = tmp_path / "S.chunk_0006_netmhcpan.output.MUT.tsv"
    zero.write_text(content)
    man2 = tmp_path / "S.MUT.with_zero.chunk_manifest.tsv"
    man2.write_text(pathlib.Path(man).read_text() + "6\tS.MUT.chunk_0006.fa\t2\t0\n")
    return tsvs + [str(zero)], str(man2)


@pytest.mark.parametrize("content", [PAN_HEADER + "\n", ""], ids=["header_only", "zero_bytes"])
def test_merge_accepts_empty_chunk_when_manifest_says_zero(tmp_path, scatter, content):
    unsplit, tsvs, man = scatter()
    tsvs2, man2 = _with_zero_chunk(tmp_path, tsvs, man, content)
    assert mg.merge_tsvs(list(reversed(tsvs2)), man2)[1] == unsplit


def test_merge_real_short_only_chunk_output(tmp_path, scatter):
    # header-only TSV the REAL binary + formatter produced for a FASTA of only short records
    unsplit, tsvs, man = scatter()
    real = (HERE.parent / "fixtures" / "netmhc" / "real_probe" /
            "shortonly_netmhcpan.output.MUT.tsv").read_text()
    tsvs2, man2 = _with_zero_chunk(tmp_path, tsvs, man, real)
    assert mg.merge_tsvs(tsvs2, man2)[1] == unsplit


def test_zero_peptide_chunk_with_rows_fails(tmp_path, scatter):
    unsplit, tsvs, man = scatter()
    tsvs2, man2 = _with_zero_chunk(tmp_path, tsvs, man,
                                   pathlib.Path(tsvs[0]).read_text())
    with pytest.raises(ValueError, match="chunk 6"):
        mg.merge_tsvs(tsvs2, man2)


def test_empty_chunk_with_peptides_fails(tmp_path, scatter):
    _, tsvs, man = scatter()
    pathlib.Path(tsvs[3]).write_text("")
    with pytest.raises(ValueError, match="empty"):
        mg.merge_tsvs(tsvs, man)


def test_different_allele_set_fails(scatter):
    _, tsvs, man = scatter()
    t = pathlib.Path(tsvs[2])
    t.write_text(t.read_text().replace("HLA-C*07:01", "HLA-C*99:99"))
    with pytest.raises(ValueError, match="allele set"):
        mg.merge_tsvs(tsvs, man)
