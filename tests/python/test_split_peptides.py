"""Tests for bin/split_peptides.py (netMHCpan FASTA chunking by enumerated peptide count).

All FASTAs are synthetic. Peptide counts are computed here from sequence lengths
(sum over k in 9,10 of max(0, len - k + 1)), never from the code under test.
"""
import pathlib
import subprocess
import sys

import pytest

HERE = pathlib.Path(__file__).parent
BIN = HERE.parent.parent / "bin"
sys.path.insert(0, str(BIN))
import split_peptides as sp  # noqa: E402


def n_pep(length, ks=(9, 10)):
    return sum(max(0, length - k + 1) for k in ks)


def write_fa(path, records, width=None):
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            if width:
                for i in range(0, len(seq), width):
                    fh.write(seq[i:i + width] + "\n")
            else:
                fh.write(seq + "\n")
    return str(path)


def seq_of(n, seed=0):
    aa = "ACDEFGHIKLMNPQRSTVWY"
    return "".join(aa[(i * 7 + seed * 3) % 20] for i in range(n))


def read_manifest(path):
    lines = pathlib.Path(path).read_text().splitlines()
    head = lines[0].split("\t")
    return [dict(zip(head, ln.split("\t"))) for ln in lines[1:]]


def test_count_peptides_enumerates_9_and_10_mers():
    assert sp.count_peptides("A" * 25, (9, 10)) == 33
    assert sp.count_peptides("A" * 9, (9, 10)) == 1
    assert sp.count_peptides("A" * 8, (9, 10)) == 0
    assert sp.count_peptides("A" * 25, (9,)) == 17


def test_chunks_by_peptide_count_not_record_count(tmp_path):
    # lengths 25 (33 peptides), 9 (1), 8 (0), 60 (103) ...
    lens = [25, 25, 9, 8, 60, 25, 30, 25]
    fa = write_fa(tmp_path / "s.fa", [(f"R{i}_M", seq_of(n, i)) for i, n in enumerate(lens)])
    rows = sp.split_fasta([fa], "s", 50, outdir=str(tmp_path))
    # greedy in file order, close a chunk before it would exceed 50 peptides
    assert [int(r["n_records"]) for r in rows] == [1, 3, 1, 1, 1, 1]
    assert [int(r["n_peptides"]) for r in rows] == [33, 34, 103, 33, 43, 33]
    assert sum(int(r["n_peptides"]) for r in rows) == sum(n_pep(n) for n in lens)


def test_record_larger_than_chunk_is_its_own_chunk(tmp_path):
    fa = write_fa(tmp_path / "s.fa", [("A_M", seq_of(25)), ("BIG_M", seq_of(200, 1)),
                                       ("C_M", seq_of(25, 2))])
    rows = sp.split_fasta([fa], "s", 40, outdir=str(tmp_path))
    assert [int(r["n_peptides"]) for r in rows] == [33, n_pep(200), 33]
    big = (tmp_path / rows[1]["file"]).read_text()
    assert big.count(">") == 1 and ">BIG_M" in big


def test_never_splits_a_record_and_concat_reproduces_input(tmp_path):
    recs = [(f"R{i}_M", seq_of(10 + 7 * i, i)) for i in range(9)]
    fa = write_fa(tmp_path / "s.fa", recs, width=13)   # multi-line sequences
    rows = sp.split_fasta([fa], "s", 30, outdir=str(tmp_path))
    assert len(rows) > 3
    cat = "".join((tmp_path / r["file"]).read_text() for r in rows)
    assert cat == pathlib.Path(fa).read_text()
    for r in rows:
        txt = (tmp_path / r["file"]).read_text()
        assert txt.startswith(">")
        assert txt.count(">") == int(r["n_records"])


def test_chunk_names_zero_padded_lexical_equals_numeric(tmp_path):
    fa = write_fa(tmp_path / "s.fa", [(f"R{i}_M", seq_of(25, i)) for i in range(12)])
    rows = sp.split_fasta([fa], "s", 33, outdir=str(tmp_path))
    assert len(rows) == 12
    names = [r["file"] for r in rows]
    assert names[0] == "s.chunk_0000.fa" and names[11] == "s.chunk_0011.fa"
    assert sorted(names) == names
    assert [int(r["chunk_index"]) for r in rows] == list(range(12))


def test_manifest_written_with_columns_and_totals(tmp_path):
    fa = write_fa(tmp_path / "s.fa", [(f"R{i}_M", seq_of(25, i)) for i in range(5)])
    sp.split_fasta([fa], "s", 70, outdir=str(tmp_path))
    man = read_manifest(tmp_path / "s.chunk_manifest.tsv")
    assert list(man[0]) == ["chunk_index", "file", "n_records", "n_peptides"]
    assert [m["n_records"] for m in man] == ["2", "2", "1"]
    assert sum(int(m["n_peptides"]) for m in man) == 5 * 33


def test_chunk_size_changes_chunk_count(tmp_path):
    lens = [25, 25, 9, 8, 60, 25, 30, 25]
    fa = write_fa(tmp_path / "s.fa", [(f"R{i}_M", seq_of(n, i)) for i, n in enumerate(lens)])
    counts = {}
    for cs in (50, 100, 10000):
        d = tmp_path / str(cs)
        d.mkdir()
        counts[cs] = len(sp.split_fasta([fa], "s", cs, outdir=str(d)))
    assert counts == {50: 6, 100: 4, 10000: 1}


def test_multiple_inputs_are_chunked_in_argument_order(tmp_path):
    a = write_fa(tmp_path / "a.fa", [("A1_M", seq_of(25)), ("A2_M", seq_of(25, 1))])
    b = write_fa(tmp_path / "b.fa", [("SV1_M", seq_of(25, 2))])
    rows = sp.split_fasta([a, b], "s", 10000, outdir=str(tmp_path))
    assert len(rows) == 1 and rows[0]["n_records"] == "3"
    txt = (tmp_path / rows[0]["file"]).read_text()
    assert txt == pathlib.Path(a).read_text() + pathlib.Path(b).read_text()


def test_empty_input_gives_one_empty_chunk(tmp_path):
    fa = tmp_path / "e.fa"
    fa.write_text("")
    rows = sp.split_fasta([str(fa)], "e", 10, outdir=str(tmp_path))
    assert [(r["n_records"], r["n_peptides"]) for r in rows] == [("0", "0")]
    assert (tmp_path / rows[0]["file"]).read_text() == ""


@pytest.mark.parametrize("bad", [0, -5])
def test_non_positive_chunk_size_raises(tmp_path, bad):
    fa = write_fa(tmp_path / "s.fa", [("A_M", seq_of(25))])
    with pytest.raises(ValueError, match="chunk size"):
        sp.split_fasta([fa], "s", bad, outdir=str(tmp_path))


def test_sequence_before_first_header_raises(tmp_path):
    fa = tmp_path / "bad.fa"
    fa.write_text("ACDEFGHIK\n>A_M\nACDEFGHIK\n")
    with pytest.raises(ValueError, match="before the first header"):
        sp.split_fasta([str(fa)], "s", 10, outdir=str(tmp_path))


def test_cli(tmp_path):
    fa = write_fa(tmp_path / "in.fa", [(f"R{i}_M", seq_of(25, i)) for i in range(4)])
    out = tmp_path / "out"
    out.mkdir()
    r = subprocess.run([sys.executable, str(BIN / "split_peptides.py"), "--chunk-size", "66",
                        "--prefix", "p", fa], cwd=out, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert sorted(p.name for p in out.iterdir()) == [
        "p.chunk_0000.fa", "p.chunk_0001.fa", "p.chunk_manifest.tsv"]
    r = subprocess.run([sys.executable, str(BIN / "split_peptides.py"), "--prefix", "p", fa],
                       cwd=out, capture_output=True, text=True)
    assert r.returncode != 0 and "--chunk-size" in r.stderr


# --- counts against the REAL netMHCpan 4.1b (netmhctools:1.1.1) ---
# tests/fixtures/netmhc/real_probe/*_netmhcpan.output.MUT.tsv were produced by the real binary
# (NETMHCPAN4's flags, -a HLA-A02:01,HLA-B07:02) and the real pinned formatter; commands and md5s in
# docs/superpowers/notes/2026-12-16-netmhc-scatter-evidence.md. No Docker needed here.

PROBE = HERE.parent / "fixtures" / "netmhc" / "real_probe"


def real_rows_per_record(tsv):
    lines = pathlib.Path(tsv).read_text().splitlines()
    head = lines[0].split("\t")
    mi, ii = head.index("MHC"), head.index("Identity")
    per = {}
    for ln in lines[1:]:
        f = ln.split("\t")
        per.setdefault(f[ii], {}).setdefault(f[mi], 0)
        per[f[ii]][f[mi]] += 1
    return per


def assert_counts_match_real(name):
    recs = sp.read_records([str(PROBE / f"{name}.fa")])
    real = real_rows_per_record(PROBE / f"{name}_netmhcpan.output.MUT.tsv")
    alleles = {a for d in real.values() for a in d}
    assert len(alleles) == 2
    for raw, seq in recs:
        rid = raw[1:].split()[0]
        want = sp.count_peptides(seq, (9, 10))
        got = real.get(rid, {})
        assert all(got.get(a, 0) == want for a in alleles), (rid, want, got)
    return {raw[1:].split()[0]: sp.count_peptides(seq, (9, 10)) for raw, seq in recs}


def test_x_residue_record_matches_real_binary_counts():
    counts = assert_counts_match_real("mixed")       # XRES_M has X, STAR_M has '*'
    assert counts["XRES_M"] == 33 and counts["STAR_M"] == 33
    odd = assert_counts_match_real("odd")            # U B Z J O: scored, printed as X
    assert odd == {"ODD_M": 35}


def test_record_exactly_9_and_10_aa():
    counts = assert_counts_match_real("mixed")
    assert counts["EX9_M"] == 1 and counts["EX10_M"] == 3 and counts["SH8_M"] == 0


def test_short_record_only_chunk(tmp_path):
    # the real binary prints no rows for a FASTA of only <9-aa records (exit 0)
    assert pathlib.Path(PROBE / "shortonly_netmhcpan.output.MUT.tsv").read_text().count("\n") == 1
    rows = sp.split_fasta([str(PROBE / "shortonly.fa")], "s", 10, outdir=str(tmp_path))
    assert [(r["n_records"], r["n_peptides"]) for r in rows] == [("2", "0")]
    # short records never form a chunk of their own: they ride with a neighbour
    fa = write_fa(tmp_path / "m.fa", [("S1_M", seq_of(8)), ("BIG_M", seq_of(200, 1)),
                                       ("S2_M", seq_of(5, 2)), ("A_M", seq_of(25, 3)),
                                       ("S3_M", seq_of(7, 4))])
    d = tmp_path / "m"
    d.mkdir()
    rows = sp.split_fasta([fa], "m", 40, outdir=str(d))
    assert [(r["n_records"], int(r["n_peptides"])) for r in rows] == [("3", n_pep(200)),
                                                                      ("2", 33)]
    assert all(int(r["n_peptides"]) > 0 for r in rows)
