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
