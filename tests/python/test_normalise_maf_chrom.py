import pathlib
import sys

import pytest

HERE = pathlib.Path(__file__).parent
BIN = HERE.parent.parent / "bin"
sys.path.insert(0, str(BIN))
import normalise_maf_chrom as nm  # noqa: E402
from test_union_maf import COLS, row, write  # noqa: E402
import union_maf as um  # noqa: E402


def read_chroms(path):
    lines = [l for l in open(path).read().splitlines() if not l.startswith("#")]
    i = lines[0].split("\t").index("Chromosome")
    return [l.split("\t")[i] for l in lines[1:]]


def test_chr_prefix_stripped_in_all_rows(tmp_path):
    src = write(tmp_path / "in.maf", [row("GA", 1, Chromosome="chr1"),
                                      row("GB", 2, Chromosome="CHR2"),
                                      row("GC", 3, Chromosome="X"),
                                      row("GD", 4, Chromosome="chrY")],
                comments=["#version 2.4", "#another comment"])
    out = tmp_path / "out.maf"
    m = nm.normalise_maf(src, str(out))
    assert read_chroms(out) == ["1", "2", "X", "Y"]
    assert m == {"n_rows": 4, "n_chr_prefixed": 3, "n_key_collisions": 0}
    text = out.read_text().splitlines()
    assert text[:2] == ["#version 2.4", "#another comment"]
    assert text[2].split("\t") == COLS  # column order kept


def test_bare_maf_unchanged_bytes(tmp_path):
    src = write(tmp_path / "in.maf", [row("GA", 1), row("GB", 2, Chromosome="X")],
                comments=["#c"])
    out = tmp_path / "out.maf"
    m = nm.normalise_maf(src, str(out))
    assert out.read_bytes() == open(src, "rb").read()
    assert m["n_chr_prefixed"] == 0


def test_crlf_preserved_and_normalised(tmp_path):
    src = tmp_path / "in.maf"
    src.write_bytes(b"#c\r\nHugo_Symbol\tChromosome\tStart_Position\tReference_Allele\t"
                    b"Tumor_Seq_Allele2\tVariant_Type\r\n"
                    b"G\tchr1\t5\tC\tT\tSNP\r\nH\t2\t6\tC\tT\tSNP\r\n")
    out = tmp_path / "out.maf"
    nm.normalise_maf(str(src), str(out))
    assert out.read_bytes() == (b"#c\r\nHugo_Symbol\tChromosome\tStart_Position\tReference_Allele\t"
                                b"Tumor_Seq_Allele2\tVariant_Type\r\n"
                                b"G\t1\t5\tC\tT\tSNP\r\nH\t2\t6\tC\tT\tSNP\r\n")


def test_chrM_becomes_MT(tmp_path):
    src = write(tmp_path / "in.maf", [row("GA", 1, Chromosome="chrM"),
                                      row("GB", 2, Chromosome="M"),
                                      row("GC", 3, Chromosome="MT")])
    out = tmp_path / "out.maf"
    nm.normalise_maf(src, str(out))
    assert read_chroms(out) == ["MT", "MT", "MT"]


def test_key_collision_with_different_annotation_raises(tmp_path):
    src = write(tmp_path / "in.maf", [row("GA", 100, Chromosome="chr1"),
                                      row("GB", 100, Chromosome="1")])
    with pytest.raises(ValueError, match="1 key collision"):
        nm.normalise_maf(src, str(tmp_path / "out.maf"))


def test_key_collision_with_same_annotation_is_counted_not_fatal(tmp_path):
    src = write(tmp_path / "in.maf", [row("GA", 100, Chromosome="chr1"),
                                      row("GA", 100, Chromosome="1")])
    m = nm.normalise_maf(src, str(tmp_path / "out.maf"))
    assert m["n_key_collisions"] == 0 and m["n_rows"] == 2


def test_reuses_union_must_agree_list():
    assert nm.MUST_AGREE is um.MUST_AGREE


def test_missing_chromosome_column_raises(tmp_path):
    p = tmp_path / "in.maf"
    p.write_text("Hugo_Symbol\tStart_Position\nG\t1\n")
    with pytest.raises(ValueError, match="Chromosome"):
        nm.normalise_maf(str(p), str(tmp_path / "out.maf"))


def test_phylowgs_would_keep_normalised_rows(tmp_path):
    # PhyloWGS is_good_chrom (create_phylowgs_inputs.py) accepts bare 1-22, X, Y; MT is
    # excluded by design there (not a normalisation failure).
    accepted = {str(i) for i in range(1, 23)} | {"X", "Y"}
    chroms = [f"chr{c}" for c in sorted(accepted)] + ["chrM"]
    src = write(tmp_path / "in.maf", [row("G%d" % i, i + 1, Chromosome=c)
                                      for i, c in enumerate(chroms)])
    out = tmp_path / "out.maf"
    nm.normalise_maf(src, str(out))
    got = read_chroms(out)
    assert set(got) - {"MT"} == accepted
    assert got.count("MT") == 1
