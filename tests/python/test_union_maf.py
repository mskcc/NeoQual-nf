import pathlib
import subprocess
import sys

import pytest

HERE = pathlib.Path(__file__).parent
BIN = HERE.parent.parent / "bin"
sys.path.insert(0, str(BIN))
import union_maf as um  # noqa: E402

COLS = [
    "Hugo_Symbol", "Chromosome", "Start_Position", "Reference_Allele",
    "Tumor_Seq_Allele2", "Variant_Type", "Variant_Classification",
    "Tumor_Sample_Barcode", "HGVSc", "HGVSp_Short", "t_alt_count",
    "Feature", "Protein_position", "Amino_acids", "Additional_Transcripts",
]


def row(gene, pos, alt_count="5", **over):
    d = {
        "Hugo_Symbol": gene, "Chromosome": "1", "Start_Position": str(pos),
        "Reference_Allele": "C", "Tumor_Seq_Allele2": "T", "Variant_Type": "SNP",
        "Variant_Classification": "Missense_Mutation",
        "Tumor_Sample_Barcode": "TUM_" + str(pos), "HGVSc": "c.1C>T",
        "HGVSp_Short": "p.A1V", "t_alt_count": alt_count, "Feature": "TX1",
        "Protein_position": "1", "Amino_acids": "A/V", "Additional_Transcripts": "",
    }
    d.update(over)
    return d


def write(path, rows, cols=COLS, comments=()):
    lines = list(comments) + ["\t".join(cols)]
    for r in rows:
        lines.append("\t".join(r.get(c, "") for c in cols))
    path.write_text("\n".join(lines) + "\n")
    return str(path)


def test_union_two_mafs_keeps_private_variants(tmp_path):
    a = write(tmp_path / "a.maf", [row("GA", 100), row("GB", 200)])
    b = write(tmp_path / "b.maf", [row("GB", 200), row("GC", 300)])
    rows, m = um.union_mafs([a, b], "PAT")
    assert [r["Hugo_Symbol"] for r in rows] == ["GA", "GB", "GC"]
    assert m["n_variants_union"] == 3


def test_primary_row_is_representative(tmp_path):
    a = write(tmp_path / "a.maf", [row("GA", 100, alt_count="11")])
    b = write(tmp_path / "b.maf", [row("GA", 100, alt_count="22")])
    rows, _ = um.union_mafs([a, b], "PAT")
    assert rows[0]["t_alt_count"] == "11"
    rows, _ = um.union_mafs([b, a], "PAT")
    assert rows[0]["t_alt_count"] == "22"


def test_conflicting_hugo_symbol_raises_with_count(tmp_path):
    a = write(tmp_path / "a.maf", [row("GA", 100), row("GB", 200), row("GC", 300)])
    b = write(tmp_path / "b.maf", [row("GX", 100), row("GY", 200), row("GC", 300)])
    with pytest.raises(ValueError, match=r"Hugo_Symbol.*\b2\b"):
        um.union_mafs([a, b], "PAT")


def test_free_columns_may_differ(tmp_path):
    a = write(tmp_path / "a.maf", [row("GA", 100, alt_count="1")])
    b = write(tmp_path / "b.maf", [row("GA", 100, alt_count="99")])
    rows, m = um.union_mafs([a, b], "PAT")
    assert len(rows) == 1 and m["n_annotation_conflicts"] == 0


def test_column_missing_in_one_header_raises(tmp_path):
    a = write(tmp_path / "a.maf", [row("GA", 100)])
    cols = [c for c in COLS if c != "HGVSc"]
    b = write(tmp_path / "b.maf", [row("GA", 100)], cols=cols)
    with pytest.raises(ValueError, match="HGVSc"):
        um.union_mafs([a, b], "PAT")


def test_column_absent_from_all_is_skipped(tmp_path):
    cols = [c for c in COLS if c != "Additional_Transcripts"]
    a = write(tmp_path / "a.maf", [row("GA", 100)], cols=cols)
    b = write(tmp_path / "b.maf", [row("GA", 100)], cols=cols)
    rows, _ = um.union_mafs([a, b], "PAT")
    assert len(rows) == 1


def test_zero_row_maf_raises(tmp_path):
    a = write(tmp_path / "a.maf", [row("GA", 100)])
    b = write(tmp_path / "b.maf", [])
    with pytest.raises(ValueError, match="no data rows"):
        um.union_mafs([a, b], "PAT")


def test_single_maf_raises(tmp_path):
    a = write(tmp_path / "a.maf", [row("GA", 100)])
    with pytest.raises(ValueError, match="at least two"):
        um.union_mafs([a], "PAT")


def test_barcode_rewritten_to_patient(tmp_path):
    a = write(tmp_path / "a.maf", [row("GA", 100)])
    b = write(tmp_path / "b.maf", [row("GB", 200)])
    rows, _ = um.union_mafs([a, b], "PAT")
    assert {r["Tumor_Sample_Barcode"] for r in rows} == {"PAT"}


def test_metrics_counts_private_per_tumor(tmp_path):
    a = write(tmp_path / "a.maf", [row("GA", 100), row("GB", 200), row("GD", 400)])
    b = write(tmp_path / "b.maf", [row("GB", 200), row("GC", 300)])
    _, m = um.union_mafs([a, b], "PAT")
    assert m["n_variants_per_tumor"] == [3, 2]
    assert m["n_private_per_tumor"] == [2, 1]
    assert m["n_annotation_conflicts"] == 0


def test_output_keeps_header_comment_lines_and_column_order_of_primary(tmp_path):
    cols_b = list(reversed(COLS))
    a = write(tmp_path / "a.maf", [row("GA", 100)], comments=["#version 2.4", "#second"])
    b = write(tmp_path / "b.maf", [row("GB", 200)], cols=cols_b, comments=["#other"])
    out, met = tmp_path / "o.maf", tmp_path / "m.tsv"
    r = subprocess.run(
        [sys.executable, str(BIN / "union_maf.py"), "--mafs", a, b,
         "--patient", "PAT", "--out", str(out), "--metrics", str(met)],
        capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    lines = out.read_text().splitlines()
    assert lines[:2] == ["#version 2.4", "#second"]
    assert lines[2].split("\t") == COLS
    assert len(lines) == 5
    assert "n_variants_union" in met.read_text()


def test_cli_conflict_exits_nonzero(tmp_path):
    a = write(tmp_path / "a.maf", [row("GA", 100)])
    b = write(tmp_path / "b.maf", [row("GZ", 100)])
    r = subprocess.run(
        [sys.executable, str(BIN / "union_maf.py"), "--mafs", a, b, "--patient", "P",
         "--out", str(tmp_path / "o.maf"), "--metrics", str(tmp_path / "m.tsv")],
        capture_output=True, text=True)
    assert r.returncode != 0 and "Hugo_Symbol" in r.stderr
