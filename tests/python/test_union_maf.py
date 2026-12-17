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


def test_three_mafs_conflict_between_tumor2_and_tumor3_raises(tmp_path):
    a = write(tmp_path / "a.maf", [row("GA", 100)])
    b = write(tmp_path / "b.maf", [row("GB", 200)])
    c = write(tmp_path / "c.maf", [row("GX", 200)])
    with pytest.raises(ValueError, match=r"Hugo_Symbol: 1"):
        um.union_mafs([a, b, c], "PAT")


def test_three_maf_metrics(tmp_path):
    a = write(tmp_path / "a.maf", [row("GA", 100), row("GB", 200)])
    b = write(tmp_path / "b.maf", [row("GB", 200), row("GC", 300)])
    c = write(tmp_path / "c.maf", [row("GC", 300), row("GD", 400), row("GA", 100)])
    rows, m = um.union_mafs([a, b, c], "PAT")
    assert m["n_variants_union"] == 4 == len(rows)
    assert m["n_variants_per_tumor"] == [2, 2, 3]
    assert m["n_private_per_tumor"] == [0, 0, 1]


def test_zero_overlap_is_sum_of_inputs(tmp_path):
    a = write(tmp_path / "a.maf", [row("GA", 100), row("GB", 200)])
    b = write(tmp_path / "b.maf", [row("GC", 300)])
    _, m = um.union_mafs([a, b], "PAT")
    assert m["n_variants_union"] == 3
    assert m["n_private_per_tumor"] == m["n_variants_per_tumor"] == [2, 1]
    assert m["n_annotation_conflicts"] == 0


def test_crlf_maf_vs_lf_maf_no_false_conflict(tmp_path):
    a = write(tmp_path / "a.maf", [row("GA", 100)], comments=["#v"])
    b = tmp_path / "b.maf"
    write(b, [row("GA", 100)], comments=["#v"])
    b.write_bytes(b.read_bytes().replace(b"\n", b"\r\n"))
    rows, m = um.union_mafs([a, str(b)], "PAT")
    assert m["n_annotation_conflicts"] == 0 and len(rows) == 1


def test_ragged_row_raises_naming_file_and_count(tmp_path):
    a = write(tmp_path / "a.maf", [row("GA", 100)])
    b = tmp_path / "b.maf"
    write(b, [row("GA", 100), row("GB", 200)])
    lines = b.read_text().splitlines()
    lines[-1] = "\t".join(lines[-1].split("\t")[:5])
    b.write_text("\n".join(lines) + "\n")
    with pytest.raises(ValueError, match=r"b\.maf: 1 data line"):
        um.union_mafs([a, str(b)], "PAT")


def test_duplicate_key_within_one_tumor_fails(tmp_path):
    # was test_duplicate_keys_counted: duplicates were only counted; now a hard failure
    a = write(tmp_path / "a.maf", [row("GA", 100), row("GA", 100), row("GB", 200)])
    b = write(tmp_path / "b.maf", [row("GB", 200)])
    with pytest.raises(ValueError, match=r"duplicate variant key.*a\.maf: 1"):
        um.union_mafs([a, b], "PAT")
    out, met = tmp_path / "u.maf", tmp_path / "m.tsv"
    rc = um.main(["--mafs", a, b, "--patient", "PAT", "--out", str(out), "--metrics", str(met)])
    assert rc == 1 and not out.exists()
    assert "n_duplicate_keys_per_tumor\t1,0" in met.read_text()


def test_literal_double_quote_cell_equals_empty(tmp_path):
    a = write(tmp_path / "a.maf", [row("GA", 100, Additional_Transcripts="")])
    b = write(tmp_path / "b.maf", [row("GA", 100, Additional_Transcripts='""')])
    _, m = um.union_mafs([a, b], "PAT")
    assert m["n_annotation_conflicts"] == 0
    c = write(tmp_path / "c.maf", [row("GA", 100, Additional_Transcripts="TX9")])
    with pytest.raises(ValueError, match="Additional_Transcripts: 1"):
        um.union_mafs([a, c], "PAT")


def test_duplicate_with_different_annotation_is_conflict(tmp_path):
    a = write(tmp_path / "a.maf", [row("GA", 100), row("GZ", 100)])
    b = write(tmp_path / "b.maf", [row("GA", 100)])
    with pytest.raises(ValueError, match=r"Hugo_Symbol: 1.*duplicate variant key"):
        um.union_mafs([a, b], "PAT")


def test_metrics_tsv_layout_and_written_on_conflict(tmp_path):
    a = write(tmp_path / "a.maf", [row("GA", 100)])
    b = write(tmp_path / "b.maf", [row("GZ", 100)])
    met = tmp_path / "m.tsv"
    r = subprocess.run(
        [sys.executable, str(BIN / "union_maf.py"), "--mafs", a, b, "--patient", "P",
         "--out", str(tmp_path / "o.maf"), "--metrics", str(met)],
        capture_output=True, text=True)
    assert r.returncode != 0
    lines = met.read_text().splitlines()
    assert lines[0] == "metric\tvalue"
    assert [l.split("\t")[0] for l in lines[1:]] == [
        "n_variants_union", "n_variants_per_tumor", "n_private_per_tumor",
        "n_duplicate_keys_per_tumor", "n_annotation_conflicts",
        "n_chr_prefixed_per_tumor"]
    assert lines[5] == "n_annotation_conflicts\t1"


# ---- chr-prefix handling -----------------------------------------------------------------

def test_union_chr1_and_1_are_same_variant(tmp_path):
    a = write(tmp_path / "a.maf", [row("GA", 100, Chromosome="chr1")])
    b = write(tmp_path / "b.maf", [row("GA", 100, Chromosome="1")])
    rows, m = um.union_mafs([a, b], "PAT")
    assert len(rows) == 1
    assert m["n_variants_union"] == 1 and m["n_annotation_conflicts"] == 0
    assert m["n_private_per_tumor"] == [0, 0]


def test_union_output_chromosome_is_bare(tmp_path):
    a = write(tmp_path / "a.maf", [row("GA", 100, Chromosome="chr1"),
                                   row("GB", 200, Chromosome="chrM"),
                                   row("GC", 300, Chromosome="CHRX")])
    b = write(tmp_path / "b.maf", [row("GA", 100, Chromosome="1"),
                                   row("GD", 400, Chromosome="chr2")])
    for order in ([a, b], [b, a]):
        chroms = {r["Hugo_Symbol"]: r["Chromosome"] for r in um.union_mafs(order, "PAT")[0]}
        assert chroms == {"GA": "1", "GB": "MT", "GC": "X", "GD": "2"}


def test_mixed_prefix_counted_in_metrics(tmp_path):
    a = write(tmp_path / "a.maf", [row("GA", 100, Chromosome="chr1"),
                                   row("GB", 200, Chromosome="CHR2")])
    b = write(tmp_path / "b.maf", [row("GA", 100, Chromosome="1"),
                                   row("GB", 200, Chromosome="2")])
    rows, m = um.union_mafs([a, b], "PAT")
    assert len(rows) == 2
    assert m["n_chr_prefixed_per_tumor"] == [2, 0]
    assert list(m)[-1] == "n_chr_prefixed_per_tumor"  # appended after the five original rows


def test_mitochondrial_spellings_are_one_variant_other_chroms_are_not(tmp_path):
    a = write(tmp_path / "a.maf", [row("GA", 100, Chromosome="chrM"),
                                   row("GB", 200, Chromosome="chr1")])
    b = write(tmp_path / "b.maf", [row("GA", 100, Chromosome="MT"),
                                   row("GB", 200, Chromosome="chr2")])
    c = write(tmp_path / "c.maf", [row("GA", 100, Chromosome="M")])
    rows, m = um.union_mafs([a, b, c], "PAT")
    assert m["n_variants_union"] == 3  # MT variant shared; chr1 and chr2 distinct
    assert m["n_private_per_tumor"] == [1, 1, 0]


def test_cli_metrics_layout_order(tmp_path):
    a = write(tmp_path / "a.maf", [row("GA", 100, Chromosome="chr1")])
    b = write(tmp_path / "b.maf", [row("GA", 100)])
    met = tmp_path / "m.tsv"
    r = subprocess.run(
        [sys.executable, str(BIN / "union_maf.py"), "--mafs", a, b, "--patient", "P",
         "--out", str(tmp_path / "o.maf"), "--metrics", str(met)],
        capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    lines = met.read_text().splitlines()
    assert lines[0] == "metric\tvalue"
    assert [ln.split("\t")[0] for ln in lines[1:]] == [
        "n_variants_union", "n_variants_per_tumor", "n_private_per_tumor",
        "n_duplicate_keys_per_tumor", "n_annotation_conflicts", "n_chr_prefixed_per_tumor"]
    assert lines[-1] == "n_chr_prefixed_per_tumor\t1,0"
