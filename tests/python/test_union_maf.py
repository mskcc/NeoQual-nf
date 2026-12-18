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


# ---------------------------------------------------------------- GBCMS site list (Ruling 3/4)
GBCMS_EXTRA = ["End_Position", "Tumor_Seq_Allele1", "Matched_Norm_Sample_Barcode",
               "t_ref_count", "n_ref_count", "n_alt_count"]
GCOLS = COLS + GBCMS_EXTRA
CANON = [str(i) for i in range(1, 23)] + ["X", "Y"]


def grow(gene, pos, chrom="1", **over):
    """A union-input row carrying all 14 columns GBCMS requires. Tumor_Seq_Allele1 is a
    DIFFERENT alt on purpose (so the Allele1 := Reference_Allele rewrite is observable)."""
    d = row(gene, pos, Chromosome=chrom, End_Position=str(pos), Tumor_Seq_Allele1="G",
            Matched_Norm_Sample_Barcode="NORM", t_ref_count="10", n_ref_count="20",
            n_alt_count="0")
    d.update(over)
    return d


def fai(path, names):
    path.write_text("".join(f"{n}\t2000\t{3 + i * 2040}\t60\t61\n" for i, n in enumerate(names)))
    return str(path)


def read_sites(path):
    lines = pathlib.Path(path).read_text().split("\n")
    assert lines[-1] == ""
    header = lines[0].split("\t")
    return header, [dict(zip(header, ln.split("\t"))) for ln in lines[1:-1]]


def sites_for(tmp_path, maf_rows_a, maf_rows_b, names=CANON, cols=GCOLS):
    a = write(tmp_path / "a.maf", maf_rows_a, cols=cols)
    b = write(tmp_path / "b.maf", maf_rows_b, cols=cols)
    rows, _ = um.union_mafs([a, b], "PAT")
    out = tmp_path / "PAT.gbcms_sites.maf"
    counts = um.write_gbcms_sites(rows, fai(tmp_path / "ref.fa.fai", names), str(out))
    return rows, counts, out


def test_contig_style_bare(tmp_path):
    assert um.contig_style(fai(tmp_path / "r.fai", CANON + ["MT", "GL000192.1"])) == "bare"
    # the two-contig test reference (contigs 1, 2) is bare too
    assert um.contig_style(fai(tmp_path / "r2.fai", ["1", "2"])) == "bare"


def test_contig_style_chr(tmp_path):
    assert um.contig_style(fai(tmp_path / "r.fai", ["chr" + c for c in CANON] + ["chrM"])) == "chr"


def test_contig_style_unrecognised_raises(tmp_path):
    p = fai(tmp_path / "r.fai", ["contigA", "contigB", "contigC", "contigD", "contigE", "contigF"])
    with pytest.raises(ValueError) as e:
        um.contig_style(p)
    msg = str(e.value)
    assert "chr" in msg and "bare" in msg
    assert "contigA" in msg and "contigE" in msg and "contigF" not in msg


def test_sites_maf_has_one_row_per_variant(tmp_path):
    rows, counts, out = sites_for(tmp_path, [grow("GA", 100), grow("GB", 200)],
                                  [grow("GB", 200), grow("GC", 300, chrom="2")])
    _, srows = read_sites(out)
    assert len(srows) == len(rows) == 3
    assert counts["n_sites_gbcms"] == 3
    assert [(r["Chromosome"], r["Start_Position"]) for r in srows] == [("1", "100"), ("1", "200"), ("2", "300")]


def test_sites_allele1_is_reference_allele(tmp_path):
    _, _, out = sites_for(tmp_path, [grow("GA", 100)], [grow("GB", 200, Reference_Allele="A")])
    _, srows = read_sites(out)
    assert all(r["Tumor_Seq_Allele1"] == r["Reference_Allele"] for r in srows)
    assert [r["Tumor_Seq_Allele1"] for r in srows] == ["C", "A"]
    assert all(r["Tumor_Seq_Allele2"] == "T" for r in srows)


def test_sites_barcode_is_patient(tmp_path):
    _, _, out = sites_for(tmp_path, [grow("GA", 100)], [grow("GB", 200)])
    _, srows = read_sites(out)
    assert {r["Tumor_Sample_Barcode"] for r in srows} == {"PAT"}


def test_sites_drops_noncanonical_and_counts_them(tmp_path):
    _, counts, out = sites_for(
        tmp_path, [grow("GA", 100), grow("MTG", 300, chrom="MT")],
        [grow("GB", 200), grow("GLG", 400, chrom="GL000192.1")])
    _, srows = read_sites(out)
    assert [r["Hugo_Symbol"] for r in srows] == ["GA", "GB"]
    assert counts["n_sites_noncanonical"] == 2
    assert counts["n_sites_gbcms"] == 2


def test_sites_renames_contigs_to_fai_style(tmp_path):
    _, _, out = sites_for(tmp_path, [grow("GA", 100)], [grow("GB", 200, chrom="X")],
                          names=["chr1", "chr2", "chrX"])
    _, srows = read_sites(out)
    assert [r["Chromosome"] for r in srows] == ["chr1", "chrX"]


def test_sites_requires_14_gbcms_columns(tmp_path):
    cols = [c for c in GCOLS if c != "End_Position"]
    with pytest.raises(ValueError, match="End_Position"):
        sites_for(tmp_path, [grow("GA", 100)], [grow("GB", 200)], cols=cols)


def test_sites_empty_variant_classification_raises(tmp_path):
    with pytest.raises(ValueError, match=r"Variant_Classification.*\b2\b"):
        sites_for(tmp_path, [grow("GA", 100, Variant_Classification=""), grow("GC", 300)],
                  [grow("GB", 200, Variant_Classification="")])


def test_sites_metrics_counts_multiallelic_positions(tmp_path):
    _, counts, _ = sites_for(
        tmp_path, [grow("GA", 100), grow("GA", 100, Tumor_Seq_Allele2="A"), grow("GB", 200)],
        [grow("GC", 300), grow("GC", 300, Tumor_Seq_Allele2="G")])
    assert counts["n_multiallelic_positions"] == 2
    assert counts["n_sites_gbcms"] == 5


def test_gbcms_sites_without_fai_raises(tmp_path):
    a = write(tmp_path / "a.maf", [grow("GA", 100)], cols=GCOLS)
    b = write(tmp_path / "b.maf", [grow("GB", 200)], cols=GCOLS)
    base = [sys.executable, str(BIN / "union_maf.py"), "--mafs", a, b, "--patient", "PAT",
            "--out", str(tmp_path / "o.maf"), "--metrics", str(tmp_path / "m.tsv")]
    r = subprocess.run(base + ["--gbcms-sites", str(tmp_path / "s.maf")], capture_output=True, text=True)
    assert r.returncode != 0 and "--fai" in r.stderr
    r = subprocess.run(base + ["--fai", fai(tmp_path / "r.fai", CANON)], capture_output=True, text=True)
    assert r.returncode != 0 and "--gbcms-sites" in r.stderr
    # both given: sites written, and the three counts are merged into union_metrics.tsv
    r = subprocess.run(base + ["--fai", str(tmp_path / "r.fai"), "--gbcms-sites", str(tmp_path / "s.maf")],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    met = dict(ln.split("\t") for ln in (tmp_path / "m.tsv").read_text().splitlines()[1:])
    assert (met["n_sites_gbcms"], met["n_sites_noncanonical"], met["n_multiallelic_positions"]) == ("2", "0", "0")
    assert (tmp_path / "s.maf").read_bytes().count(b"\r") == 0
    assert not (tmp_path / "s.maf").read_text().startswith("#")


def test_sites_contig_missing_from_fai_raises(tmp_path):
    with pytest.raises(ValueError) as e:
        sites_for(tmp_path, [grow("GA", 100), grow("GB", 200, chrom="2")],
                  [grow("GC", 300, chrom="2"), grow("GD", 400, chrom="X")], names=["chr1"])
    msg = str(e.value)
    assert "chr2: 2 row(s)" in msg and "chrX: 1 row(s)" in msg and "3 site(s)" in msg
    assert "chr1:" not in msg


def test_sites_indels_written_verbatim(tmp_path):
    dele = grow("GDEL", 100, Reference_Allele="CA", Tumor_Seq_Allele2="-", Variant_Type="DEL",
                End_Position="101")
    ins = grow("GINS", 200, Reference_Allele="-", Tumor_Seq_Allele2="TG", Variant_Type="INS",
               End_Position="201")
    _, _, out = sites_for(tmp_path, [dele], [ins])
    _, srows = read_sites(out)
    got = [(r["Start_Position"], r["End_Position"], r["Reference_Allele"], r["Tumor_Seq_Allele1"],
            r["Tumor_Seq_Allele2"], r["Variant_Type"]) for r in srows]
    assert got == [("100", "101", "CA", "CA", "-", "DEL"), ("200", "201", "-", "-", "TG", "INS")]


def test_sites_chr_maf_to_bare_fai(tmp_path):
    _, _, out = sites_for(tmp_path, [grow("GA", 100, chrom="chr1")], [grow("GB", 200, chrom="chrX")],
                          names=["1", "2", "X"])
    _, srows = read_sites(out)
    assert [r["Chromosome"] for r in srows] == ["1", "X"]


def test_sites_chr_maf_to_chr_fai_no_double_prefix(tmp_path):
    _, _, out = sites_for(tmp_path, [grow("GA", 100, chrom="chr1")], [grow("GB", 200, chrom="chrX")],
                          names=["chr1", "chr2", "chrX"])
    _, srows = read_sites(out)
    assert [r["Chromosome"] for r in srows] == ["chr1", "chrX"]


def test_sites_multiallelic_both_alleles_written(tmp_path):
    _, _, out = sites_for(tmp_path, [grow("GA", 100), grow("GA", 100, Tumor_Seq_Allele2="A")],
                          [grow("GB", 200)])
    _, srows = read_sites(out)
    at100 = [r for r in srows if r["Start_Position"] == "100"]
    assert sorted(r["Tumor_Seq_Allele2"] for r in at100) == ["A", "T"]
    assert all(r["Tumor_Seq_Allele1"] == "C" for r in at100)


def test_sites_none_cell_raises(tmp_path):
    rows = [dict(grow("GA", 100)), dict(grow("GB", 200))]
    rows[1]["n_alt_count"] = None
    with pytest.raises(ValueError, match=r"1 union row\(s\) have missing \(None\) cells"):
        um.write_gbcms_sites(rows, fai(tmp_path / "r.fai", CANON), str(tmp_path / "s.maf"))
    assert not (tmp_path / "s.maf").exists()


# Real GBCMS 1.2.x drops an EMPTY last field when it splits a site-list row and then reads past
# the row (segfault, plan G7). The site list must never end a row in an empty field.
def test_sites_last_field_never_empty_and_rows_same_width(tmp_path):
    # last union column (n_alt_count) empty on every row: the case that crashed real GBCMS
    cols = [c for c in GCOLS if c != "n_alt_count"] + ["n_alt_count"]
    _, _, out = sites_for(tmp_path, [grow("GA", 100, n_alt_count="")],
                          [grow("GB", 200, n_alt_count="", Additional_Transcripts="")], cols=cols)
    lines = out.read_text().split("\n")[:-1]
    widths = {len(ln.split("\t")) for ln in lines}
    assert widths == {len(lines[0].split("\t"))}
    assert lines[0].split("\t")[-1] == "gbcms_pad"
    assert all(ln.split("\t")[-1] == "." for ln in lines[1:])


def test_sites_empty_count_cells_written_as_zero(tmp_path):
    _, _, out = sites_for(tmp_path, [grow("GA", 100, t_ref_count="", n_alt_count="")],
                          [grow("GB", 200, t_alt_count="", n_ref_count="")])
    _, srows = read_sites(out)
    for c in ("t_ref_count", "t_alt_count", "n_ref_count", "n_alt_count"):
        assert all(r[c] != "" for r in srows), c
    assert srows[0]["t_ref_count"] == "0" and srows[0]["n_alt_count"] == "0"
    assert srows[1]["t_alt_count"] == "0" and srows[1]["n_ref_count"] == "0"
    assert srows[0]["n_ref_count"] == "20"


def test_sites_union_with_pad_column_raises(tmp_path):
    with pytest.raises(ValueError, match="gbcms_pad"):
        sites_for(tmp_path, [grow("GA", 100, gbcms_pad="x")], [grow("GB", 200, gbcms_pad="x")],
                  cols=GCOLS + ["gbcms_pad"])


def test_committed_fixture_site_list_last_field_non_empty():
    lines = (HERE.parent / "fixtures" / "multisample" / "gbcms_sites.maf").read_text().split("\n")[:-1]
    width = len(lines[0].split("\t"))
    assert all(len(ln.split("\t")) == width and ln.split("\t")[-1] != "" for ln in lines)


# Empty Hugo_Symbol is routine (intergenic / non-coding rows): the SITE LIST gets `Unknown`
# (GBCMS exits on an empty value), the union MAF keeps the real empty value, and the rows are
# counted (n_empty_hugo). Variant_Classification stays a hard error (see the test above).
def test_sites_empty_hugo_symbol_placeholder_counted_union_untouched(tmp_path):
    rows, counts, out = sites_for(
        tmp_path, [grow("", 100), grow("GB", 200)],
        [grow('""', 300), grow("GD", 400)])
    _, srows = read_sites(out)
    assert [r["Hugo_Symbol"] for r in srows] == ["Unknown", "GB", "Unknown", "GD"]
    assert counts["n_empty_hugo"] == 2
    # the union rows (what union.maf is written from) are untouched
    assert [r["Hugo_Symbol"] for r in rows] == ["", "GB", '""', "GD"]


def test_sites_no_empty_hugo_counts_zero(tmp_path):
    _, counts, out = sites_for(tmp_path, [grow("GA", 100)], [grow("GB", 200)])
    _, srows = read_sites(out)
    assert counts["n_empty_hugo"] == 0
    assert "Unknown" not in {r["Hugo_Symbol"] for r in srows}


def test_cli_empty_hugo_symbol_passes_and_union_maf_keeps_empty(tmp_path):
    a = write(tmp_path / "a.maf", [grow("", 100), grow("GB", 200)], cols=GCOLS)
    b = write(tmp_path / "b.maf", [grow("GC", 300)], cols=GCOLS)
    r = subprocess.run([sys.executable, str(BIN / "union_maf.py"), "--mafs", a, b, "--patient", "PAT",
                        "--out", str(tmp_path / "o.maf"), "--metrics", str(tmp_path / "m.tsv"),
                        "--fai", fai(tmp_path / "r.fai", CANON), "--gbcms-sites", str(tmp_path / "s.maf")],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    met = dict(ln.split("\t") for ln in (tmp_path / "m.tsv").read_text().splitlines()[1:])
    assert met["n_empty_hugo"] == "1"
    _, urows = read_sites(tmp_path / "o.maf")
    assert [u["Hugo_Symbol"] for u in urows] == ["", "GB", "GC"]
    _, srows = read_sites(tmp_path / "s.maf")
    assert [s["Hugo_Symbol"] for s in srows] == ["Unknown", "GB", "GC"]


# ------------------------------------------------- build / coordinate checks (Ruling 21)
# The committed 2 kb test reference (contigs 1 and 2, 2000 bp each, 60-char lines). Expected
# bases come from a plain parse of ref.fa here, independent of the .fai offsets the script uses.
FX = HERE.parent / "fixtures" / "multisample"
REF_FA, REF_FAI = FX / "ref.fa", FX / "ref.fa.fai"


def ref_seqs(path=REF_FA):
    seqs, cur = {}, None
    for ln in path.read_text().splitlines():
        if ln.startswith(">"):
            cur = ln[1:].split()[0]
            seqs[cur] = []
        else:
            seqs[cur].append(ln.strip())
    return {k: "".join(v) for k, v in seqs.items()}


SEQ = ref_seqs()


def snv(gene, chrom, pos, ref=None, **over):
    """A SNP union row whose Reference_Allele is the fixture FASTA's base unless `ref` is given."""
    ref = ref or SEQ[chrom][pos - 1]
    alt = "A" if ref != "A" else "C"
    return grow(gene, pos, chrom=chrom, Reference_Allele=ref, Tumor_Seq_Allele2=alt, **over)


def fx_sites(tmp_path, rows, fasta=REF_FA, fai_path=REF_FAI, **kw):
    out = tmp_path / "s.maf"
    return um.write_gbcms_sites(rows, str(fai_path), str(out), fasta and str(fasta), **kw), out


def test_fixture_sites_match_reference_all_checked(tmp_path):
    rows = [snv("GA", "1", 200), snv("GB", "1", 600), snv("GC", "2", 500), snv("GD", "2", 1500),
            snv("GE", "1", 1), snv("GF", "2", 2000)]  # first and last base of each contig
    counts, out = fx_sites(tmp_path, rows)
    assert (counts["ref_check"], counts["n_ref_checked"], counts["n_ref_mismatch"],
            counts["frac_ref_mismatch"]) == ("checked", 6, 0, "0.0000")
    assert out.exists()


def test_position_past_contig_end_fails_with_count_and_first_example(tmp_path):
    rows = [snv("GA", "1", 200), grow("GB", 2001, chrom="1"), grow("GC", 999999, chrom="2")]
    with pytest.raises(ValueError) as e:
        fx_sites(tmp_path, rows, fasta=None)
    msg = str(e.value)
    assert "2 site(s) outside their contig" in msg and "0 site(s) with a position" in msg
    assert "first: 1:2001-2001 (contig length 2000)" in msg
    assert not (tmp_path / "s.maf").exists()


def test_end_position_past_contig_end_fails(tmp_path):
    rows = [grow("GDEL", 1999, chrom="1", Reference_Allele="CCC", Tumor_Seq_Allele2="-",
                 Variant_Type="DEL", End_Position="2001")]
    with pytest.raises(ValueError, match=r"1 site\(s\) outside their contig"):
        fx_sites(tmp_path, rows, fasta=None)


@pytest.mark.parametrize("start", ["0", "200.0", "", "-5"])
def test_position_zero_or_not_an_integer_fails(tmp_path, start):
    rows = [snv("GA", "1", 200), grow("GB", 300, chrom="1", Start_Position=start)]
    with pytest.raises(ValueError, match=r"GBCMS site list: .*first: 1:"):
        fx_sites(tmp_path, rows, fasta=None)


def test_ref_mismatch_above_threshold_fails_with_fraction_and_examples(tmp_path):
    # a MAF of another build against a FASTA with the same contig names: wrong ref bases
    wrong = {b: next(x for x in "ACGT" if x != b) for b in "ACGT"}
    rows = [snv("G%d" % p, "1", p, ref=wrong[SEQ["1"][p - 1]]) for p in (100, 300, 500, 700)]
    with pytest.raises(ValueError) as e:
        fx_sites(tmp_path, rows)
    msg = str(e.value)
    assert "4 of 4 sampled SNP sites (1.0000, max 0.02)" in msg
    assert f"1:100 MAF {wrong[SEQ['1'][99]]} vs FASTA {SEQ['1'][99]}" in msg
    assert not (tmp_path / "s.maf").exists()


def test_ref_mismatch_fraction_at_or_below_threshold_passes_and_is_counted(tmp_path):
    good = [snv("G%d" % p, "2", p) for p in (100, 200, 300)]
    bad = snv("GX", "2", 400, ref=next(x for x in "ACGT" if x != SEQ["2"][399]))
    counts, _ = fx_sites(tmp_path, good + [bad], max_ref_mismatch_frac=0.25)
    assert (counts["n_ref_checked"], counts["n_ref_mismatch"], counts["frac_ref_mismatch"]) == (4, 1, "0.2500")
    with pytest.raises(ValueError, match=r"1 of 4 sampled SNP sites \(0.2500, max 0.2\)"):
        fx_sites(tmp_path, good + [bad], max_ref_mismatch_frac=0.2)


def test_ref_check_samples_at_most_n_sites_evenly(tmp_path):
    rows = [snv("G%d" % p, "1", p) for p in range(10, 2000, 10)]  # 199 SNP sites
    counts, _ = fx_sites(tmp_path, rows, ref_check_n=20)
    assert counts["n_ref_checked"] == 20 and counts["n_ref_mismatch"] == 0
    # only every ~10th site is read: a wrong base outside the sample is not seen ...
    rows[1] = snv("G20", "1", 20, ref=next(x for x in "ACGT" if x != SEQ["1"][19]))
    counts, _ = fx_sites(tmp_path, rows, ref_check_n=20)
    assert counts["n_ref_mismatch"] == 0
    # ... and one inside it is (index 0 is always sampled)
    rows[0] = snv("G10", "1", 10, ref=next(x for x in "ACGT" if x != SEQ["1"][9]))
    counts, _ = fx_sites(tmp_path, rows, ref_check_n=20, max_ref_mismatch_frac=0.5)
    assert counts["n_ref_mismatch"] == 1


def test_ref_check_only_snp_sites(tmp_path):
    dele = grow("GDEL", 1002, chrom="1", Reference_Allele="ZZ", Tumor_Seq_Allele2="-",
                Variant_Type="DEL", End_Position="1003")
    counts, _ = fx_sites(tmp_path, [dele])
    assert (counts["ref_check"], counts["n_ref_checked"], counts["frac_ref_mismatch"]) == ("no_snv_sites", 0, "NA")


def test_ref_check_without_fasta_is_an_explicit_skip(tmp_path):
    counts, _ = fx_sites(tmp_path, [snv("GA", "1", 200, ref="G" if SEQ["1"][199] != "G" else "T")], fasta=None)
    assert (counts["ref_check"], counts["n_ref_checked"], counts["frac_ref_mismatch"]) == ("skipped_no_fasta", 0, "NA")


def test_gzip_fasta_is_not_read_and_says_so(tmp_path, capsys):
    import gzip
    gz = tmp_path / "ref.fa"
    gz.write_bytes(gzip.compress(REF_FA.read_bytes()))
    counts, _ = fx_sites(tmp_path, [snv("GA", "1", 200)], fasta=gz)
    assert counts["ref_check"] == "skipped_not_plain_text" and counts["n_ref_checked"] == 0
    assert "gzip-compressed" in capsys.readouterr().err


def test_fai_of_another_fasta_fails(tmp_path):
    short = tmp_path / "ref.fa"
    short.write_bytes(REF_FA.read_bytes()[:3000])  # contig 2 cut short
    with pytest.raises(ValueError, match=r"does not fit it: contig 2 ends at byte 4073, the file has 3000"):
        fx_sites(tmp_path, [snv("GA", "1", 200)], fasta=short)


def test_fai_line_missing_columns_fails(tmp_path):
    bad = tmp_path / "ref.fa.fai"
    bad.write_text("1\t2000\t3\t60\t61\n2\t2000\n")  # contig 2: offset/linebases/linewidth missing
    with pytest.raises(ValueError, match=r"line 2 is not a .fai line"):
        fx_sites(tmp_path, [snv("GA", "1", 200)], fai_path=bad)


def test_cli_ref_check_metrics_and_failure(tmp_path):
    def run(ref_a, extra=()):
        a = write(tmp_path / "a.maf", [snv("GA", "1", 200, ref=ref_a)], cols=GCOLS)
        b = write(tmp_path / "b.maf", [snv("GB", "2", 500)], cols=GCOLS)
        return subprocess.run([sys.executable, str(BIN / "union_maf.py"), "--mafs", a, b, "--patient", "PAT",
                               "--out", str(tmp_path / "o.maf"), "--metrics", str(tmp_path / "m.tsv"),
                               "--fai", str(REF_FAI), "--gbcms-sites", str(tmp_path / "s.maf"),
                               "--fasta", str(REF_FA), *extra], capture_output=True, text=True)
    r = run(SEQ["1"][199])
    assert r.returncode == 0, r.stderr
    met = dict(ln.split("\t") for ln in (tmp_path / "m.tsv").read_text().splitlines()[1:])
    assert [k for k in met][-5:] == ["n_empty_hugo", "n_ref_checked", "n_ref_mismatch", "frac_ref_mismatch", "ref_check"]
    assert (met["n_ref_checked"], met["n_ref_mismatch"], met["frac_ref_mismatch"], met["ref_check"]) == ("2", "0", "0.0000", "checked")
    wrong = next(x for x in "ACGT" if x != SEQ["1"][199])
    r = run(wrong)
    assert r.returncode == 1 and "1 of 2 sampled SNP sites (0.5000, max 0.02)" in r.stderr
    r = run(wrong, ["--max-ref-mismatch-frac", "0.5"])
    assert r.returncode == 0, r.stderr
    r = run(wrong, ["--max-ref-mismatch-frac", "1.5"])
    assert r.returncode == 2 and "--max-ref-mismatch-frac" in r.stderr
