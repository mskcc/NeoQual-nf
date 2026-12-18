import pathlib
import subprocess
import sys

import pytest

HERE = pathlib.Path(__file__).parent
BIN = HERE.parent.parent / "bin"
sys.path.insert(0, str(BIN))
import split_genotyped_maf as sg  # noqa: E402

SAMPLES = ["tA", "tB", "tC"]
UNION_COLS = [
    "Hugo_Symbol", "Chromosome", "Start_Position", "End_Position", "Variant_Classification",
    "Variant_Type", "Reference_Allele", "Tumor_Seq_Allele1", "Tumor_Seq_Allele2",
    "Tumor_Sample_Barcode", "HGVSp_Short", "Feature", "t_depth", "t_ref_count", "t_alt_count",
    "FILTER",
]
# GBCMS --omaf columns the splitter reads (the real table has 42; the rest are irrelevant here)
GT_COLS = ["Hugo_Symbol", "Chromosome", "Start_Position", "End_Position",
           "Variant_Classification", "Variant_Type", "Reference_Allele", "Tumor_Seq_Allele1",
           "Tumor_Seq_Allele2", "Tumor_Sample_Barcode", "t_ref_count", "t_alt_count",
           "Caller", "t_total_count", "t_variant_frequency"]

# (gene, chrom, pos, ref, alt, vtype)
VARIANTS = [
    ("GENEA", "1", "200", "T", "A", "SNP"),
    ("GENEB", "1", "600", "A", "C", "SNP"),
    ("GENEC", "1", "1002", "CC", "-", "DEL"),
    ("GENED", "2", "500", "A", "C", "SNP"),
    ("GENED", "2", "500", "A", "G", "SNP"),
]


def urow(gene, chrom, pos, ref, alt, vtype, **over):
    d = {
        "Hugo_Symbol": gene, "Chromosome": chrom, "Start_Position": pos,
        "End_Position": str(int(pos) + len(ref) - 1), "Variant_Classification": "Missense_Mutation",
        "Variant_Type": vtype, "Reference_Allele": ref, "Tumor_Seq_Allele1": ref,
        "Tumor_Seq_Allele2": alt, "Tumor_Sample_Barcode": "synpat",
        "HGVSp_Short": f"p.{gene}{pos}X", "Feature": f"TX_{gene}", "t_depth": "99",
        "t_ref_count": "90", "t_alt_count": "9", "FILTER": "PASS",
    }
    d.update(over)
    return d


def counts(vi, si):
    """Deterministic, distinct per cell: ref, alt, total."""
    ref, alt = 10 + vi + si, (vi + 2 * si) % 4
    return ref, alt, ref + alt + 1


def grow(v, sample, vi, si, chrom_style="", cell=None, **over):
    gene, chrom, pos, ref, alt, vtype = v
    r, a, t = cell if cell is not None else counts(vi, si)
    d = {
        "Hugo_Symbol": gene, "Chromosome": chrom_style + chrom, "Start_Position": pos,
        "End_Position": str(int(pos) + len(ref) - 1),
        "Variant_Classification": "Missense_Mutation", "Variant_Type": vtype,
        "Reference_Allele": ref, "Tumor_Seq_Allele1": ref, "Tumor_Seq_Allele2": alt,
        "Tumor_Sample_Barcode": sample, "t_ref_count": str(r), "t_alt_count": str(a),
        "Caller": "", "t_total_count": str(t), "t_variant_frequency": "0",
    }
    d.update(over)
    return d


def write(path, rows, cols, comments=()):
    lines = list(comments) + ["\t".join(cols)]
    for r in rows:
        lines.append("\t".join(r.get(c, "") for c in cols))
    path.write_text("\n".join(lines) + "\n")
    return str(path)


def genotyped_rows(variants=VARIANTS, samples=SAMPLES, chrom_style="", cells=None):
    """One row per (variant, sample), sorted by sample then variant (NOT input order), as a
    reminder that real GBCMS sorts and the splitter must key, never rely on order."""
    out = []
    for si, s in enumerate(samples):
        for vi, v in enumerate(variants):
            cell = (cells or {}).get((vi, s))
            out.append(grow(v, s, vi, si, chrom_style, cell))
    return list(reversed(out))


def union_rows(variants=VARIANTS):
    return [urow(*v) for v in variants]


# called: tA calls V0,V1; tB calls V1,V2,V3; tC calls V4
CALLED = {"tA": {0, 1}, "tB": {1, 2, 3}, "tC": {4}}


def called_by_sample(variants=VARIANTS, called=CALLED):
    return {s: {sg.variant_key(urow(*variants[i])) for i in idx} for s, idx in called.items()}


def fixture(tmp_path, chrom_style="", cells=None, g_rows=None, u_rows=None):
    g = write(tmp_path / "g.maf", g_rows if g_rows is not None
              else genotyped_rows(chrom_style=chrom_style, cells=cells), GT_COLS)
    u = write(tmp_path / "u.maf", u_rows if u_rows is not None else union_rows(), UNION_COLS,
              comments=["#version 2.4"])
    called = []
    for s, idx in CALLED.items():
        p = write(tmp_path / f"{s}.called.maf", [urow(*VARIANTS[i]) for i in idx], UNION_COLS)
        called.append(f"{s}={p}")
    return g, u, called


def run_split(tmp_path, **kw):
    g, u, _ = fixture(tmp_path, **kw)
    _, _, urs = sg.read_union(u)
    return sg.split(urs, sg.read_genotyped(g), SAMPLES, called_by_sample())


def run_cli(tmp_path, extra=(), **kw):
    g, u, called = fixture(tmp_path, **kw)
    out = tmp_path / "out"
    out.mkdir()
    cmd = [sys.executable, str(BIN / "split_genotyped_maf.py"), "--genotyped", g, "--union", u,
           "--samples", *SAMPLES, "--called", *called, "--out-dir", str(out),
           "--metrics", str(out / "pat.genotype_metrics.tsv"), *extra]
    return subprocess.run(cmd, capture_output=True, text=True), out


def read_tsv(path):
    lines = [ln for ln in pathlib.Path(path).read_text().split("\n") if ln and not ln.startswith("#")]
    h = lines[0].split("\t")
    return h, [dict(zip(h, ln.split("\t"))) for ln in lines[1:]]


def metrics(path):
    _, rows = read_tsv(path)
    return {r["metric"]: r["value"] for r in rows}


def test_every_variant_gets_s_rows(tmp_path):
    per, m = run_split(tmp_path)
    assert list(per) == SAMPLES
    for s in SAMPLES:
        assert [sg.variant_key(r) for r in per[s]] == [sg.variant_key(urow(*v)) for v in VARIANTS]
        assert all(r["Tumor_Sample_Barcode"] == s for r in per[s])
    assert m["n_variants"] == len(VARIANTS)
    assert m["n_samples"] == 3
    assert m["n_cells"] == 3 * len(VARIANTS)


def test_annotation_restored_from_union(tmp_path):
    per, _ = run_split(tmp_path)
    for s in SAMPLES:
        for r, v in zip(per[s], VARIANTS):
            assert r["HGVSp_Short"] == f"p.{v[0]}{v[2]}X"   # absent from the GBCMS table
            assert r["Feature"] == f"TX_{v[0]}"
            assert r["Variant_Type"] == v[5]


def test_counts_copied_per_sample(tmp_path):
    per, _ = run_split(tmp_path)
    for si, s in enumerate(SAMPLES):
        for vi, r in enumerate(per[s]):
            ref, alt, tot = counts(vi, si)
            assert (r["t_ref_count"], r["t_alt_count"], r["t_depth"]) == (str(ref), str(alt), str(tot))
            assert r["FILTER"] == ""


def test_called_column_matches_union_membership(tmp_path):
    per, m = run_split(tmp_path)
    for s in SAMPLES:
        assert [r["called"] for r in per[s]] == [
            "TRUE" if i in CALLED[s] else "FALSE" for i in range(len(VARIANTS))]
    assert m["n_called"] == [2, 3, 1]
    assert m["n_called_cells"] == 6
    assert m["n_genotyped_only_cells"] == 3 * len(VARIANTS) - 6


def test_missing_cell_raises_with_counts(tmp_path):
    g = genotyped_rows()
    g = [r for r in g if not (r["Tumor_Sample_Barcode"] == "tB" and r["Start_Position"] == "600")]
    with pytest.raises(ValueError, match=r"1 of 5 variant\(s\).*2 row\(s\).*expected 3"):
        run_split(tmp_path, g_rows=g)


def test_extra_sample_raises(tmp_path):
    g = genotyped_rows() + [grow(VARIANTS[0], "tZ", 0, 3)]
    with pytest.raises(ValueError, match=r"unexpected sample.*tZ"):
        run_split(tmp_path, g_rows=g)


def test_missing_sample_raises(tmp_path):
    g = [r for r in genotyped_rows() if r["Tumor_Sample_Barcode"] != "tC"]
    with pytest.raises(ValueError,
                       match=r"5 of 5 variant\(s\).*missing cells per sample: \{'tC': 5\}"):
        run_split(tmp_path, g_rows=g)


def test_variant_only_in_genotyped_raises(tmp_path):
    extra = ("GENEF", "2", "1500", "C", "A", "SNP")
    g = genotyped_rows(variants=VARIANTS + [extra])
    with pytest.raises(ValueError, match=r"1 variant\(s\) in the genotyped table are not in the union"):
        run_split(tmp_path, g_rows=g)


def test_variant_only_in_union_raises(tmp_path):
    g = genotyped_rows(variants=VARIANTS[:-1])
    with pytest.raises(ValueError, match=r"1 union variant\(s\) are not in the genotyped table"):
        run_split(tmp_path, g_rows=g)


def test_fractional_count_raises(tmp_path):
    with pytest.raises(ValueError, match=r"1 count cell\(s\).*0\.5"):
        run_split(tmp_path, cells={(1, "tB"): ("0.5", 3, 4)})


def test_negative_or_blank_count_raises(tmp_path):
    with pytest.raises(ValueError, match=r"count cell"):
        run_split(tmp_path, cells={(1, "tB"): ("-1", 3, 4)})
    with pytest.raises(ValueError, match=r"count cell"):
        run_split(tmp_path, cells={(1, "tB"): (5, "", 4)})


def test_missing_count_column_raises(tmp_path):
    cols = [c for c in GT_COLS if c != "t_total_count"]
    g = write(tmp_path / "g.maf", genotyped_rows(), cols)
    with pytest.raises(ValueError, match=r"t_total_count"):
        sg.read_genotyped(g)


def test_hugo_symbol_disagreement_raises(tmp_path):
    g = genotyped_rows()
    g[0] = dict(g[0], Hugo_Symbol="OTHER")
    with pytest.raises(ValueError, match=r"1 genotyped row\(s\).*Hugo_Symbol"):
        run_split(tmp_path, g_rows=g)


def test_variant_classification_disagreement_raises(tmp_path):
    g = genotyped_rows()
    g[2] = dict(g[2], Variant_Classification="Silent")
    with pytest.raises(ValueError, match=r"Variant_Classification"):
        run_split(tmp_path, g_rows=g)


def test_empty_genotyped_raises(tmp_path):
    with pytest.raises(ValueError, match=r"no data rows"):
        run_split(tmp_path, g_rows=[])


def test_called_variant_absent_from_union_raises(tmp_path):
    g, u, _ = fixture(tmp_path)
    _, _, urs = sg.read_union(u)
    called = called_by_sample()
    called["tA"] = called["tA"] | {("1", "999", "G", "T")}
    with pytest.raises(ValueError, match=r"tA.*1 called variant\(s\) not in the union"):
        sg.split(urs, sg.read_genotyped(g), SAMPLES, called)


def test_called_map_must_cover_samples(tmp_path):
    g, u, _ = fixture(tmp_path)
    _, _, urs = sg.read_union(u)
    called = called_by_sample()
    del called["tB"]
    with pytest.raises(ValueError, match=r"tB"):
        sg.split(urs, sg.read_genotyped(g), SAMPLES, called)


def test_zero_depth_cell_floored_to_one_ref_read(tmp_path):
    # Ruling 15: create_phylowgs_inputs.py exits on any d == 0 cell, so a zero-depth cell is
    # written as a=1, d=1 (t_ref 1, t_alt 0); t_depth keeps GBCMS's DP (here 2: other alleles).
    per, m = run_split(tmp_path, cells={(1, "tB"): (0, 0, 2)})
    r = per["tB"][1]
    assert (r["t_ref_count"], r["t_alt_count"], r["t_depth"]) == ("1", "0", "2")
    assert r["called"] == "TRUE"            # still marks whether tB called it
    # no other cell is touched
    for s in SAMPLES:
        for vi, row in enumerate(per[s]):
            if (s, vi) != ("tB", 1):
                ref, alt, _ = counts(vi, SAMPLES.index(s))
                assert (row["t_ref_count"], row["t_alt_count"]) == (str(ref), str(alt))
    # metrics are PRE-floor: the cell counts as zero-depth, and is counted as floored per sample
    assert m["n_zero_depth_cells"] == 1
    assert m["frac_zero_depth_cells"] == pytest.approx(1 / 15)
    assert m["n_zero_depth_floored"] == [0, 1, 0]
    assert m["n_alt_support_ge1"][1] == sum(counts(vi, 1)[1] >= 1 for vi in range(len(VARIANTS))
                                            if vi != 1)


def test_no_zero_depth_cell_reaches_output(tmp_path):
    # every PhyloWGS-bound cell has d = t_ref + t_alt >= 1, whatever GBCMS wrote
    cells = {(0, "tA"): (0, 0, 0), (2, "tC"): (0, 0, 0), (4, "tA"): (0, 0, 0)}
    res, out = run_cli(tmp_path, extra=["--max-zero-depth-frac", "1"], cells=cells)
    assert res.returncode == 0, res.stderr
    for s in SAMPLES:
        _, rows = read_tsv(out / f"{s}.genotyped.maf")
        assert all(int(r["t_ref_count"]) + int(r["t_alt_count"]) >= 1 for r in rows)
    m = metrics(out / "pat.genotype_metrics.tsv")
    assert m["n_zero_depth_floored"] == "2,0,1"
    assert m["n_zero_depth_cells"] == "3"


def test_zero_depth_gate_uses_pre_floor_fraction(tmp_path):
    # 2 zero-depth cells of 15 (0.133): the floor must not hide them from the gate
    res, _ = run_cli(tmp_path, extra=["--max-zero-depth-frac", "0.1"],
                     cells={(1, "tB"): (0, 0, 0), (3, "tC"): (0, 0, 0)})
    assert res.returncode != 0
    assert "2 of 15 cells" in res.stderr


def test_zero_depth_over_threshold_fails(tmp_path):
    res, out = run_cli(tmp_path, extra=["--max-zero-depth-frac", "0.05"],
                       cells={(1, "tB"): (0, 0, 0)})
    assert res.returncode != 0
    assert "frac_zero_depth_cells" in res.stderr and "0.05" in res.stderr
    # the metrics file is not published on failure: the message carries every number
    n = len(VARIANTS)
    assert "zero-depth gate:" in res.stderr
    assert f"(1 of {3 * n} cells) > --max-zero-depth-frac 0.05" in res.stderr
    assert f"tA: 0 of {n} zero-depth, median depth" in res.stderr
    assert f"tB: 1 of {n} zero-depth, median depth" in res.stderr
    assert f"tC: 0 of {n} zero-depth, median depth" in res.stderr
    assert not list(out.glob("*.genotyped.maf"))
    assert metrics(out / "pat.genotype_metrics.tsv")["n_zero_depth_cells"] == "1"
    # the same cell under a looser threshold passes
    loose = tmp_path / "loose"
    loose.mkdir()
    res2, _ = run_cli(loose, extra=["--max-zero-depth-frac", "0.1"], cells={(1, "tB"): (0, 0, 0)})
    assert res2.returncode == 0, res2.stderr


def test_contigs_written_bare(tmp_path):
    res, out = run_cli(tmp_path, chrom_style="chr")
    assert res.returncode == 0, res.stderr
    for s in SAMPLES:
        _, rows = read_tsv(out / f"{s}.genotyped.maf")
        assert [r["Chromosome"] for r in rows] == [v[1] for v in VARIANTS]
        assert len(rows) == len(VARIANTS)
    assert (out / "tA.genotyped.maf").read_text().startswith("#version 2.4\n")


def test_noncanonical_union_rows_skipped_and_counted(tmp_path):
    u = union_rows() + [urow("GENEM", "MT", "100", "A", "G", "SNP")]
    per, m = run_split(tmp_path, u_rows=u)
    assert all(len(rows) == len(VARIANTS) for rows in per.values())
    assert m["n_variants_noncanonical"] == 1


def test_metrics_has_every_documented_column(tmp_path):
    res, out = run_cli(tmp_path)
    assert res.returncode == 0, res.stderr
    h, rows = read_tsv(out / "pat.genotype_metrics.tsv")
    assert h == ["metric", "value"]
    names = [r["metric"] for r in rows]
    assert names == sg.METRIC_NAMES
    for doc in ["n_variants", "n_samples", "n_cells", "n_zero_depth_cells",
                "frac_zero_depth_cells", "n_called_cells", "n_genotyped_only_cells",
                "n_multiallelic_positions", "n_called", "median_depth", "n_alt_support_ge1",
                "n_zero_depth_floored"]:
        assert doc in names
    m = metrics(out / "pat.genotype_metrics.tsv")
    assert m["sample_ids"] == "tA,tB,tC"
    assert m["n_multiallelic_positions"] == "1"
    assert len(m["median_depth"].split(",")) == 3
    # median_depth is t_ref + t_alt (PhyloWGS's d), per sample in --samples order
    exp = []
    for si in range(3):
        ds = sorted(sum(counts(vi, si)[:2]) for vi in range(len(VARIANTS)))
        exp.append(ds[len(ds) // 2])
    assert m["median_depth"] == ",".join(str(x) for x in exp)
    exp_alt = [sum(counts(vi, si)[1] >= 1 for vi in range(len(VARIANTS))) for si in range(3)]
    assert m["n_alt_support_ge1"] == ",".join(map(str, exp_alt))


def test_outputs_written_in_sample_order(tmp_path):
    res, out = run_cli(tmp_path)
    assert res.returncode == 0, res.stderr
    assert sorted(p.name for p in out.glob("*.genotyped.maf")) == sorted(
        f"{s}.genotyped.maf" for s in SAMPLES)
    h, _ = read_tsv(out / "tA.genotyped.maf")
    assert h[: len(UNION_COLS)] == UNION_COLS and h[-1] == "called"


def test_duplicate_cell_raises(tmp_path):
    g = genotyped_rows()
    with pytest.raises(ValueError, match=r"1 repeated \(variant, sample\) row"):
        run_split(tmp_path, g_rows=g + [g[0]])


@pytest.mark.parametrize("bad", ["nan", "-0.01", "1.5", "inf", "x"])
def test_max_zero_depth_frac_must_be_finite_fraction(tmp_path, bad):
    res, out = run_cli(tmp_path, extra=["--max-zero-depth-frac", bad])
    assert res.returncode != 0
    assert "--max-zero-depth-frac" in res.stderr
    assert not list(out.glob("*.genotyped.maf"))


def test_zero_depth_exactly_at_threshold_passes(tmp_path):
    # 1 zero-depth cell of 15: frac == 1/15 exactly; the gate is strictly greater-than
    res, out = run_cli(tmp_path, extra=["--max-zero-depth-frac", repr(1 / 15)],
                       cells={(1, "tB"): (0, 0, 0)})
    assert res.returncode == 0, res.stderr
    assert (out / "tB.genotyped.maf").exists()


def test_union_with_called_column_fails_before_work(tmp_path):
    g, u, called = fixture(tmp_path)
    write(tmp_path / "u.maf", [dict(r, called="TRUE") for r in union_rows()], UNION_COLS + ["called"])
    out = tmp_path / "out"
    out.mkdir()
    res = subprocess.run(
        [sys.executable, str(BIN / "split_genotyped_maf.py"), "--genotyped", g, "--union", u,
         "--samples", *SAMPLES, "--called", *called, "--out-dir", str(out),
         "--metrics", str(out / "m.tsv")], capture_output=True, text=True)
    assert res.returncode != 0
    assert "already has a 'called' column" in res.stderr
    assert not (out / "m.tsv").exists()   # failed before the split and the metrics
