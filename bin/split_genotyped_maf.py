#!/usr/bin/env python3
"""Split GetBaseCountsMultiSample's genotyped multi-sample MAF into per-sample MAFs.

Amendment 2026-12-17, Ruling 6. GBCMS (`--omaf`) writes one row per (variant, sample) and keeps
only Hugo_Symbol / Variant_Classification / Caller of the annotation, so each output row is the
patient UNION MAF's full row for that variant with:
  t_ref_count, t_alt_count  <- GBCMS t_ref_count, t_alt_count of that sample
  t_depth                   <- GBCMS t_total_count
  Tumor_Sample_Barcode      <- the sample id
  FILTER                    <- empty (create_phylowgs_inputs.py drops FILTER == "TRUE")
  called                    <- TRUE/FALSE: the variant is a row of that tumor's own (pre-genotyping)
                               MAF (Ruling 5)
  Chromosome                <- bare (Ruling 4; GBCMS writes the FASTA's style, maybe "chr1")
t_depth, FILTER and called are appended to the header when the union lacks them.

Rows are matched by key (Chromosome without "chr", Start_Position, Reference_Allele,
Tumor_Seq_Allele2) and sample, never by row order (real GBCMS sorts by position). Union rows on
non-canonical contigs (the GBCMS site list omits them; PhyloWGS drops them) are skipped and
counted. Hard errors, each naming counts: a variant without exactly one row per sample, an
unexpected sample id, a variant in only one of the union / genotyped tables, a count that is not
a non-negative integer, a Hugo_Symbol / Variant_Classification disagreement with the union row
(an empty union Hugo_Symbol is compared as the site list's `Unknown`, Ruling 20),
a called variant absent from the union, and frac_zero_depth_cells > --max-zero-depth-frac.

Zero-depth cells (t_ref + t_alt == 0) are FLOORED to t_ref_count=1, t_alt_count=0 (a=1, d=1) in
the per-sample MAFs (Ruling 15, superseding the zero-cell clause of Ruling 8): the vendored
create_phylowgs_inputs.py asserts every total read count is > 0 (impute_missing_total_reads) and
exits on a single d=0 cell. t_depth keeps GBCMS's t_total_count. Every metric, including the
--max-zero-depth-frac gate and median_depth, is computed on the PRE-floor counts; the floored
cells are counted per sample as n_zero_depth_floored. Only these PhyloWGS-bound MAFs are floored;
the union annotation MAF is not touched.
"""
import argparse
import csv
import os
import re
import statistics
import sys

from union_maf import CANONICAL, GBCMS_PLACEHOLDER, _clean, norm_chrom, read_maf

KEY = ["Chromosome", "Start_Position", "Reference_Allele", "Tumor_Seq_Allele2"]
BARCODE = "Tumor_Sample_Barcode"
COUNTS = ["t_ref_count", "t_alt_count", "t_total_count"]
AGREE = ["Hugo_Symbol", "Variant_Classification"]
GENOTYPED_REQUIRED = KEY + [BARCODE] + COUNTS + AGREE
ADDED = ["t_depth", "FILTER", "called"]
METRIC_NAMES = ["sample_ids", "n_variants", "n_variants_noncanonical", "n_samples", "n_cells",
                "n_zero_depth_cells", "frac_zero_depth_cells", "n_called_cells",
                "n_genotyped_only_cells", "n_multiallelic_positions", "n_called", "median_depth",
                "n_alt_support_ge1", "n_zero_depth_floored"]
# Ruling 15: the (t_ref_count, t_alt_count) written for a cell with t_ref + t_alt == 0
ZERO_DEPTH_FLOOR = (1, 0)
_UINT = re.compile(r"^[0-9]+$")


def variant_key(r):
    return (norm_chrom(r["Chromosome"]), r["Start_Position"], r["Reference_Allele"],
            r["Tumor_Seq_Allele2"])


def read_genotyped(path):
    """dict[(chrom, pos, ref, alt)][sample] = {t_ref_count, t_alt_count, t_total_count (ints),
    Hugo_Symbol, Variant_Classification}. Chromosome is compared bare."""
    _, header, rows = read_maf(path)
    missing = [c for c in GENOTYPED_REQUIRED if c not in header]
    if missing:
        raise ValueError(f"{path}: genotyped MAF lacks column(s) {missing}")
    out, n_dup, bad = {}, 0, []
    for r in rows:
        cells = out.setdefault(variant_key(r), {})
        s = r[BARCODE]
        n_dup += s in cells
        vals = {c: r[c] for c in COUNTS}
        bad += [v for v in vals.values() if not _UINT.match(v)]
        cells[s] = dict({c: int(v) if _UINT.match(v) else None for c, v in vals.items()},
                        **{c: r[c] for c in AGREE})
    if bad:
        raise ValueError(f"{path}: {len(bad)} count cell(s) are not non-negative integers, "
                         f"e.g. {bad[:3]}")
    if n_dup:
        raise ValueError(f"{path}: {n_dup} repeated (variant, sample) row(s)")
    return out


def read_union(path):
    """(comments, header, rows) of the union MAF."""
    return read_maf(path)


def _canonical_union(union_rows):
    index, n_noncanon = {}, 0
    for r in union_rows:
        if norm_chrom(r["Chromosome"]) not in CANONICAL:
            n_noncanon += 1
            continue
        k = variant_key(r)
        if k in index:
            raise ValueError(f"union MAF: variant {k} appears twice (key Chromosome, "
                             f"Start_Position, Reference_Allele, Tumor_Seq_Allele2)")
        index[k] = r
    if not index:
        raise ValueError(f"union MAF: no rows on canonical contigs ({n_noncanon} non-canonical)")
    return index, n_noncanon


def _check_tables(index, genotyped, samples):
    only_u = [k for k in index if k not in genotyped]
    only_g = [k for k in genotyped if k not in index]
    msgs = []
    if only_u:
        msgs.append(f"{len(only_u)} union variant(s) are not in the genotyped table, e.g. {only_u[0]}")
    if only_g:
        msgs.append(f"{len(only_g)} variant(s) in the genotyped table are not in the union, "
                    f"e.g. {only_g[0]}")
    if msgs:
        raise ValueError("; ".join(msgs))
    expected = set(samples)
    unexpected = {}
    for cells in genotyped.values():
        for s in cells:
            if s not in expected:
                unexpected[s] = unexpected.get(s, 0) + 1
    if unexpected:
        raise ValueError(f"unexpected sample id(s) in the genotyped table: {unexpected} "
                         f"(rows per id); expected {samples}")
    bad = {k: cells for k, cells in genotyped.items() if len(cells) != len(samples)}
    if bad:
        k, cells = next(iter(bad.items()))
        absent = {s: sum(s not in c for c in bad.values()) for s in samples}
        raise ValueError(
            f"{len(bad)} of {len(genotyped)} variant(s) do not have one row per sample: e.g. {k} "
            f"has {len(cells)} row(s), expected {len(samples)}; missing cells per sample: "
            f"{ {s: n for s, n in absent.items() if n} }")


def _check_agree(index, genotyped):
    """GBCMS echoes the SITE LIST's Hugo_Symbol / Variant_Classification, where an empty union
    value was written as its placeholder (union_maf.GBCMS_PLACEHOLDER, Ruling 20): compare the
    union side through the same mapping."""
    bad = {c: 0 for c in AGREE}
    for k, cells in genotyped.items():
        for cell in cells.values():
            for c in AGREE:
                expected = _clean(index[k][c]) or GBCMS_PLACEHOLDER.get(c, "")
                bad[c] += _clean(cell[c]) != expected
    n = sum(bad.values())
    if n:
        raise ValueError(f"{n} genotyped row(s) disagree with the union row: "
                         f"{ {c: v for c, v in bad.items() if v} }")


def _check_called(index, samples, called_by_sample):
    if len(set(samples)) != len(samples) or not samples:
        raise ValueError(f"--samples must be non-empty and unique; got {samples}")
    if set(called_by_sample) != set(samples):
        raise ValueError(f"called MAFs given for {sorted(called_by_sample)}, samples are {samples}")
    for s in samples:
        keys = {k for k in called_by_sample[s] if k[0] in CANONICAL}
        absent = keys - index.keys()
        if absent:
            raise ValueError(f"{s}: {len(absent)} called variant(s) not in the union, "
                             f"e.g. {sorted(absent)[0]}")


def split(union_rows, genotyped, samples, called_by_sample):
    """(dict[sample] -> output rows in union order, metrics). Raises ValueError."""
    index, n_noncanon = _canonical_union(union_rows)
    _check_called(index, samples, called_by_sample)
    _check_tables(index, genotyped, samples)
    _check_agree(index, genotyped)
    per = {s: [] for s in samples}
    for k, u in index.items():
        for s in samples:
            c = genotyped[k][s]
            ref, alt = c["t_ref_count"], c["t_alt_count"]
            if ref + alt == 0:
                ref, alt = ZERO_DEPTH_FLOOR
            per[s].append(dict(u, **{
                "Chromosome": k[0], BARCODE: s, "t_ref_count": str(ref),
                "t_alt_count": str(alt), "t_depth": str(c["t_total_count"]),
                "FILTER": "", "called": "TRUE" if k in called_by_sample[s] else "FALSE"}))
    return per, _metrics(index, genotyped, per, samples, n_noncanon)


def _metrics(index, genotyped, per, samples, n_noncanon):
    # pre-floor depth (t_ref + t_alt, PhyloWGS's d) straight from the GBCMS cells, in union order
    depth = {s: [genotyped[k][s]["t_ref_count"] + genotyped[k][s]["t_alt_count"] for k in index]
             for s in samples}
    n_cells = len(index) * len(samples)
    n_zero = sum(d == 0 for s in samples for d in depth[s])
    n_called = [sum(r["called"] == "TRUE" for r in per[s]) for s in samples]
    positions = {}
    for k in index:
        positions[k[:2]] = positions.get(k[:2], 0) + 1
    med = [statistics.median(depth[s]) for s in samples]
    return {
        "sample_ids": list(samples),
        "n_variants": len(index),
        "n_variants_noncanonical": n_noncanon,
        "n_samples": len(samples),
        "n_cells": n_cells,
        "n_zero_depth_cells": n_zero,
        "frac_zero_depth_cells": n_zero / n_cells,
        "n_called_cells": sum(n_called),
        "n_genotyped_only_cells": n_cells - sum(n_called),
        "n_multiallelic_positions": sum(n > 1 for n in positions.values()),
        "n_called": n_called,
        "median_depth": [int(m) if m == int(m) else m for m in med],
        "n_alt_support_ge1": [sum(int(r["t_alt_count"]) >= 1 for r in per[s]) for s in samples],
        "n_zero_depth_floored": [sum(d == 0 for d in depth[s]) for s in samples],
    }


def zero_depth_gate_message(m, threshold):
    """The zero-depth gate's error, with every number needed to judge it: the metrics file is not
    published when the task fails, so this message (the task's .command.err) is the evidence."""
    per = "; ".join(
        f"{s}: {z} of {m['n_variants']} zero-depth, median depth {d}"
        for s, z, d in zip(m["sample_ids"], m["n_zero_depth_floored"], m["median_depth"]))
    return (f"zero-depth gate: frac_zero_depth_cells {m['frac_zero_depth_cells']:.6g} "
            f"({m['n_zero_depth_cells']} of {m['n_cells']} cells) > --max-zero-depth-frac "
            f"{threshold}; per sample (pre-floor) [{per}]: wrong BAM, capture kit or contig set, "
            f"or one shallow sample?")


def write_metrics(path, m):
    with open(path, "w") as fh:
        fh.write("metric\tvalue\n")
        for k in METRIC_NAMES:
            v = m[k]
            v = ",".join(map(str, v)) if isinstance(v, list) else (
                f"{v:.6g}" if isinstance(v, float) else v)
            fh.write(f"{k}\t{v}\n")


def write_maf(path, comments, header, rows):
    fields = header + [c for c in ADDED if c not in header]
    with open(path, "w", newline="") as fh:
        for c in comments:
            fh.write(c + "\n")
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", quoting=csv.QUOTE_NONE,
                           quotechar=None, extrasaction="raise", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def fraction(v):
    """argparse type: a finite number in [0, 1] (NaN would make the gate never fire)."""
    try:
        x = float(v)
    except ValueError:
        raise argparse.ArgumentTypeError(f"not a number: {v!r}")
    if not 0.0 <= x <= 1.0:   # False for NaN as well
        raise argparse.ArgumentTypeError(f"must be a finite number in [0, 1]; got {v!r}")
    return x


def parse_called(items, ap):
    out = {}
    for it in items:
        sid, sep, path = it.partition("=")
        if not sep or not sid or not path or sid in out:
            ap.error(f"--called: bad or repeated entry {it!r} (want <sample_id>=<maf>)")
        out[sid] = {variant_key(r) for r in read_maf(path)[2]}
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genotyped", required=True, help="GBCMS --omaf output")
    ap.add_argument("--union", required=True, help="the patient's union MAF")
    ap.add_argument("--samples", nargs="+", required=True, help="sample ids in rank order")
    ap.add_argument("--called", nargs="+", required=True, help="<sample_id>=<per-tumor MAF>")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--metrics", required=True)
    ap.add_argument("--max-zero-depth-frac", type=fraction, default=0.05)
    a = ap.parse_args(argv)
    try:
        called = parse_called(a.called, ap)
        comments, header, urows = read_union(a.union)
        if "called" in header:
            raise ValueError(f"{a.union}: union MAF already has a 'called' column")
        per, m = split(urows, read_genotyped(a.genotyped), a.samples, called)
        write_metrics(a.metrics, m)
        if m["frac_zero_depth_cells"] > a.max_zero_depth_frac:
            raise ValueError(zero_depth_gate_message(m, a.max_zero_depth_frac))
        for s in a.samples:
            write_maf(os.path.join(a.out_dir, f"{s}.genotyped.maf"), comments, header, per[s])
    except ValueError as e:
        print(f"split_genotyped_maf: {e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
