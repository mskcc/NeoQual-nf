#!/usr/bin/env python3
"""Deterministic stand-in for GetBaseCountsMultiSample 1.2.5 in `--maf ... --omaf` mode (test-only).

Put on PATH as `GetBaseCountsMultiSample` (the GBCMS_MULTI nf-test symlinks it). It mirrors the
real binary's CLI and `printCountsMaf` output as read from GetBaseCountsMultiSample.cpp v1.2.5;
the real container run (plan G7, Iris) is what verifies that layout, not this file.

Mirrored from the source:
* A site-list row whose LAST field is empty: real GBCMS 1.2.x drops it when splitting the row and
  reads past the row (segfault, rc 139, observed in the G7 container run); the fake exits 139.
* `--bam NAME:PATH` (repeatable) is split on `:` and must give exactly two pieces; a repeated NAME
  and an unreadable PATH are errors (exit 1), as is a BAM with neither `X.bai` nor `X.bam.bai`
  next to it. Output sample order = `--bam` order.
* `--help` prints `GetBaseCountsMultiSample 1.2.5` (here with a `(fake)` suffix) and exits 1.
* The MAF header must hold the 14 columns GBCMS requires; ALT = Tumor_Seq_Allele1 unless it is
  empty or equals Reference_Allele, then Tumor_Seq_Allele2. Exact duplicate variants are written
  once. Empty Variant_Classification is an error.
* Output: the 39 fixed `--omaf` columns, then the three `_forward` columns (`--positive_count`
  defaults to 1), one row per (variant, sample), variants in input order (the real binary sorts
  by position; consumers must not rely on order). Center/NCBI_Build come from the first row when
  those columns exist, else `msk`/`hg19`; Caller from a `Caller` column, else empty. Counts are
  printed the way C++ prints a float with setprecision(10) (`12`, `0.3333333433`).
* Options are checked against the v1.2.5 `long_options` table (exact names, no abbreviations):
  an unknown option or a missing value exits 1, as getopt_long makes the real binary do. Quality
  and filter options are accepted and ignored; `--bam_fof`, `--vcf`, `--negative_count 1`,
  `--fragment_count 1`, `--positive_count 0` change the output shape and exit 2 (not
  implemented). `--fasta` must exist.

Fake-only checks and options (NOT real GBCMS behaviour):
* Pairing: each `--bam NAME` must equal the `SM` of the BAM's `@RG` header line (exit 1
  otherwise). Real GBCMS never reads SM; this is how the fixture tests catch a sample id paired
  with the wrong BAM. Pairing on real data is only checked on the real binary (G7).
* `--counts TSV` (columns sample, Chromosome, Start_Position, Reference_Allele,
  Tumor_Seq_Allele2, t_ref_count, t_alt_count, t_total_count and optionally the three `_forward`
  columns; tests/fixtures/multisample/gbcms_expected_counts.tsv is one). With `--counts`, every
  (sample, variant) cell must be in the table (exit 1 with the count otherwise, never a silent
  zero). Without it, counts are a deterministic function of the (variant, sample) indices.
* `--fake_header_only` writes the header and no rows; `--fake_drop_sample NAME` omits that
  sample's rows. Both exit 0, to imitate a GBCMS that "succeeds" with a bad table (used to kill
  GBCMS_MULTI's post-run output gate).
Only `--omaf` output is implemented; without `--omaf` the fake exits 2.
"""
import argparse
import csv
import gzip
import os
import re
import struct
import sys

VERSION = "GetBaseCountsMultiSample 1.2.5 (fake)"
REQUIRED = ["Hugo_Symbol", "Chromosome", "Start_Position", "End_Position", "Reference_Allele",
            "Tumor_Seq_Allele1", "Tumor_Seq_Allele2", "Tumor_Sample_Barcode",
            "Matched_Norm_Sample_Barcode", "t_ref_count", "t_alt_count", "n_ref_count",
            "n_alt_count", "Variant_Classification"]
OMAF = ("Hugo_Symbol Entrez_Gene_Id Center NCBI_Build Chromosome Start_Position End_Position Strand "
        "Variant_Classification Variant_Type Reference_Allele Tumor_Seq_Allele1 Tumor_Seq_Allele2 "
        "dbSNP_RS dbSNP_Val_Status Tumor_Sample_Barcode Matched_Norm_Sample_Barcode "
        "Match_Norm_Seq_Allele1 Match_Norm_Seq_Allele2 Tumor_Validation_Allele1 "
        "Tumor_Validation_Allele2 Match_Norm_Validation_Allele1 Match_Norm_Validation_Allele2 "
        "Verification_Status Validation_Status Mutation_Status Sequencing_Phase Sequence_Source "
        "Validation_Method Score BAM_File Sequencer t_ref_count t_alt_count n_ref_count n_alt_count "
        "Caller t_total_count t_variant_frequency").split()
FORWARD = ["t_total_count_forward", "t_ref_count_forward", "t_alt_count_forward"]
assert len(OMAF) == 39


def die(msg, code=1):
    sys.stderr.write(f"[ERROR] {msg}\n")
    sys.exit(code)


def f32(x):
    return struct.unpack("f", struct.pack("f", x))[0]


def cfmt(x):
    """C++ `ostream << float` with setprecision(10)."""
    return "%.10g" % f32(x)


# v1.2.5 long_options (GetBaseCountsMultiSample.cpp): name -> takes a value
REAL_OPTIONS = {
    "fasta": True, "bam": True, "bam_fof": True, "maf": True, "vcf": True, "output": True,
    "thread": True, "omaf": False, "maq": True, "baq": True, "filter_duplicate": True,
    "filter_improper_pair": True, "filter_qc_failed": True, "filter_indel": True,
    "filter_non_primary": True, "positive_count": True, "negative_count": True,
    "fragment_count": True, "fragment_fractional_weight": False, "suppress_warning": True,
    "max_block_size": True, "max_block_dist": True, "generic_counting": False, "help": False,
}
FAKE_OPTIONS = {"counts": True, "fake_header_only": False, "fake_drop_sample": True}


class ArgError(Exception):
    pass


class StrictParser(argparse.ArgumentParser):
    def error(self, message):
        raise ArgError(message)


def parse_args(argv):
    if "--help" in argv or "-h" in argv:
        if os.environ.get("FAKE_GBCMS_HELP_EMPTY") != "1":   # fake-only: a binary whose --help is unreadable
            print(f"\n{VERSION}\nUsage: (fake)")
        sys.exit(1)
    ap = StrictParser(add_help=False, allow_abbrev=False)
    for name, takes_value in {**REAL_OPTIONS, **FAKE_OPTIONS}.items():
        if name == "help":
            continue
        if name == "bam":
            ap.add_argument("--bam", action="append", default=[])
        elif takes_value:
            ap.add_argument(f"--{name}")
        else:
            ap.add_argument(f"--{name}", action="store_true")
    try:
        a = ap.parse_args(argv)
    except ArgError as e:
        die(f"invalid command line: {e}")
    for req in ("fasta", "maf", "output"):
        if getattr(a, req) is None:
            die(f"--{req} is required")
    if a.bam_fof or a.vcf or a.negative_count == "1" or a.fragment_count == "1" or a.positive_count == "0":
        die("fake_gbcms does not implement --bam_fof/--vcf/--negative_count 1/--fragment_count 1/"
            "--positive_count 0", 2)
    return a


def bam_sample_names(path):
    """SM values of the @RG lines in a BAM header (stdlib only: BGZF is multi-member gzip)."""
    with gzip.open(path, "rb") as fh:
        if fh.read(4) != b"BAM\1":
            die(f"not a BAM file: {path}")
        l_text = struct.unpack("<i", fh.read(4))[0]
        text = fh.read(l_text).decode("ascii", "replace")
    return [m.group(1) for line in text.splitlines() if line.startswith("@RG")
            for m in [re.search(r"\tSM:([^\t]+)", line)] if m]


def parse_bams(bam_args):
    samples = []
    for b in bam_args:
        items = b.split(":")
        if len(items) != 2:
            die(f"Incorrect format of -bam parameter: {b}")
        name, path = items
        if name in samples:
            die(f"Multiple bam files specified for sample: {name}")
        if not os.path.exists(path):
            die(f"Unable to access bam file:{path}")
        idx1, idx2 = path[:-3] + "bai", path + ".bai"   # GBCMS tries X.bai, then X.bam.bai
        if not (os.path.exists(idx1) or os.path.exists(idx2)):
            die(f"fail to open input bam index file: {idx1}, or {idx2}")
        sms = bam_sample_names(path)
        if sms != [name]:
            die(f"fake pairing check: --bam name {name!r} but {path} has @RG SM {sms}")
        samples.append(name)
    if not samples:
        die("Please specify at least one bam file")
    return samples


def read_variants(path):
    with open(path, newline="") as fh:
        lines = [ln for ln in fh.read().split("\n")]
    i = 0
    while i < len(lines) and lines[i].startswith("#"):
        i += 1
    header = lines[i].split("\t")
    missing = [c for c in REQUIRED if c not in header]
    if missing:
        die(f"Incorrect input MAF file header; missing {missing}")
    idx = {c: header.index(c) for c in header}
    variants, seen, meta = [], set(), {}
    for n, ln in enumerate(r for r in lines[i + 1:] if r):
        f = ln.split("\t")
        if f[-1] == "":
            # real GBCMS 1.2.x drops an empty last field and reads past the row (segfault)
            die(f"site row {n + 1} ends in an empty field (real GBCMS segfaults here)", 139)
        if n == 0:
            meta = {k: f[idx[k]] for k in ("Center", "NCBI_Build") if k in idx}
        ref = f[idx["Reference_Allele"]]
        alt = f[idx["Tumor_Seq_Allele1"]]
        if alt == "" or alt == ref:
            alt = f[idx["Tumor_Seq_Allele2"]]
        if alt == "":
            die(f"Could not find alt allele for variant: {f[idx['Chromosome']]}")
        if not f[idx["Variant_Classification"]]:
            die("Could not find annotation information for variant")
        key = (f[idx["Chromosome"]], f[idx["Start_Position"]], ref, alt)
        if key in seen:
            continue
        seen.add(key)
        vtype = "SNP" if len(ref) == len(alt) and "-" not in (ref, alt) else (
            "INS" if ref == "-" or len(alt) > len(ref) else "DEL")
        variants.append(dict(key=key, gene=f[idx["Hugo_Symbol"]], end=f[idx["End_Position"]],
                             effect=f[idx["Variant_Classification"]], vtype=vtype,
                             caller=f[idx["Caller"]] if "Caller" in idx else ""))
    return variants, meta


def read_counts(path):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    table = {}
    for r in rows:
        key = (r["sample"], r["Chromosome"], r["Start_Position"], r["Reference_Allele"],
               r["Tumor_Seq_Allele2"])
        table[key] = r
    return table


def cell_counts(v, sample, vi, si, table):
    if table is None:
        rd, ad = 10 + vi + si, (vi + 2 * si) % 4
        dp = rd + ad
        return dp, rd, ad, dp // 2, rd // 2, ad // 2
    r = table.get((sample,) + v["key"])
    if r is None:
        return None
    dp, rd, ad = int(r["t_total_count"]), int(r["t_ref_count"]), int(r["t_alt_count"])
    fwd = [int(r[c]) if r.get(c, "") != "" else 0 for c in FORWARD]
    return (dp, rd, ad, *fwd)


def main(argv):
    a = parse_args(argv)
    if not a.omaf:
        die("fake_gbcms implements --omaf output only", 2)
    if not os.path.exists(a.fasta):
        die(f"fail to open reference sequence file: {a.fasta}")
    samples = parse_bams(a.bam)
    variants, meta = read_variants(a.maf)
    table = read_counts(a.counts) if a.counts else None
    out_rows, n_missing = [], 0
    for vi, v in enumerate(variants):
        chrom, pos, ref, alt = v["key"]
        for si, s in enumerate(samples):
            c = cell_counts(v, s, vi, si, table)
            if c is None:
                n_missing += 1
                continue
            dp, rd, ad, dpp, rdp, adp = c
            vf = f32(f32(ad) / f32(dp)) if dp > 0 else 0.0
            row = [""] * 39
            row[0], row[2], row[3] = v["gene"], meta.get("Center", "msk"), meta.get("NCBI_Build", "hg19")
            row[4], row[5], row[6], row[7] = chrom, pos, v["end"], "+"
            row[8], row[9], row[10], row[11], row[12] = v["effect"], v["vtype"], ref, ref, alt
            row[15], row[16], row[25] = s, "Normal", "UNPAIRED"
            row[32], row[33], row[36], row[37], row[38] = cfmt(rd), cfmt(ad), v["caller"], cfmt(dp), cfmt(vf)
            out_rows.append(row + [cfmt(dpp), cfmt(rdp), cfmt(adp)])
    if n_missing:
        die(f"--counts table lacks {n_missing} of {len(variants) * len(samples)} (variant, sample) cells")
    if a.fake_header_only:
        out_rows = []
    if a.fake_drop_sample:
        out_rows = [r for r in out_rows if r[15] != a.fake_drop_sample]
    with open(a.output, "w", newline="\n") as fh:
        fh.write("\t".join(OMAF + FORWARD) + "\n")
        for row in out_rows:
            fh.write("\t".join(row) + "\n")
    print(f"[INFO] Writing results to {a.output}")


if __name__ == "__main__":
    main(sys.argv[1:])
