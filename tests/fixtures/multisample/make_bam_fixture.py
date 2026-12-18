#!/usr/bin/env python3
"""Generate the synthetic GBCMS fixture: a 2-contig reference, a site MAF and three tiny BAMs.

Writes (all synthetic; no patient data, no ID-shaped names):
  ref.fa, ref.fa.fai          contigs `1` and `2`, 2000 bp each, 60-char lines, random ACGT (seed 0)
  gbcms_sites.maf             GBCMS-shaped site MAF (the 14 columns GBCMS requires + Variant_Type,
                              Tumor_Seq_Allele1 = Reference_Allele, one row per variant), 6 rows;
                              count cells 0 and a last `gbcms_pad` column of `.`, as
                              union_maf.py writes it (real GBCMS segfaults on an empty last field)
  gbcms_expected_counts.tsv   the designed truth per (sample, variant): ref/alt/total reads and
                              their forward-strand counts. It is also the `--counts` table of
                              fake_gbcms.py, so the fake and the BAMs describe the same numbers,
                              and it is what the real-container run (plan G7) is compared against.
  bams/s{1,2,3}.bam(.bai)     coordinate-sorted, indexed, single-end 50 bp reads, MAPQ 60, BQ 30,
                              no duplicate/QC flags; read strands alternate forward/reverse.

Why a separate site MAF: the shared fixture MAFs (s1/s2/s3.maf) sit at real GRCh37 positions
(up to ~234 Mb) that a 2 kb reference cannot hold, and real GBCMS exits on an indel outside the
reference ("Variant position is out of the reference genome range"). These sites lie inside the
2 kb contigs, so the same files serve the fake (G2/G3) and the real container run (G7).

Designed cases (Ruling 13):
  V1 1:200  SNV          called in s1 only: alt reads in s1, ref-only reads in s2 and s3
  V2 1:600  SNV          ZERO reads in s2 (no read overlaps the site in s2)
  V3 1:1000 2 bp DEL     alt (24M2D26M) reads in s1 and s3, ref-only in s2
  V4 2:500  multi-allelic: two rows at one position, alt A1 in s1, alt A2 in s2, ref-only in s3
  V5 2:1500 SNV          alt reads in all three tumors

Positions are 1-based targets; an indel position is moved right until the deletion cannot be
left-shifted (so the CIGAR we write is the canonical, left-aligned one).

Requires pysam. Usage: make_bam_fixture.py [--out-dir DIR]   (default: this file's directory)
"""
import argparse
import random
from pathlib import Path

import pysam

HERE = Path(__file__).resolve().parent
CONTIG_LEN = 2000
LINE = 60
READ_LEN = 50
SAMPLES = ["s1", "s2", "s3"]
BASES = "ACGT"

MAF_COLUMNS = [
    "Hugo_Symbol", "Chromosome", "Start_Position", "End_Position", "Variant_Classification",
    "Variant_Type", "Reference_Allele", "Tumor_Seq_Allele1", "Tumor_Seq_Allele2",
    "Tumor_Sample_Barcode", "Matched_Norm_Sample_Barcode", "t_ref_count", "t_alt_count",
    "n_ref_count", "n_alt_count", "gbcms_pad",
]
COUNT_COLUMNS = [
    "sample", "Chromosome", "Start_Position", "Reference_Allele", "Tumor_Seq_Allele2",
    "t_ref_count", "t_alt_count", "t_total_count",
    "t_total_count_forward", "t_ref_count_forward", "t_alt_count_forward",
]


def make_reference(rng):
    return {c: "".join(rng.choice(BASES) for _ in range(CONTIG_LEN)) for c in ("1", "2")}


def write_fasta(ref, path):
    with open(path, "w", newline="\n") as fh:
        for name, seq in ref.items():
            fh.write(f">{name}\n")
            for i in range(0, len(seq), LINE):
                fh.write(seq[i:i + LINE] + "\n")


def other_base(ref_base, skip=()):
    return next(b for b in BASES if b != ref_base and b not in skip)


def deletion_start(seq, target, length):
    """First 1-based position >= target whose `length`-bp deletion cannot be left-shifted."""
    p = target
    while seq[p - 2] == seq[p - 1 + length - 1]:  # base before == last deleted base -> shiftable
        p += 1
    return p


def design_sites(ref):
    """Return the site rows and, per sample, the read plan {site_key: (n_ref, n_alt_by_allele)}."""
    s1, s2 = ref["1"], ref["2"]
    sites = []

    def snv(chrom, pos, alt, gene):
        r = ref[chrom][pos - 1]
        sites.append(dict(chrom=chrom, start=pos, end=pos, ref=r, alt=alt or other_base(r),
                          gene=gene, vc="Missense_Mutation", vt="SNP"))
        return sites[-1]

    v1 = snv("1", 200, None, "GENEA")
    v2 = snv("1", 600, None, "GENEB")
    dpos = deletion_start(s1, 1000, 2)
    v3 = dict(chrom="1", start=dpos, end=dpos + 1, ref=s1[dpos - 1:dpos + 1], alt="-",
              gene="GENEC", vc="Frame_Shift_Del", vt="DEL")
    sites.append(v3)
    r4 = s2[500 - 1]
    a1 = other_base(r4)
    a2 = other_base(r4, skip=(a1,))
    v4a = snv("2", 500, a1, "GENED")
    snv("2", 500, a2, "GENED")
    v5 = snv("2", 1500, None, "GENEE")

    # Per sample: list of (site, n_ref_reads, {alt_allele: n_reads}); a site absent -> zero reads.
    # V4's two rows share reads: one entry (keyed on v4a) carries both alleles.
    plan = {
        "s1": [(v1, 6, {v1["alt"]: 4}), (v2, 8, {v2["alt"]: 2}), (v3, 5, {"DEL": 5}),
               (v4a, 6, {a1: 4}), (v5, 5, {v5["alt"]: 5})],
        "s2": [(v1, 10, {}), (v3, 9, {}),
               (v4a, 7, {a2: 3}), (v5, 6, {v5["alt"]: 4})],
        "s3": [(v1, 9, {}), (v2, 7, {v2["alt"]: 3}), (v3, 6, {"DEL": 4}),
               (v4a, 10, {}), (v5, 4, {v5["alt"]: 6})],
    }
    return sites, plan


def build_reads(ref, site, n_ref, alts):
    """Yield (start0, cigar_tuples, seq, allele) for every read of one site in one sample."""
    seq = ref[site["chrom"]]
    reads = []
    if site["vt"] == "DEL":
        p0 = site["start"] - 1                    # 0-based first deleted base
        start0 = p0 - 24
        ref_read = seq[start0:start0 + READ_LEN]
        del_read = seq[start0:p0] + seq[p0 + 2:p0 + 2 + 26]
        reads += [(start0, [(0, READ_LEN)], ref_read, "REF")] * n_ref
        reads += [(start0, [(0, 24), (2, 2), (0, 26)], del_read, "DEL")] * alts.get("DEL", 0)
        return reads
    p0 = site["start"] - 1
    start0 = p0 - 25
    ref_read = seq[start0:start0 + READ_LEN]
    reads += [(start0, [(0, READ_LEN)], ref_read, "REF")] * n_ref
    for allele, n in alts.items():
        alt_read = ref_read[:25] + allele + ref_read[26:]
        reads += [(start0, [(0, READ_LEN)], alt_read, allele)] * n
    return reads


def write_bam(path, ref, sample, plan):
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": c, "LN": CONTIG_LEN} for c in ref],
              "RG": [{"ID": sample, "SM": sample}]}
    records, truth = [], {}
    for site, n_ref, alts in plan:
        reads = build_reads(ref, site, n_ref, alts)
        for i, (start0, cigar, seq, allele) in enumerate(reads):
            reverse = i % 2 == 1
            records.append((site["chrom"], start0, cigar, seq, reverse,
                            f"{sample}_{site['chrom']}_{site['start']}_{i}"))
        truth[(site["chrom"], site["start"])] = reads
    tid = {c: i for i, c in enumerate(ref)}
    records.sort(key=lambda r: (tid[r[0]], r[1], r[5]))
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for chrom, start0, cigar, seq, reverse, name in records:
            a = pysam.AlignedSegment(out.header)
            a.query_name = name
            a.query_sequence = seq
            a.flag = 16 if reverse else 0
            a.reference_id = tid[chrom]
            a.reference_start = start0
            a.mapping_quality = 60
            a.cigartuples = cigar
            a.query_qualities = pysam.qualitystring_to_array("?" * len(seq))
            a.set_tag("RG", sample)
            out.write(a)
    pysam.index(str(path))
    return truth


def count_rows(sample, sites, truth):
    """Designed counts per site row: reads of this row's alt vs ref vs other, plus forward."""
    rows = []
    for s in sites:
        reads = truth.get((s["chrom"], s["start"]), [])
        alt_key = "DEL" if s["vt"] == "DEL" else s["alt"]
        n_ref = n_alt = n_tot = f_ref = f_alt = f_tot = 0
        for i, (_, _, _, allele) in enumerate(reads):
            fwd = i % 2 == 0
            n_tot += 1
            f_tot += fwd
            if allele == "REF":
                n_ref += 1
                f_ref += fwd
            elif allele == alt_key:
                n_alt += 1
                f_alt += fwd
        rows.append([sample, s["chrom"], s["start"], s["ref"], s["alt"],
                     n_ref, n_alt, n_tot, f_tot, f_ref, f_alt])
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out-dir", default=str(HERE))
    a = ap.parse_args()
    out = Path(a.out_dir)
    (out / "bams").mkdir(parents=True, exist_ok=True)

    rng = random.Random(0)
    ref = make_reference(rng)
    write_fasta(ref, out / "ref.fa")
    pysam.faidx(str(out / "ref.fa"))

    sites, plan = design_sites(ref)
    with open(out / "gbcms_sites.maf", "w", newline="\n") as fh:
        fh.write("\t".join(MAF_COLUMNS) + "\n")
        for s in sites:
            fh.write("\t".join(str(x) for x in [
                s["gene"], s["chrom"], s["start"], s["end"], s["vc"], s["vt"], s["ref"], s["ref"],
                s["alt"], "synpat", "", 0, 0, 0, 0, "."]) + "\n")

    counts = []
    for sample in SAMPLES:
        truth = write_bam(out / "bams" / f"{sample}.bam", ref, sample, plan[sample])
        counts += count_rows(sample, sites, truth)
    with open(out / "gbcms_expected_counts.tsv", "w", newline="\n") as fh:
        fh.write("\t".join(COUNT_COLUMNS) + "\n")
        for r in counts:
            fh.write("\t".join(str(x) for x in r) + "\n")
    for f in sorted((out / "bams").iterdir()):
        print(f"{f.name}\t{f.stat().st_size} bytes")


if __name__ == "__main__":
    main()
