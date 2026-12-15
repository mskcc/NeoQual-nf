#!/usr/bin/env python3
"""Generate the synthetic 2-sample fixture (s1/s2 MAF + CNV) for PHYLOWGS_CREATEINPUTMULTI.

Derived from the msk createinput module test MAF (temp_test_somatic_unfiltered.maf,
sample barcodes are the placeholders TUMOR/NORMAL; no patient/sample IDs):
  s1.maf = source MAF unchanged
  s2.maf = source with t_alt_count/t_ref_count scaled by U(0.6, 1.4) per row and
           ~10% of rows dropped (so those sites are absent from s2 -> imputed)
  s3.maf = same recipe with seed 1 (third tumor for the 3-tumor patient of the
           pipeline-level multisample stub test)
  s{1,2,3}.cnvs.txt = source CNV file (S2/S3 CNVs = S1 CNVs)
Deterministic (s2 seed 0, s3 seed 1; the s2 stream is untouched by the s3 block).

Usage: make_fixture.py --maf temp_test_somatic_unfiltered.maf --cnvs cnvs.txt
"""
import argparse
import csv
import random
import shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
DROP_FRACTION = 0.10


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--maf", required=True)
    ap.add_argument("--cnvs", required=True)
    a = ap.parse_args()

    rng = random.Random(0)
    with open(a.maf, newline="") as fh:
        lines = fh.readlines()
    comments = [ln for ln in lines if ln.startswith("#")]
    body = [ln for ln in lines if not ln.startswith("#")]
    reader = csv.DictReader(body, dialect="excel-tab")
    fields = reader.fieldnames
    rows = list(reader)
    for col in ("t_alt_count", "t_ref_count", "t_depth", "Tumor_Sample_Barcode"):
        assert col in fields, f"source MAF lacks {col}"
    assert {r["Tumor_Sample_Barcode"] for r in rows} == {"TUMOR"}, "unexpected sample barcode"

    shutil.copyfile(a.maf, HERE / "s1.maf")

    out = []
    for r in rows:
        if rng.random() < DROP_FRACTION:
            continue
        r = dict(r)
        alt = round(int(r["t_alt_count"]) * rng.uniform(0.6, 1.4))
        ref = max(1, round(int(r["t_ref_count"]) * rng.uniform(0.6, 1.4)))
        r["t_alt_count"], r["t_ref_count"], r["t_depth"] = str(alt), str(ref), str(alt + ref)
        out.append(r)
    assert 0 < len(out) < len(rows)
    with open(HERE / "s2.maf", "w", newline="") as fh:
        fh.writelines(comments)
        w = csv.DictWriter(fh, fieldnames=fields, dialect="excel-tab", lineterminator="\n")
        w.writeheader()
        w.writerows(out)

    rng3 = random.Random(1)
    out3 = []
    for r in rows:
        if rng3.random() < DROP_FRACTION:
            continue
        r = dict(r)
        alt = round(int(r["t_alt_count"]) * rng3.uniform(0.6, 1.4))
        ref = max(1, round(int(r["t_ref_count"]) * rng3.uniform(0.6, 1.4)))
        r["t_alt_count"], r["t_ref_count"], r["t_depth"] = str(alt), str(ref), str(alt + ref)
        out3.append(r)
    assert 0 < len(out3) < len(rows)
    with open(HERE / "s3.maf", "w", newline="") as fh:
        fh.writelines(comments)
        w = csv.DictWriter(fh, fieldnames=fields, dialect="excel-tab", lineterminator="\n")
        w.writeheader()
        w.writerows(out3)

    for s in ("s1", "s2", "s3"):
        shutil.copyfile(a.cnvs, HERE / f"{s}.cnvs.txt")
    print(f"s1 rows={len(rows)} s2 rows={len(out)} s3 rows={len(out3)}")


if __name__ == "__main__":
    main()
