#!/usr/bin/env python3
"""Generate the synthetic 2-sample fixture (s1/s2 MAF + CNV) for PHYLOWGS_CREATEINPUTMULTI.

Derived from the msk createinput module test MAF (temp_test_somatic_unfiltered.maf,
sample barcodes are the placeholders TUMOR/NORMAL; no patient/sample IDs):
  s1.maf = source MAF unchanged
  s2.maf = source with t_alt_count/t_ref_count scaled by U(0.6, 1.4) per row and
           ~10% of rows dropped (so those sites are absent from s2 -> imputed)
  s{1,2}.cnvs.txt = source CNV file (S2 CNVs = S1 CNVs)
Deterministic (seed 0).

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

    for s in ("s1", "s2"):
        shutil.copyfile(a.cnvs, HERE / f"{s}.cnvs.txt")
    print(f"s1 rows={len(rows)} s2 rows={len(out)}")


if __name__ == "__main__":
    main()
