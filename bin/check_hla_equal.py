#!/usr/bin/env python3
"""Fail when one patient's tumors do not all carry the same HLA alleles.

Input: one file per tumor (primary first) holding the HLA string GENERATEHLASTRING emits,
e.g. ``HLA-A*02:01,HLA-A*24:02,HLA-B*07:02,...``. Alleles are compared as SETS (order and
separator differences are irrelevant); spelling is NOT normalised because every input comes
from the same generator. A file with no alleles is an error, never "equal because empty".
"""
import argparse
import re
import sys


def hla_sets(paths):
    sets = []
    for i, path in enumerate(paths):
        with open(path) as fh:
            alleles = frozenset(t for t in re.split(r"[,\s]+", fh.read()) if t)
        if not alleles:
            raise ValueError(f"HLA input for tumor index {i} is empty ({path}); cannot compare")
        sets.append(alleles)
    return sets


def check_hla_equal(paths):
    sets = hla_sets(paths)
    problems = []
    for i, s in enumerate(sets[1:], start=1):
        diff = sets[0] ^ s
        if diff:
            problems.append(
                f"tumor index {i} differs from primary (index 0) by {len(diff)} differing "
                f"alleles: {', '.join(sorted(diff))}"
            )
    if problems:
        raise ValueError("HLA mismatch: " + "; ".join(problems))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--hla", nargs="+", required=True, help="HLA string files, primary tumor first")
    args = ap.parse_args(argv)
    try:
        check_hla_equal(args.hla)
    except ValueError as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
