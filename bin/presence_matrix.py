#!/usr/bin/env python3
"""Patient-level neoantigen presence matrix for patient-level (joint-tree) mode.

One row per neoantigen of the patient's union, a TRUE/FALSE column per tumor (the variant is a
row in that tumor's own MAF) and `n_tumors`. The per-tumor `neoantigens.tsv` files written by
per_tumor_counts.py hold only a tumor's own rows (Option B), so this matrix is where the shared
and private view lives.

Usage: presence_matrix.py --neoantigens-tsv U.tsv --all-tumors-mafs t1=a.maf t2=b.maf \
           --out <patient>.neoantigen_presence.tsv

Raises (never reports 0) on a header-only MAF, a duplicate id, a neoantigen whose mutation id is
in no tumor's MAF, and a per-tumor TSV for an unknown tumor. stdlib only.
"""
import argparse
import sys

import per_tumor_counts as ptc


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--neoantigens-tsv", required=True,
                        help="the patient's union neoantigens TSV (convertannotjson output)")
    parser.add_argument("--per-tumor-tsv", nargs="*", default=[], metavar="TUMOR=PATH",
                        help="optional: build the union from the per-tumor Option B files instead")
    parser.add_argument("--all-tumors-mafs", nargs="+", required=True, metavar="TUMOR=PATH")
    parser.add_argument("--out", required=True)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    called_by_tumor = ptc.called_by_tumor_from_specs(args.all_tumors_mafs)
    if args.per_tumor_tsv:
        source = {}
        for spec in args.per_tumor_tsv:
            if "=" not in spec:
                raise ValueError(f"--per-tumor-tsv entry {spec!r} is not <tumor>=<path>")
            tumor, path = spec.split("=", 1)
            source[tumor] = path
    else:
        source = args.neoantigens_tsv
    rows = ptc.presence_matrix(source, called_by_tumor)
    columns = ptc.PRESENCE_FIXED_COLUMNS + sorted(called_by_tumor) + ["n_tumors"]
    ptc.write_table(args.out, columns, rows)
    print(f"{len(rows)} neoantigens over {len(called_by_tumor)} tumors -> {args.out}")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except ValueError as exc:
        sys.stderr.write(f"presence_matrix.py: {exc}\n")
        sys.exit(2)
