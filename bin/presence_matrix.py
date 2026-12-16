#!/usr/bin/env python3
"""Patient-level neoantigen presence matrix for patient-level (joint-tree) mode.

One row per neoantigen of the patient's union, a TRUE/FALSE column per tumor (the variant is a
row in that tumor's own MAF), sorted by tumor key, and `n_tumors`. The per-tumor
`<view>_neoantigens.tsv` files written by per_tumor_counts.py hold only a tumor's own rows
(Option B), so this matrix is where the shared and private view lives.

Usage: presence_matrix.py --neoantigens-tsv U.tsv --all-tumors-mafs t1=a.maf t2=b.maf \
           --out <patient>.neoantigen_presence.tsv

Raises (never reports 0) on a header-only MAF, a duplicate id and a neoantigen whose mutation id
is in no tumor's MAF. stdlib only.
"""
import argparse
import sys

import per_tumor_counts as ptc

FIXED_COLUMNS = ["id", "mutation_id", "Gene", "HLA_gene_id", "sequence"]


def presence_matrix(union_tsv, called_by_tumor):
    """Rows of the matrix, in the union TSV's order."""
    tumors = sorted(called_by_tumor)
    out = []
    for row in ptc.check_resolvable(union_tsv, called_by_tumor):
        entry = {k: row.get(k, "") for k in FIXED_COLUMNS}
        for t in tumors:
            hit = row["mutation_id"] in called_by_tumor[t]["neoantigen_keys"]
            entry[t] = "TRUE" if hit else "FALSE"
        entry["n_tumors"] = sum(1 for t in tumors if entry[t] == "TRUE")
        out.append(entry)
    return out


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--neoantigens-tsv", required=True,
                        help="the patient's union neoantigens TSV (convertannotjson output)")
    parser.add_argument("--all-tumors-mafs", nargs="+", required=True, metavar="TUMOR=PATH")
    parser.add_argument("--out", required=True)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    called_by_tumor = ptc.called_by_tumor_from_specs(args.all_tumors_mafs)
    rows = presence_matrix(args.neoantigens_tsv, called_by_tumor)
    columns = FIXED_COLUMNS + sorted(called_by_tumor) + ["n_tumors"]
    ptc.write_table(args.out, columns, rows)
    print(f"{len(rows)} neoantigens over {len(called_by_tumor)} tumors -> {args.out}")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except ValueError as exc:
        sys.stderr.write(f"presence_matrix.py: {exc}\n")
        sys.exit(2)
