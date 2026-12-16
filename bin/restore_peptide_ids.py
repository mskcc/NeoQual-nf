#!/usr/bin/env python3
"""Rewrite the ``Identity`` column of a formatted netMHC TSV from new ids back to legacy ids.

Inverse of rename_peptide_ids.py: every ``V<idx36>_<M|W>`` is mapped through the sidecar
(``new_id -> legacy_id``). Any Identity not in the sidecar is an error (never dropped or
passed through), so an un-renamed TSV, a TSV paired with the wrong sidecar, or a TSV with extra
(e.g. neoSV) records fails loudly. All other bytes of each row are kept. stdlib only.
"""
import argparse
import os
import sys


def load_sidecar(path):
    with open(path) as fh:
        head = fh.readline().rstrip("\r\n").split("\t")
        if "new_id" not in head or "legacy_id" not in head:
            raise ValueError(f"sidecar {path} lacks new_id/legacy_id columns")
        ni, li = head.index("new_id"), head.index("legacy_id")
        mapping = {}
        for ln in fh:
            f = ln.rstrip("\r\n").split("\t")
            if f[ni] in mapping:
                raise ValueError(f"sidecar {path}: duplicate new_id {f[ni]}")
            mapping[f[ni]] = f[li]
    return mapping


def restore_tsv(tsv_in, sidecar, tsv_out):
    """Return the number of data rows rewritten; raise on any id absent from the sidecar."""
    for src in (tsv_in, sidecar):
        if os.path.exists(tsv_out) and os.path.samefile(src, tsv_out):
            raise ValueError(f"refusing to overwrite input {src} via output path {tsv_out}")
    mapping = load_sidecar(sidecar)
    with open(tsv_in) as fh:
        lines = [ln.rstrip("\r\n") for ln in fh]
    if not lines:
        raise ValueError(f"TSV {tsv_in} is empty (no header)")
    head = lines[0].split("\t")
    if head.count("Identity") != 1:
        raise ValueError(f"TSV {tsv_in}: expected exactly one Identity column, header {head}")
    col = head.index("Identity")
    out, unknown = [lines[0]], {}
    for n, ln in enumerate(lines[1:], start=2):
        if not ln:
            continue
        f = ln.split("\t")
        if len(f) <= col:
            raise ValueError(f"TSV {tsv_in} line {n}: {len(f)} fields, no Identity value")
        if f[col] not in mapping:
            unknown[f[col]] = unknown.get(f[col], 0) + 1
            continue
        f[col] = mapping[f[col]]
        out.append("\t".join(f))
    if unknown:
        raise ValueError(f"{sum(unknown.values())} rows carry {len(unknown)} ids not in the "
                         f"sidecar: {sorted(unknown)[:10]}")
    with open(tsv_out, "w") as fh:
        fh.writelines(ln + "\n" for ln in out)
    return len(out) - 1


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--tsv", required=True, help="formatted netMHCpan/netMHCstabpan TSV")
    ap.add_argument("--sidecar", required=True, help="*.peptide_ids.tsv from rename_peptide_ids.py")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    try:
        n = restore_tsv(a.tsv, a.sidecar, a.out)
    except ValueError as e:
        print(f"ERROR: restore_peptide_ids: {e}", file=sys.stderr)
        return 1
    print(f"restore_peptide_ids: {n} rows rewritten", file=sys.stderr)
    if n == 0:
        print("WARNING: restore_peptide_ids: TSV has 0 data rows", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
