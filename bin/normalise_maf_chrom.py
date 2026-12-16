#!/usr/bin/env python3
"""Write bare chromosome names into one MAF (patient-level mode, before PhyloWGS).

PhyloWGS's MAF path accepts only bare 1-22/X/Y and silently drops "chr"-prefixed rows, and
its ssm names are always bare. So a leading case-insensitive "chr" is stripped from the
Chromosome column and M/MT/chrM become "MT" (same rule as union_maf.norm_chrom). Everything
else is byte-for-byte preserved: "#" comment lines, column order, line endings; a MAF that is
already bare is written out unchanged.

Two rows that share a variant key only AFTER normalisation (e.g. chr1:100 and 1:100) and
differ in a must-agree annotation column are a hard error (they would be two different
variants on one site); with identical annotation they are harmless and not counted.
"""
import argparse
import sys

from union_maf import KEY_COLS, MUST_AGREE, norm_chrom


def _split_eol(line):
    body = line.rstrip("\r\n")
    return body, line[len(body):]


def normalise_maf(path_in, path_out):
    """Write path_out; return {n_rows, n_chr_prefixed, n_key_collisions}. Raises ValueError."""
    with open(path_in, newline="", encoding="utf-8", errors="surrogateescape") as fh:
        lines = fh.readlines()
    h = 0
    while h < len(lines) and lines[h].startswith("#"):
        h += 1
    if h >= len(lines) or not lines[h].strip():
        raise ValueError(f"{path_in}: no header line")
    header = _split_eol(lines[h])[0].split("\t")
    missing = [c for c in KEY_COLS if c not in header]
    if missing:
        raise ValueError(f"{path_in}: missing key columns {missing}")
    ci = header.index("Chromosome")
    key_idx = [header.index(c) for c in KEY_COLS]
    agree_idx = [header.index(c) for c in MUST_AGREE if c in header]

    out, seen, n_rows, n_pref, collisions = lines[: h + 1], {}, 0, 0, []
    for ln, line in enumerate(lines[h + 1:], start=h + 2):
        body, eol = _split_eol(line)
        if not body and not eol:
            continue
        f = body.split("\t")
        if len(f) != len(header):
            raise ValueError(f"{path_in}: line {ln} has {len(f)} fields, header has {len(header)}")
        n_rows += 1
        raw = f[ci]
        new = norm_chrom(raw)
        n_pref += raw[:3].lower() == "chr"
        f[ci] = new
        k = tuple(f[i] for i in key_idx)
        annot = tuple(f[i] for i in agree_idx)
        prev = seen.get(k)
        if prev is None:
            seen[k] = (raw, annot)
        elif prev[0] != raw and prev[1] != annot:
            collisions.append((k, prev[0], raw))
        out.append("\t".join(f) + eol if new != raw else line)
    if collisions:
        k, a, b = collisions[0]
        raise ValueError(
            f"{path_in}: {len(collisions)} key collision(s) after chromosome normalisation "
            f"with different annotation, e.g. {a} vs {b} at {k[1]} {k[2]}>{k[3]}")
    with open(path_out, "w", newline="", encoding="utf-8", errors="surrogateescape") as fh:
        fh.writelines(out)
    return {"n_rows": n_rows, "n_chr_prefixed": n_pref, "n_key_collisions": len(collisions)}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--maf", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--metrics", required=True)
    a = ap.parse_args(argv)
    try:
        m = normalise_maf(a.maf, a.out)
    except ValueError as e:
        print(f"normalise_maf_chrom: {e}", file=sys.stderr)
        return 1
    with open(a.metrics, "w") as fh:
        fh.write("metric\tvalue\n")
        for k, v in m.items():
            fh.write(f"{k}\t{v}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
