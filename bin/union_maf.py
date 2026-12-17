#!/usr/bin/env python3
"""Build one union MAF per patient from several tumor MAFs (primary first).

Variant key: Chromosome, Start_Position, Reference_Allele, Tumor_Seq_Allele2,
Variant_Type; the Chromosome part is compared without a leading "chr" (and with
M/MT/chrM unified). Output rows carry the NORMALISED bare chromosome ("chr1" -> "1",
M/chrM -> "MT"), because PhyloWGS drops "chr"-prefixed rows and names its ssms bare.
The primary (first) tumor's row is the representative; annotation columns that must
agree are compared across tumors and any disagreement is a hard failure with a count.
A variant key repeated inside one tumor MAF is a hard failure (as in per_tumor_counts).
Tumor_Sample_Barcode is rewritten to the patient key.
"""
import argparse
import csv
import sys

KEY_COLS = ["Chromosome", "Start_Position", "Reference_Allele",
            "Tumor_Seq_Allele2", "Variant_Type"]
MUST_AGREE = ["Hugo_Symbol", "Variant_Classification", "Variant_Type", "Feature",
              "HGVSc", "HGVSp_Short", "Protein_position", "Amino_acids",
              "Additional_Transcripts"]
BARCODE = "Tumor_Sample_Barcode"


def read_maf(path):
    """Return (comment_lines, header, rows) for one MAF."""
    with open(path, newline="") as fh:
        comments = []
        line = fh.readline()
        while line.startswith("#"):
            comments.append(line.rstrip("\r\n"))
            line = fh.readline()
        if not line.strip():
            raise ValueError(f"{path}: no header line")
        header = line.rstrip("\r\n").split("\t")
        reader = csv.DictReader(fh, fieldnames=header, delimiter="\t",
                                quoting=csv.QUOTE_NONE)
        rows = list(reader)
    n_ragged = sum(1 for r in rows if None in r or None in r.values())
    if n_ragged:
        raise ValueError(
            f"{path}: {n_ragged} data line(s) have a different number of "
            f"fields than the header")
    if not rows:
        raise ValueError(f"{path}: MAF has no data rows")
    missing = [c for c in KEY_COLS if c not in header]
    if missing:
        raise ValueError(f"{path}: missing key columns {missing}")
    return comments, header, rows


def _clean(v):
    """A MAF cell with the literal `""` some exports write treated as empty (as per_tumor_counts)."""
    v = (v or "").strip()
    return "" if v == '""' else v


def norm_chrom(c):
    """Chromosome without a leading case-insensitive 'chr'; M/MT/chrM all become 'MT'."""
    if c[:3].lower() == "chr":
        c = c[3:]
    return "MT" if c.upper() in ("M", "MT") else c


def _has_chr_prefix(r):
    return r["Chromosome"][:3].lower() == "chr"


def _key(r):
    return tuple(norm_chrom(r[c]) if c == "Chromosome" else r[c] for c in KEY_COLS)


def _checked_columns(paths, mafs):
    headers = [set(m[1]) for m in mafs]
    checked = []
    for col in MUST_AGREE:
        n_have = sum(col in h for h in headers)
        if n_have == 0:
            continue  # absent from every input: skipped
        if n_have != len(headers):
            absent = [paths[i] for i, h in enumerate(headers) if col not in h]
            raise ValueError(
                f"column {col} is in {n_have} of {len(headers)} MAF headers "
                f"(absent from: {absent})")
        checked.append(col)
    return checked


def _union_core(paths, patient):
    """Return (comments, header, rows, metrics, error_message_or_None)."""
    if len(paths) < 2:
        raise ValueError("union needs at least two MAFs; got %d" % len(paths))
    mafs = [read_maf(p) for p in paths]
    checked = _checked_columns(paths, mafs)

    reps, seen_in, per_tumor, dups, chr_pref = {}, {}, [], [], []
    conflicts = {c: 0 for c in checked}
    for i, (_, _, rows) in enumerate(mafs):
        keys, n_dup = set(), 0
        for r in rows:
            k = _key(r)
            is_dup = k in keys
            n_dup += is_dup
            keys.add(k)
            if k not in reps:
                reps[k] = r
            else:
                for c in checked:
                    if _clean(r[c]) != _clean(reps[k][c]):
                        conflicts[c] += 1
            if not is_dup:
                seen_in.setdefault(k, []).append(i)
        chr_pref.append(sum(_has_chr_prefix(r) for r in rows))
        per_tumor.append(len(keys))
        dups.append(n_dup)

    out = [dict(r, **{BARCODE: patient, "Chromosome": norm_chrom(r["Chromosome"])})
           for r in reps.values()]
    private = [0] * len(mafs)
    for idxs in seen_in.values():
        if len(idxs) == 1:
            private[idxs[0]] += 1
    metrics = {
        "n_variants_union": len(out),
        "n_variants_per_tumor": per_tumor,
        "n_private_per_tumor": private,
        "n_duplicate_keys_per_tumor": dups,
        "n_annotation_conflicts": sum(conflicts.values()),
        "n_chr_prefixed_per_tumor": chr_pref,
    }
    msgs = []
    bad = {c: n for c, n in conflicts.items() if n}
    if bad:
        detail = ", ".join(f"{c}: {n}" for c, n in bad.items())
        msgs.append(f"{metrics['n_annotation_conflicts']} annotation conflicts "
                    f"across tumors ({detail})")
    if any(dups):
        # per_tumor_counts rejects these too, but only after the multi-day joint fit
        detail = ", ".join(f"{paths[i]}: {n}" for i, n in enumerate(dups) if n)
        msgs.append(f"duplicate variant key(s) within one tumor MAF ({detail})")
    err = "; ".join(msgs) or None
    return mafs[0][0], mafs[0][1], out, metrics, err


def _union(paths, patient):
    comments, header, out, metrics, err = _union_core(paths, patient)
    if err:
        raise ValueError(err)
    return comments, header, out, metrics


def union_mafs(paths, patient):
    """Return (rows primary-first, metrics). Raises ValueError on conflicts."""
    _, _, rows, metrics = _union(paths, patient)
    return rows, metrics


def write_metrics(path, m):
    with open(path, "w") as fh:
        fh.write("metric\tvalue\n")
        for k, v in m.items():
            v = ",".join(map(str, v)) if isinstance(v, list) else v
            fh.write(f"{k}\t{v}\n")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mafs", nargs="+", required=True, help="MAFs in rank order")
    ap.add_argument("--patient", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--metrics", required=True)
    a = ap.parse_args(argv)
    try:
        comments, header, rows, m, err = _union_core(a.mafs, a.patient)
    except ValueError as e:
        print(f"union_maf: {e}", file=sys.stderr)
        return 1
    write_metrics(a.metrics, m)
    if err:
        print(f"union_maf: {err}", file=sys.stderr)
        return 1
    with open(a.out, "w", newline="") as fh:
        for c in comments:
            fh.write(c + "\n")
        w = csv.DictWriter(fh, fieldnames=header, delimiter="\t",
                           quoting=csv.QUOTE_NONE, quotechar=None,
                           extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
