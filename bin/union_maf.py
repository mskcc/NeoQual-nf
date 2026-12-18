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

With --fai and --gbcms-sites (both or neither), the same representative rows are also
written as the GetBaseCountsMultiSample site list (amendment 2026-12-17, Rulings 3-4):
canonical contigs (1-22, X, Y) only, renamed to the reference .fai's contig style,
Tumor_Seq_Allele1 = Reference_Allele, the 14 columns GBCMS requires present, an empty
Hugo_Symbol written as `Unknown` in the site list only (intergenic/non-coding rows routinely have
none; the union MAF keeps the real, empty value; counted as n_empty_hugo), an empty
Variant_Classification a hard error (an unannotated row, not a routine one), empty t_/n_ count
cells written as 0, and a final `gbcms_pad` column of `.` so no row ends in an empty field (real GBCMS 1.2.x
drops an empty last field when it splits a row and then reads past the row: segfault, plan G7),
no comment lines, LF only.
Its counts (n_sites_gbcms, n_sites_noncanonical, n_multiallelic_positions, n_empty_hugo) are
appended to the metrics TSV.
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
CANONICAL = [str(i) for i in range(1, 23)] + ["X", "Y"]
# GetBaseCountsMultiSample v1.2.5 loadVariantFileMAF exits when any of these is absent
GBCMS_REQUIRED = ["Hugo_Symbol", "Chromosome", "Start_Position", "End_Position",
                  "Reference_Allele", "Tumor_Seq_Allele1", "Tumor_Seq_Allele2",
                  BARCODE, "Matched_Norm_Sample_Barcode", "t_ref_count", "t_alt_count",
                  "n_ref_count", "n_alt_count", "Variant_Classification"]
# GBCMS exits on an empty value in these. Hugo_Symbol is empty on routine intergenic/non-coding
# rows, so the SITE LIST gets a placeholder there (the union MAF keeps the real value);
# Variant_Classification is filled by every annotator, so an empty one stays a hard error.
GBCMS_NONEMPTY = ["Hugo_Symbol", "Variant_Classification"]
GBCMS_PLACEHOLDER = {"Hugo_Symbol": "Unknown"}
# count columns GBCMS reads from the site list; an empty cell is written as 0 there
GBCMS_COUNT_COLS = ["t_ref_count", "t_alt_count", "n_ref_count", "n_alt_count"]
# last column of the site list: GBCMS 1.2.x getline-splits a row on tabs and drops an EMPTY last
# field, then reads past the row (segfault, G7 job on Iris). A non-empty sentinel prevents that.
GBCMS_PAD_COL, GBCMS_PAD_VALUE = "gbcms_pad", "."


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


def fai_names(fai_path):
    """Contig names (first column) of a .fai, in file order."""
    with open(fai_path) as fh:
        return [ln.split("\t", 1)[0].rstrip("\r\n") for ln in fh if ln.strip()]


def contig_style(fai_path):
    """'chr' or 'bare': how the reference .fai spells the canonical contigs (1-22, X, Y).

    Decided by which spelling the .fai's canonical contigs use (a test reference may hold
    only some of them). Neither spelling present, or both, is an error naming both styles
    and the first five .fai names: never a guess.
    """
    names = fai_names(fai_path)
    present = set(names)
    n_bare = sum(c in present for c in CANONICAL)
    n_chr = sum("chr" + c in present for c in CANONICAL)
    if n_bare and not n_chr:
        return "bare"
    if n_chr and not n_bare:
        return "chr"
    raise ValueError(
        f"{fai_path}: cannot tell the contig style: {n_bare} canonical contigs named bare "
        f"('1'...) and {n_chr} named 'chr' ('chr1'...); expected exactly one style. "
        f"First .fai names: {names[:5]}")


def write_gbcms_sites(rows, fai_path, out_path):
    """Write the GBCMS site MAF from the union rows; return its counts.

    rows are union_mafs() output (bare chromosome, barcode = patient); every row must carry
    the same columns, the first row's order is the output's.
    """
    if not rows:
        raise ValueError("no union rows to write as GBCMS sites")
    style = contig_style(fai_path)
    header = list(rows[0].keys())
    # A None cell is a short row (csv would write it as empty): an error, never an empty value.
    # Other GBCMS columns (t_ref_count, n_alt_count...) may legitimately be empty strings.
    n_short = sum(any(v is None for v in r.values()) or None in r for r in rows)
    if n_short:
        raise ValueError(f"GBCMS site list: {n_short} union row(s) have missing (None) cells")
    missing = [c for c in GBCMS_REQUIRED if c not in header]
    if missing:
        raise ValueError(f"GBCMS site list: required column(s) {missing} missing from the union MAF")
    if GBCMS_PAD_COL in header:
        raise ValueError(f"GBCMS site list: the union MAF already has a '{GBCMS_PAD_COL}' column")
    header = header + [GBCMS_PAD_COL]
    out, n_noncanon, empty = [], 0, {c: 0 for c in GBCMS_NONEMPTY}
    for r in rows:
        chrom = norm_chrom(r["Chromosome"])
        if chrom not in CANONICAL:
            n_noncanon += 1
            continue
        for c in GBCMS_NONEMPTY:
            empty[c] += not _clean(r[c])
        counts = {c: r[c] if _clean(r[c]) else "0" for c in GBCMS_COUNT_COLS}
        filled = {c: v for c, v in GBCMS_PLACEHOLDER.items() if not _clean(r[c])}
        out.append(dict(r, **counts, **filled, **{"Chromosome": "chr" + chrom if style == "chr" else chrom,
                                                  "Tumor_Seq_Allele1": r["Reference_Allele"],
                                                  GBCMS_PAD_COL: GBCMS_PAD_VALUE}))
    bad = {c: n for c, n in empty.items() if n and c not in GBCMS_PLACEHOLDER}
    if bad:
        detail = ", ".join(f"{c}: {n} row(s)" for c, n in bad.items())
        raise ValueError(f"GBCMS site list: empty {detail} (GBCMS exits on an empty value)")
    if not out:
        raise ValueError(f"GBCMS site list: all {n_noncanon} union rows are on non-canonical contigs")
    _check_sites(out, set(fai_names(fai_path)), fai_path)
    positions = {}
    for r in out:
        p = (r["Chromosome"], r["Start_Position"])
        positions[p] = positions.get(p, 0) + 1
    with open(out_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=header, delimiter="\t",
                           quoting=csv.QUOTE_NONE, quotechar=None,
                           extrasaction="raise", lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    return {
        "n_sites_gbcms": len(out),
        "n_sites_noncanonical": n_noncanon,
        "n_multiallelic_positions": sum(n > 1 for n in positions.values()),
        "n_empty_hugo": empty["Hugo_Symbol"],
    }


def _check_sites(out, fai_set, fai_path):
    """Raise on a site whose contig the GBCMS reference lacks (named, with row counts per
    contig) or on a cell holding a tab, CR or LF."""
    absent = {}
    for r in out:
        if r["Chromosome"] not in fai_set:
            absent[r["Chromosome"]] = absent.get(r["Chromosome"], 0) + 1
    if absent:
        detail = ", ".join(f"{c}: {n} row(s)" for c, n in sorted(absent.items()))
        raise ValueError(f"GBCMS site list: {sum(absent.values())} site(s) on contig(s) absent "
                         f"from {fai_path} ({detail})")
    n_bad_cells = sum(any(ch in v for ch in "\t\r\n") for r in out for v in r.values())
    if n_bad_cells:
        raise ValueError(f"GBCMS site list: {n_bad_cells} cell(s) contain a tab, CR or LF")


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
    ap.add_argument("--fai", help="reference .fai (contig style of the GBCMS site list)")
    ap.add_argument("--gbcms-sites", help="output: GBCMS site MAF (requires --fai)")
    a = ap.parse_args(argv)
    if bool(a.fai) != bool(a.gbcms_sites):
        ap.error("--fai and --gbcms-sites must be given together")
    try:
        comments, header, rows, m, err = _union_core(a.mafs, a.patient)
    except ValueError as e:
        print(f"union_maf: {e}", file=sys.stderr)
        return 1
    if not err and a.gbcms_sites:
        try:
            m.update(write_gbcms_sites(rows, a.fai, a.gbcms_sites))
        except ValueError as e:
            err = str(e)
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
