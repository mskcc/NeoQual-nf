#!/usr/bin/env python3
"""Fail when one patient's tumors do not all carry the same HLA alleles.

Failing check: one file per tumor (primary first) holding the HLA string GENERATEHLASTRING
emits, e.g. ``HLA-A*02:01,HLA-A*24:02,HLA-B*07:02,...`` (two-field alleles). Alleles are
compared as per-locus MULTISETS (the locus is part of each token, so one Counter over the
tokens is exactly that): order and separators are irrelevant, but a homozygous locus
``{x,x}`` differs from a malformed one-allele locus ``{x}``. Spelling is NOT normalised
because every input comes from the same generator.

Optional ``--raw``: the POLYSOLVER files the strings were made from (same order). They
carry full resolution, so they can differ (e.g. 02_01_01 vs 02_01_02) while the strings are
equal; that is probably polysolver noise, so it only WARNS and is counted in
``--metrics`` (n_raw_only_differences). A string difference always fails.

A file with no alleles is an error, never "equal because empty".

``--failed-report PATH`` (patient-level mode): a string-level mismatch is a per-PATIENT
outcome, not a run error. The script then writes PATH (one row per differing locus per tumor,
against the primary) and exits 0, so the caller can drop only that patient. Without it a
mismatch exits 1 as before. Input errors (empty HLA, length mismatch) always exit 1.
"""
import argparse
import re
import sys
from collections import Counter


def hla_sets(paths):
    """Distinct alleles per input file (the flat view of hla_multisets)."""
    return [frozenset(c) for c in hla_multisets(paths)]


def hla_multisets(paths):
    out = []
    for i, path in enumerate(paths):
        with open(path) as fh:
            toks = [t for t in re.split(r"[,\s]+", fh.read()) if t]
        if not toks:
            raise ValueError(f"HLA input for tumor index {i} is empty ({path}); cannot compare")
        out.append(Counter(toks))
    return out


def raw_multisets(paths):
    """POLYSOLVER winners files: whitespace-separated, locus-header tokens (HLA-A) skipped."""
    out = []
    for i, path in enumerate(paths):
        with open(path) as fh:
            toks = [t for t in re.split(r"\s+", fh.read()) if t and not t.startswith("HLA")]
        if not toks:
            raise ValueError(f"raw HLA input for tumor index {i} is empty ({path}); cannot compare")
        out.append(Counter(toks))
    return out


def _fmt(c):
    return ", ".join(sorted(c.elements())) or "(none)"


def _label(ids, i):
    return ids[i] if ids and i < len(ids) else f"tumor index {i}"


def raw_difference_count(raw):
    sets = raw_multisets(raw)
    return sum(sum((sets[0] - s).values()) + sum((s - sets[0]).values()) for s in sets[1:])


class HlaMismatch(ValueError):
    """String-level allele difference between tumors (as opposed to unreadable input)."""


def _locus(token):
    return token.split("*", 1)[0]


def locus_differences(paths, sample_ids=None):
    """Per (tumor index >= 1, locus) differences against the primary (index 0):
    a list of (index, label, locus, only_in_primary, only_in_tumor), loci sorted. Empty when
    every tumor's per-locus multiset equals the primary's."""
    sets = hla_multisets(paths)
    rows = []
    for i, s in enumerate(sets[1:], start=1):
        a, b = sets[0] - s, s - sets[0]
        for locus in sorted({_locus(t) for t in list(a) + list(b)}):
            la = Counter({t: n for t, n in a.items() if _locus(t) == locus})
            lb = Counter({t: n for t, n in b.items() if _locus(t) == locus})
            rows.append((i, _label(sample_ids, i), locus, _fmt(la), _fmt(lb)))
    return rows


FAILED_REPORT_HEADER = ["tumor_index", "sample_id", "primary_sample_id", "locus",
                        "only_in_primary", "only_in_tumor"]


def write_failed_report(path, rows, sample_ids=None):
    with open(path, "w") as fh:
        fh.write("\t".join(FAILED_REPORT_HEADER) + "\n")
        for i, label, locus, only_p, only_t in rows:
            fh.write("\t".join([str(i), label, _label(sample_ids, 0), locus, only_p, only_t]) + "\n")


def check_hla_equal(paths, raw=None, sample_ids=None):
    """Raise ValueError on any string-level difference; return a list of WARNING strings
    (raw-only differences)."""
    if raw is not None and len(raw) != len(paths):
        raise ValueError(f"{len(paths)} HLA strings but {len(raw)} raw files")
    sets = hla_multisets(paths)
    raw_sets = raw_multisets(raw) if raw is not None else None
    problems = []
    for i, s in enumerate(sets[1:], start=1):
        a, b = sets[0] - s, s - sets[0]
        n = sum(a.values()) + sum(b.values())
        if n:
            problems.append(
                f"tumor index {i} ({_label(sample_ids, i)}) differs from primary (index 0) by "
                f"{n} differing alleles: only in primary: {_fmt(a)}; "
                f"only in {_label(sample_ids, i)}: {_fmt(b)}"
            )
    if problems:
        raise HlaMismatch("HLA mismatch: " + "; ".join(problems))
    warnings = []
    if raw_sets is not None:
        for i, s in enumerate(raw_sets[1:], start=1):
            a, b = raw_sets[0] - s, s - raw_sets[0]
            n = sum(a.values()) + sum(b.values())
            if n:
                warnings.append(
                    f"WARNING: raw POLYSOLVER alleles of {_label(sample_ids, i)} differ from primary "
                    f"by {n} alleles beyond the two-field strings (only in primary: {_fmt(a)}; "
                    f"only in {_label(sample_ids, i)}: {_fmt(b)}); strings are equal so not failing"
                )
    return warnings


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--hla", nargs="+", required=True, help="HLA string files, primary tumor first")
    ap.add_argument("--raw", nargs="+", help="raw POLYSOLVER files, same order as --hla")
    ap.add_argument("--sample-ids", nargs="+", help="sample ids, same order as --hla (messages only)")
    ap.add_argument("--metrics", help="write metric<TAB>value with n_raw_only_differences")
    ap.add_argument("--failed-report",
                    help="on a string-level mismatch write this per-locus report and exit 0 "
                         "(the patient fails, not the run); nothing is written when equal")
    args = ap.parse_args(argv)
    try:
        try:
            warnings = check_hla_equal(args.hla, raw=args.raw, sample_ids=args.sample_ids)
        except HlaMismatch as e:
            print(f"ERROR: {e}", file=sys.stderr)
            if args.failed_report is None:
                return 1
            # per-patient failure: the report is the outcome, the input itself was readable
            rows = locus_differences(args.hla, sample_ids=args.sample_ids)
            if not rows:
                raise AssertionError("HLA mismatch raised but no per-locus difference found") from e
            write_failed_report(args.failed_report, rows, sample_ids=args.sample_ids)
            warnings = []
        n_raw = raw_difference_count(args.raw) if args.raw else 0
    except ValueError as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 1
    for w in warnings:
        print(w, file=sys.stderr)
    if args.metrics:
        with open(args.metrics, "w") as fh:
            fh.write(f"metric\tvalue\nn_raw_only_differences\t{n_raw}\n")
    return 0

if __name__ == "__main__":
    sys.exit(main())
