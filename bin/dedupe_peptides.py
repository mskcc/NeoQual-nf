#!/usr/bin/env python3
"""Deduplicate netMHCpan work by peptide SEQUENCE: FASTA records -> unique peptide list. stdlib only.

netMHCpan's per-peptide numbers are a pure function of (peptide, allele, tool version), so the
9/10-mers of a peptide FASTA can be scored once in peptide-list mode (``-p -inptype 1``) and
re-expanded afterwards (bin/expand_netmhc.py). Measured: peptide-list mode reproduces all 16
formatted columns per (allele, peptide) exactly; only ``pos`` and ``Identity`` are lost, and those
are precisely what the expansion table restores. Gain is concentrated in the WT run (overlapping
WT windows of several variants in one gene): 0-0.8 % MUT, 8-71 % WT. See
docs/superpowers/notes/2026-12-16-netmhc-id-encoding.md §5.

Enumeration is pinned to what netMHCpan does in FASTA mode with ``-l 9,10`` (the lengths both
NETMHCPAN4 and NETMHCSTABPAN pass): for each record, every window of each length in ``--lengths``
order, length-outer and 1-based position-inner, skipping lengths longer than the record. Verified
against the real binary's own per-record peptide set on the note's fixtures AND on the real-binary
probes in tests/fixtures/netmhc/real_probe.

Two behaviours come straight from those probes (netmhctools:1.1.1, netMHCpan 4.1b):

* **Non-standard residues are mapped to ``X``, not skipped.** ``...SALD*AGRI...`` prints
  ``MSFVRSALDX`` and ``...LSEUBZJOQQ...`` prints ``LSEXXXXXQ``: ``*`` and ``U B Z J O`` (anything
  outside the 20 standard amino acids) become ``X`` and the record keeps its full raw length in the
  row count. The peptide list must therefore carry the SAME substitution, otherwise the expansion
  join misses every window that covers such a residue. (``bin/split_peptides.py`` documents the
  same rule for its count, but only counts and never emits sequences, so there is nothing to share
  yet; if it ever needs the substitution, factor ``normalise_residues`` into a shared module.)
* **A record shorter than every requested length contributes nothing and is not an error**
  (netMHCpan prints "No peptides derived ... Skipped" and exits 0; an all-short FASTA gives a valid
  zero-row output). Such records are skipped and counted, never raised on.

Inputs are RENAMED FASTAs (``V<idx36>_<M|W>``, bin/rename_peptide_ids.py): the record id is the
identity the expansion restores, so ids must be unique across all inputs of one run. The optional
sidecar is used only to check that every record id is known (a FASTA/sidecar mix-up fails here
rather than in the expansion). MUT/WT pairing happens downstream through ``legacy_id``; this
script never pairs them.

The record id written to the expansion (and therefore to the expanded ``Identity`` column) is the
id netMHCpan ITSELF would print: the WHOLE header line, non ``[A-Za-z0-9_-]`` (whitespace included) mapped to ``_``,
truncated to 15 characters (``netmhc_identity``). For a renamed FASTA that is the identity function;
for a raw ``generateMutFasta`` FASTA it is what keeps the dedupe route's TSV identical to the plain
route's, and a pair of headers that collide under the rule fails the run instead of being
mis-assigned the way the legacy path does.

Outputs: ``unique.pep`` (one peptide per line, sorted, deduplicated - a netMHCpan ``-p`` input) and
``expansion.tsv`` (new_id, pos, k, seq: one row per (record, length, position), i.e. exactly the
rows a FASTA-mode run would have produced).
"""
import argparse
import os
import re
import sys

LENGTHS = (9, 10)
EXPANSION_COLS = ("new_id", "pos", "k", "seq")
MODES = ("off", "wt", "all")
DEFAULT_MODE = "off"
STANDARD_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
METRIC_COLS = ("n_records", "n_short_records", "n_records_with_nonstandard",
               "n_nonstandard_residues", "n_ids_mangled", "n_expansion_rows", "n_unique_peptides")
ID_MAX = 15
NON_ID_CHARS = re.compile(r"[^A-Za-z0-9_-]")


def normalise_residues(seq):
    """Map every residue outside the 20 standard amino acids to ``X`` (what netMHCpan prints).

    Measured on tests/fixtures/netmhc/real_probe: ``*`` -> ``X`` (STAR_M) and ``U B Z J O`` -> ``X``
    (ODD_M), with the record's row count unchanged. Returns (sequence, n_substituted); an ``X``
    already in the input is standard output for netMHCpan and is not counted as a substitution.
    """
    out, n = [], 0
    for c in seq.upper():
        if c in STANDARD_AA or c == "X":
            out.append(c)
        else:
            out.append("X")
            n += 1
    return "".join(out), n


def dedupe_applies(mode, wt_or_mut):
    """Whether the ``netmhc_dedupe`` mode covers a MUT (``M``) or WT (``W``) run."""
    if mode not in MODES:
        raise ValueError(f"unknown netmhc_dedupe mode {mode!r}, expected one of {list(MODES)}")
    side = str(wt_or_mut).upper()[:1]
    if side not in ("M", "W"):
        raise ValueError(f"expected M or W, got {wt_or_mut!r}")
    if mode == "off":
        return False
    if mode == "wt":
        return side == "W"
    return True


def netmhc_identity(name):
    """The Identity netMHCpan itself would print for a FASTA header (measured, note §1.2).

    netMHCpan takes the WHOLE header line (not its first token), maps every character outside
    ``[A-Za-z0-9_-]`` - spaces and tabs included - to ``_`` and truncates to 15 characters.
    Measured on the real binary (netmhctools:1.1.1, tests/fixtures/netmhc/real_probe/hdr.fa):
    ``a.b|c d:e_M`` -> ``a_b_c_d_e_M``, ``ab cdefghijklmnopq`` -> ``ab_cdefghijklmn``,
    ``tab<TAB>here_M`` -> ``tab_here_M``, ``x(y)z extra words here`` -> ``x_y_z_extra_wor``. The expansion restores ``Identity``
    by hand, so it must apply the SAME rule, otherwise the dedupe route emits full-length ids where
    the plain FASTA route emits truncated ones and ``generate_input`` matches different rows
    (a 16-character chr-prefixed indel name is exactly that case). For the renamed ids this route is
    built for (``V<idx36>_<M|W>``, 9 characters) the rule is the identity function.
    """
    return NON_ID_CHARS.sub("_", str(name))[:ID_MAX]


def read_fasta(path):
    """[(header, sequence)] in file order; header is the WHOLE header line without ``>``.

    netMHCpan derives Identity from the whole line (``netmhc_identity``). Leading or trailing
    whitespace in a header has NOT been measured against the binary, so it is refused loudly
    rather than guessed.
    """
    records = []
    with open(path) as fh:
        for n, raw in enumerate(fh, start=1):
            line = raw.rstrip("\r\n")
            if line.startswith(">"):
                name = line[1:]
                if not name.strip():
                    raise ValueError(f"{path} line {n}: empty FASTA header")
                if name != name.strip():
                    raise ValueError(f"{path} line {n}: FASTA header {name!r} has leading or "
                                     "trailing whitespace; how netMHCpan names such a record is "
                                     "unmeasured, so it is refused")
                records.append([name, ""])
                continue
            line = line.strip()
            if line:
                if not records:
                    raise ValueError(f"{path} line {n}: sequence before the first header")
                records[-1][1] += line
    return [(n, s) for n, s in records]


def load_sidecar_ids(path):
    with open(path) as fh:
        head = fh.readline().rstrip("\r\n").split("\t")
        if "new_id" not in head:
            raise ValueError(f"sidecar {path} lacks a new_id column: {head}")
        i = head.index("new_id")
        return {ln.rstrip("\r\n").split("\t")[i] for ln in fh if ln.strip()}


def enumerate_unique(fastas, lengths=LENGTHS, sidecar=None, metrics=None):
    """Return (unique_peptides sorted, expansion rows) for one or more renamed peptide FASTAs.

    Residues outside the 20 standard amino acids become ``X`` (``normalise_residues``) and records
    shorter than every requested length are skipped, both as the real binary does; counts land in
    ``metrics`` when a dict is passed (keys ``METRIC_COLS``). An all-short or empty input gives
    ([], []) - a valid zero-row run, not an error.

    Raises on a duplicate record id across the inputs (the expansion join keys on it) and on an id
    absent from ``sidecar`` when one is given.
    """
    if isinstance(fastas, (str, bytes, os.PathLike)):
        fastas = [fastas]
    lengths = tuple(int(k) for k in lengths)
    if not lengths or any(k < 1 for k in lengths):
        raise ValueError(f"invalid peptide lengths {lengths}")
    known = load_sidecar_ids(sidecar) if sidecar else None
    expansion, seen, unique = [], set(), set()
    counts = dict.fromkeys(METRIC_COLS, 0)
    for path in fastas:
        for header_name, raw in read_fasta(path):
            name = netmhc_identity(header_name)
            if name != header_name:
                counts["n_ids_mangled"] += 1
            if name in seen:
                raise ValueError(f"duplicate record id {name} (in {path}, FASTA header "
                                 f"{header_name}): record ids must be unique across all FASTAs of "
                                 "one dedupe, after netMHCpan's own name rule (non [A-Za-z0-9_-] "
                                 f"mapped to _, truncated to {ID_MAX} characters)")
            seen.add(name)
            if known is not None and name not in known:
                raise ValueError(f"record id {name} (in {path}) is not in the sidecar: "
                                 "FASTA and sidecar do not belong to the same rename")
            counts["n_records"] += 1
            seq, n_sub = normalise_residues(raw)
            counts["n_nonstandard_residues"] += n_sub
            counts["n_records_with_nonstandard"] += 1 if n_sub else 0
            if all(len(seq) < k for k in lengths):
                counts["n_short_records"] += 1       # netMHCpan: "No peptides derived ... Skipped"
                continue
            for k in lengths:
                for i in range(len(seq) - k + 1):
                    pep = seq[i:i + k]
                    expansion.append((name, i + 1, k, pep))
                    unique.add(pep)
    counts["n_expansion_rows"] = len(expansion)
    counts["n_unique_peptides"] = len(unique)
    if metrics is not None:
        metrics.update(counts)
    return sorted(unique), expansion


def write_expansion(path, expansion):
    with open(path, "w") as fh:
        fh.write("\t".join(EXPANSION_COLS) + "\n")
        for name, pos, k, seq in expansion:
            fh.write(f"{name}\t{pos}\t{k}\t{seq}\n")


def write_pep(path, peptides):
    with open(path, "w") as fh:
        fh.writelines(p + "\n" for p in peptides)


def refuse_overwrite(inputs, outputs):
    """Staged inputs are symlinks: never write an output through one onto its source."""
    for dst in outputs:
        for src in inputs:
            if src and os.path.exists(dst) and os.path.samefile(src, dst):
                raise ValueError(f"refusing to overwrite input {src} via output path {dst}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--fasta", required=True, action="append",
                    help="renamed peptide FASTA (repeatable; ids must be unique across them)")
    ap.add_argument("--out-pep", required=True, help="unique peptide list (netMHCpan -p input)")
    ap.add_argument("--expansion", required=True, help="expansion TSV (new_id, pos, k, seq)")
    ap.add_argument("--sidecar", help="peptide_ids.tsv from rename_peptide_ids.py (id check only)")
    ap.add_argument("--lengths", default=",".join(str(k) for k in LENGTHS),
                    help="peptide lengths, as passed to netMHCpan -l (default 9,10)")
    ap.add_argument("--metrics", help="optional TSV of the counted metrics")
    a = ap.parse_args(argv)
    metrics = {}
    try:
        refuse_overwrite(list(a.fasta) + ([a.sidecar] if a.sidecar else []),
                         [a.out_pep, a.expansion] + ([a.metrics] if a.metrics else []))
        unique, expansion = enumerate_unique(a.fasta, lengths=a.lengths.split(","),
                                             sidecar=a.sidecar, metrics=metrics)
        write_pep(a.out_pep, unique)
        write_expansion(a.expansion, expansion)
        if a.metrics:
            with open(a.metrics, "w") as fh:
                fh.write("\t".join(METRIC_COLS) + "\n")
                fh.write("\t".join(str(metrics[c]) for c in METRIC_COLS) + "\n")
    except (ValueError, OSError) as e:
        print(f"ERROR: dedupe_peptides: {e}", file=sys.stderr)
        return 1
    saved = 100.0 * (1 - len(unique) / len(expansion)) if expansion else 0.0
    print(f"dedupe_peptides: {len(expansion)} enumerated peptides -> {len(unique)} unique "
          f"({saved:.1f}% fewer predictions); " +
          ", ".join(f"{c}={metrics[c]}" for c in METRIC_COLS), file=sys.stderr)
    if not expansion:
        print("WARNING: dedupe_peptides: no peptide is long enough to score; the netMHCpan run "
              "would produce zero rows", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
