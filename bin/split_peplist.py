#!/usr/bin/env python3
"""Split a netMHCpan PEPTIDE LIST into chunks by line count. stdlib only.

Input is ``unique.pep`` from bin/dedupe_peptides.py (one peptide per line, sorted, deduplicated);
netMHCpan reads it with ``-p -inptype 1``. Unlike FASTA mode there is no block structure: every
line is an independent prediction, so a chunk is simply ``--chunk-size`` lines, and the merge of the
chunk outputs is a row-set operation (bin/expand_netmhc.py re-sorts into the FASTA-mode layout
anyway). The manifest has exactly bin/split_peptides.py's columns
(``chunk_index, file, n_records, n_peptides``, with ``n_records == n_peptides`` here), so
bin/merge_netmhc_tsv.py merges peptide-list chunks unchanged: its closed form
``rows(chunk, allele) == n_peptides(chunk)`` is what peptide-list mode produces exactly.

Real-binary behaviour this respects (N4b Step 1 probe, recorded in
docs/superpowers/notes/2026-12-16-netmhc-scatter-evidence.md):

* blank lines are SKIPPED by the binary, so they are dropped here and counted
  (``n_blank_lines``); counting them would break the merge's closed form;
* a DUPLICATE line is scored twice and bin/expand_netmhc.py then refuses the results, so a
  duplicate is a loud error here, at the cheap end of the pipeline;
* ``-l`` is IGNORED in peptide-list mode (an 8-, 11- or 12-mer in the list is scored), so the list
  must already hold exactly the k-mers the FASTA run would enumerate: this script never filters by
  length, it only refuses characters that are not residues;
* an empty list exits 0 with no data rows, and the formatted TSV is header-only; one empty chunk is
  written for an empty input so the scatter still has a task and the merge still has a manifest row.

Chunk files are ``<prefix>.chunk_<idx>.pep`` with a 0-based index zero-padded to at least 4 digits
(lexical order == numeric order). Concatenating the chunks in index order reproduces the input with
blank lines removed and a trailing newline added.
"""
import argparse
import os
import sys

MANIFEST_COLS = ["chunk_index", "file", "n_records", "n_peptides"]
METRIC_COLS = ["n_peptides", "n_blank_lines", "n_chunks"]
RESIDUES = set("ACDEFGHIKLMNPQRSTVWYX")


def read_peptides(path, metrics=None):
    """Return the peptide lines in file order; blanks dropped and counted, duplicates refused."""
    peptides, blanks, seen, dups = [], 0, set(), []
    with open(path) as fh:
        for n, line in enumerate(fh, start=1):
            pep = line.strip()
            if not pep:
                blanks += 1
                continue
            bad = sorted({c for c in pep if c not in RESIDUES})
            if bad:
                raise ValueError(f"{path} line {n}: {pep!r} is not a peptide of uppercase "
                                 f"residues; unexpected character(s) {bad} (non-standard residues "
                                 f"must already be X, as dedupe_peptides.py writes them)")
            if pep in seen:
                dups.append((n, pep))
            seen.add(pep)
            peptides.append(pep)
    if dups:
        raise ValueError(f"{len(dups)} duplicate peptide line(s) in {path}, e.g. "
                         f"{[f'line {n}: {p}' for n, p in dups[:5]]}; netMHCpan scores a repeated "
                         f"line twice and expand_netmhc.py refuses duplicated result rows")
    if metrics is not None:
        metrics["n_peptides"] = len(peptides)
        metrics["n_blank_lines"] = blanks
    return peptides


def split_peplist(path, prefix, chunk_size, outdir=".", metrics=None):
    """Write chunk .pep files and the manifest into outdir; return the manifest rows (str values)."""
    if chunk_size < 1:
        raise ValueError(f"chunk size must be >= 1, got {chunk_size}")
    if metrics is None:
        metrics = {}
    peptides = read_peptides(path, metrics)
    plan = [peptides[i:i + chunk_size] for i in range(0, len(peptides), chunk_size)] or [[]]
    width = max(4, len(str(len(plan) - 1)))
    src = os.path.realpath(path)
    rows = []
    for idx, members in enumerate(plan):
        name = f"{prefix}.chunk_{idx:0{width}d}.pep"
        out = os.path.join(outdir, name)
        if os.path.realpath(out) == src:
            raise ValueError(f"refusing to overwrite input {out}")
        with open(out, "w") as fh:
            fh.writelines(p + "\n" for p in members)
        rows.append({"chunk_index": str(idx), "file": name, "n_records": str(len(members)),
                     "n_peptides": str(len(members))})
    assert sum(int(r["n_peptides"]) for r in rows) == len(peptides)
    man = os.path.join(outdir, f"{prefix}.chunk_manifest.tsv")
    if os.path.realpath(man) == src:
        raise ValueError(f"refusing to overwrite input {man}")
    with open(man, "w") as fh:
        fh.write("\t".join(MANIFEST_COLS) + "\n")
        fh.writelines("\t".join(r[c] for c in MANIFEST_COLS) + "\n" for r in rows)
    metrics["n_chunks"] = len(rows)
    return rows


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--chunk-size", type=int, required=True, help="peptides (lines) per chunk")
    p.add_argument("--prefix", required=True)
    p.add_argument("--outdir", default=".")
    p.add_argument("--metrics", help="optional TSV of the counted metrics")
    p.add_argument("pep", help="peptide list (unique.pep from dedupe_peptides.py)")
    a = p.parse_args(argv)
    metrics = {}
    try:
        rows = split_peplist(a.pep, a.prefix, a.chunk_size, a.outdir, metrics)
        if a.metrics:
            with open(a.metrics, "w") as fh:
                fh.write("\t".join(METRIC_COLS) + "\n")
                fh.write("\t".join(str(metrics[c]) for c in METRIC_COLS) + "\n")
    except (ValueError, OSError) as e:
        sys.exit(f"ERROR: split_peplist: {e}")
    print(f"split_peplist: chunks={len(rows)} peptides={metrics['n_peptides']} "
          f"blank_lines={metrics['n_blank_lines']} chunk_size={a.chunk_size}", file=sys.stderr)
    if metrics["n_peptides"] == 0:
        print("WARNING: split_peplist: the peptide list is empty; netMHCpan will print no data "
              "row and the formatted TSV will be header-only", file=sys.stderr)


if __name__ == "__main__":
    main()
