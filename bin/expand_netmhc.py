#!/usr/bin/env python3
"""Re-expand a peptide-list netMHCpan run into the FASTA-mode layout generate_input reads. stdlib.

Inverse of bin/dedupe_peptides.py. Input is the FORMATTED TSV of a ``-p -inptype 1`` run (one row
per (allele, peptide), ``pos`` always 1 and ``Identity`` always ``PEPLIST``) plus that run's
``expansion.tsv``; output is a formatted TSV in the layout a plain FASTA-mode run would have
produced: allele outer (in the order the results print the alleles), then records in expansion
order, then that record's peptides sorted by ``score_el`` descending, with ``pos`` and ``Identity``
restored from the expansion. Every other column is copied verbatim from the result row.

In the pipeline this runs AFTER FORMATNETMHCPAN (and after the N3 chunk merge, which also works on
formatted TSVs), so the FASTA-mode banner/``Protein <name>. Allele <hla>.`` footer lines are not
reproduced: format_netmhcpan_output.py drops them, nothing downstream reads them, and inventing
counts for them would be fabrication.

Order caveat (measured, docs/superpowers/notes/2026-12-16-netmhc-id-encoding.md §5.2): netMHCpan
sorts a block by the full-precision score but prints 7 decimals, so rows inside a printed-score tie
group (26 % of rows on the note's fixture) cannot be put back in the binary's order from the text.
Equivalence with a plain run is therefore by VALUES (row set and every column), not by bytes;
``--sort`` is a canonical total order ``(-score_el, pos, peptide)``.

Fails (never drops, never pads): any requested (allele, sequence) missing from the results; any
result row no record asked for; a duplicated (allele, sequence) result row; results that are not a
peptide-list run (Identity != PEPLIST); a header that is not the formatted 16 columns; an output
path that resolves to an input. Asserts the closed form ``rows_out == n_alleles * expansion_rows``.
"""
import argparse
import os
import sys

TSV_COLS = ("pos", "MHC", "peptide", "core", "OF", "Gp", "Gl", "Ip", "Il", "icore", "Identity",
            "score_el", "rank_el", "score_ba", "rank_ba", "affinity")
POS_I, MHC_I, PEP_I, ID_I, EL_I = 0, 1, 2, 10, 11
EXPANSION_COLS = ("new_id", "pos", "k", "seq")
PEPLIST = "PEPLIST"


def read_expansion(path):
    """[(new_id, pos, k, seq)] in file order; raises on a bad header or a length/sequence mismatch."""
    with open(path) as fh:
        lines = [ln.rstrip("\r\n") for ln in fh]
    lines = [ln for ln in lines if ln]
    if not lines:
        raise ValueError(f"expansion {path} is empty")
    head = lines[0].split("\t")
    if head != list(EXPANSION_COLS):
        raise ValueError(f"expansion {path} header is {head}, expected {list(EXPANSION_COLS)}")
    rows = []
    for n, ln in enumerate(lines[1:], start=2):
        f = ln.split("\t")
        if len(f) != 4:
            raise ValueError(f"expansion {path} line {n}: {len(f)} fields, expected 4")
        try:
            pos, k = int(f[1]), int(f[2])
        except ValueError:
            raise ValueError(f"expansion {path} line {n}: pos/k are not integers: {f[1]!r} {f[2]!r}")
        if len(f[3]) != k:
            raise ValueError(f"expansion {path} line {n}: sequence {f[3]} is {len(f[3])} aa but "
                             f"k is {k}")
        rows.append((f[0], pos, k, f[3]))
    if not rows:
        raise ValueError(f"expansion {path} has no data rows")
    return rows


def read_results(path):
    """(allele order, {(allele, peptide): row}) from a peptide-list formatted TSV."""
    with open(path) as fh:
        lines = [ln.rstrip("\r\n") for ln in fh]
    lines = [ln for ln in lines if ln]
    if not lines:
        raise ValueError(f"results {path} is empty (no header)")
    head = lines[0].split("\t")
    if head != list(TSV_COLS):
        raise ValueError(f"results {path} header is {head}, expected the formatted netMHCpan "
                         f"columns {list(TSV_COLS)}")
    alleles, by_key, not_peplist = [], {}, {}
    for n, ln in enumerate(lines[1:], start=2):
        f = ln.split("\t")
        if len(f) != len(TSV_COLS):
            raise ValueError(f"results {path} line {n}: {len(f)} fields, expected {len(TSV_COLS)}")
        if f[ID_I] != PEPLIST:
            not_peplist[f[ID_I]] = not_peplist.get(f[ID_I], 0) + 1
            continue
        key = (f[MHC_I], f[PEP_I])
        if key in by_key:
            raise ValueError(f"results {path} line {n}: duplicate row for allele {key[0]} peptide "
                             f"{key[1]}; the peptide list was not deduplicated")
        if f[MHC_I] not in alleles:
            alleles.append(f[MHC_I])
        by_key[key] = f
    if not_peplist:
        raise ValueError(f"{sum(not_peplist.values())} result rows have Identity != {PEPLIST} "
                         f"({sorted(not_peplist)[:5]}): this is not a peptide-list "
                         f"(-p -inptype 1) run, so there is nothing to expand")
    if not by_key:
        raise ValueError(f"results {path} has no data rows")
    return alleles, by_key


def expand(results_path, expansion_path):
    """Return the expanded rows (list of 16-field lists) in canonical FASTA-mode layout."""
    expansion = read_expansion(expansion_path)
    alleles, by_key = read_results(results_path)
    requested = {pep for _id, _pos, _k, pep in expansion}

    missing = sorted({(a, pep) for a in alleles for pep in requested if (a, pep) not in by_key})
    if missing:
        raise ValueError(f"{len(missing)} (allele, sequence) pairs are missing from the results, "
                         f"e.g. {missing[:5]}")
    unused = sorted(k for k in by_key if k[1] not in requested)
    if unused:
        raise ValueError(f"{len(unused)} result rows have no requesting record, e.g. {unused[:5]}")

    order = {}
    for name, _pos, _k, _pep in expansion:
        order.setdefault(name, len(order))
    out = []
    for allele in alleles:
        blocks = {}
        for name, pos, _k, pep in expansion:
            f = list(by_key[(allele, pep)])
            f[POS_I], f[ID_I] = str(pos), name
            blocks.setdefault(name, []).append(f)
        for name in sorted(blocks, key=lambda n: order[n]):
            out.extend(sorted(blocks[name], key=lambda r: (-float(r[EL_I]), int(r[POS_I]),
                                                           r[PEP_I])))
    want = len(alleles) * len(expansion)
    if len(out) != want:
        raise ValueError(f"expanded row count {len(out)} != the closed form {len(alleles)} alleles "
                         f"x {len(expansion)} expansion rows = {want}")
    return out


def write_tsv(path, rows):
    with open(path, "w") as fh:
        fh.write("\t".join(TSV_COLS) + "\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")


def refuse_overwrite(inputs, outputs):
    for dst in outputs:
        for src in inputs:
            if src and os.path.exists(dst) and os.path.samefile(src, dst):
                raise ValueError(f"refusing to overwrite input {src} via output path {dst}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--results", required=True,
                    help="formatted TSV of the peptide-list run (post FORMATNETMHCPAN/merge)")
    ap.add_argument("--expansion", required=True, help="expansion.tsv from dedupe_peptides.py")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    try:
        refuse_overwrite([a.results, a.expansion], [a.out])
        rows = expand(a.results, a.expansion)
        write_tsv(a.out, rows)
    except (ValueError, OSError) as e:
        print(f"ERROR: expand_netmhc: {e}", file=sys.stderr)
        return 1
    print(f"expand_netmhc: {len(rows)} rows written", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
