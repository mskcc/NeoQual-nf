#!/usr/bin/env python3
"""Split peptide FASTA(s) into netMHCpan chunks by ENUMERATED peptide count. stdlib only.

netMHCpan in FASTA mode (``-l 9,10``) scores every k-mer of every record, so a record of length L
costs ``sum_k max(0, L - k + 1)`` predictions; frameshift windows differ from SNV windows by orders
of magnitude, so chunks are sized by that count, never by record count.

Count check against the real netMHCpan 4.1b (netmhctools:1.1.1; see
docs/superpowers/notes/2026-12-16-netmhc-scatter-evidence.md): rows per allele per record are exactly
``sum_k max(0, L - k + 1)`` with L the raw sequence length. Windows containing ``X``, ``*`` or
other non-standard letters (U, B, Z, J, O) are NOT skipped (netMHCpan prints them with ``X``),
records shorter than 9 give 0 rows ("No peptides derived ... Skipped", exit 0), 9 aa gives 1 and
10 aa gives 3.

Rules: records are taken in input order (inputs concatenated in argument order, as the upstream
NETMHCPAN4 module does with ``cat fasta svfasta``); a chunk is closed before a record would push it
past ``--chunk-size``; a record is never split, and a record larger than the chunk size is its own
chunk; a zero-peptide record (shorter than the shortest length) never opens or closes a chunk, it
rides in the current one, so a zero-peptide chunk exists only when the WHOLE input has zero
peptides (then exactly one chunk is written, as the unsplit run would get one input). Chunk files are
``<prefix>.chunk_<idx>.fa`` with a 0-based index zero-padded to >= 4 digits, so lexical order is
numeric order. Concatenating the chunks in index order reproduces the input records byte for byte
(a missing final newline is added). The manifest ``<prefix>.chunk_manifest.tsv`` has columns
``chunk_index, file, n_records, n_peptides``.
"""
import argparse
import os
import sys

MANIFEST_COLS = ["chunk_index", "file", "n_records", "n_peptides"]


def count_peptides(seq, lengths):
    return sum(max(0, len(seq) - k + 1) for k in lengths)


def read_records(paths):
    """Return [(raw_text, sequence)] for every record of every path, in order."""
    recs = []
    for path in paths:
        with open(path) as fh:
            for n, line in enumerate(fh, start=1):
                if not line.endswith("\n"):
                    line += "\n"
                if line.startswith(">"):
                    recs.append([[line], []])
                elif not recs:
                    if line.strip():
                        raise ValueError(f"{path} line {n}: sequence before the first header")
                else:
                    recs[-1][0].append(line)
                    recs[-1][1].append("".join(line.split()))
    return [("".join(raw), "".join(seq)) for raw, seq in recs]


def plan_chunks(counts, chunk_size):
    """Greedy, order-preserving: list of lists of record positions."""
    chunks, cur, cur_n = [], [], 0
    for i, c in enumerate(counts):
        if cur_n > 0 and c > 0 and cur_n + c > chunk_size:
            chunks.append(cur)
            cur, cur_n = [], 0
        cur.append(i)
        cur_n += c
    if cur or not chunks:
        chunks.append(cur)
    return chunks


def split_fasta(paths, prefix, chunk_size, lengths=(9, 10), outdir="."):
    """Write chunk FASTAs and the manifest into outdir; return the manifest rows (str values)."""
    if chunk_size < 1:
        raise ValueError(f"chunk size must be >= 1, got {chunk_size}")
    recs = read_records(paths)
    counts = [count_peptides(seq, lengths) for _, seq in recs]
    plan = plan_chunks(counts, chunk_size)
    width = max(4, len(str(len(plan) - 1)))
    inputs = [os.path.realpath(p) for p in paths]
    rows = []
    for idx, members in enumerate(plan):
        name = f"{prefix}.chunk_{idx:0{width}d}.fa"
        out = os.path.join(outdir, name)
        if os.path.realpath(out) in inputs:
            raise ValueError(f"refusing to overwrite input {out}")
        with open(out, "w") as fh:
            fh.writelines(recs[i][0] for i in members)
        rows.append({"chunk_index": str(idx), "file": name, "n_records": str(len(members)),
                     "n_peptides": str(sum(counts[i] for i in members))})
    assert sum(int(r["n_records"]) for r in rows) == len(recs)
    assert sum(int(r["n_peptides"]) for r in rows) == sum(counts)
    man = os.path.join(outdir, f"{prefix}.chunk_manifest.tsv")
    with open(man, "w") as fh:
        fh.write("\t".join(MANIFEST_COLS) + "\n")
        fh.writelines("\t".join(r[c] for c in MANIFEST_COLS) + "\n" for r in rows)
    return rows


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--chunk-size", type=int, required=True,
                   help="max enumerated peptides per chunk (a bigger record is its own chunk)")
    p.add_argument("--lengths", default="9,10", help="peptide lengths netMHCpan is run with (-l)")
    p.add_argument("--prefix", required=True)
    p.add_argument("--outdir", default=".")
    p.add_argument("fasta", nargs="+")
    a = p.parse_args(argv)
    lengths = tuple(int(x) for x in a.lengths.split(","))
    try:
        rows = split_fasta(a.fasta, a.prefix, a.chunk_size, lengths, a.outdir)
    except ValueError as e:
        sys.exit(f"split_peptides: {e}")
    print(f"split_peptides: chunks={len(rows)} records={sum(int(r['n_records']) for r in rows)} "
          f"peptides={sum(int(r['n_peptides']) for r in rows)} chunk_size={a.chunk_size}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
