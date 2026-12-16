#!/usr/bin/env python3
"""Merge per-chunk formatted netMHCpan TSVs back into the unsplit run's row order. stdlib only.

Input: the FORMATNETMHCPAN TSVs of one (sample, MUT|WT) scatter, each named
``<id>.chunk_<idx>_<rest>`` (the chunk index the split wrote), in ANY order, plus the split's
``chunk_manifest.tsv``. netMHCpan writes allele-outer blocks (alleles in ``-a`` order, then FASTA
records in order), and its per-row numbers depend only on (peptide, allele), so the unsplit order is
restored by: allele order (as every chunk prints it), then chunk index (parsed from the file name,
NEVER the argument/staging order), then each chunk's own row order. Naive concatenation is wrong.

Fails (non-zero exit) when: a staged file is a multi-transcript input (``*.altMUT.fa``,
``*.altWT.fa``, ``*transcript_map.tsv``: unsupported); a file name carries no/several chunk indices;
a chunk index is duplicated, missing from the inputs, or absent from the manifest; headers differ;
a chunk's alleles are not contiguous, not the common allele set, or not in the common order;
any chunk violates the closed form ``rows(chunk, allele) == n_peptides(chunk)`` for every
allele; the manifest has peptides but there are no data rows at all; merged rows != sum of
chunk rows; the output path resolves to an input.
A zero-peptide chunk (manifest n_peptides 0) may be header-only or a 0-byte file; the real
netMHCpan prints no rows for it (exit 0).
The merged file is ``<id><rest>`` (the ``.chunk_<idx>`` token removed), written to ``--outdir``.
"""
import argparse
import os
import re
import sys

CHUNK_RE = re.compile(r"\.chunk_(\d+)")
REFUSED_SUFFIXES = (".altMUT.fa", ".altWT.fa", "transcript_map.tsv")
ALLELE_COLS = ("MHC", "HLA")


def check_refused(paths):
    bad = [os.path.basename(p) for p in paths if os.path.basename(p).endswith(REFUSED_SUFFIXES)]
    if bad:
        raise ValueError(f"multi-transcript inputs are not supported by the netMHC scatter "
                         f"merge (in progress, not wired): {bad}")


def read_manifest(path):
    with open(path) as fh:
        lines = [ln.rstrip("\r\n") for ln in fh if ln.strip()]
    head = lines[0].split("\t") if lines else []
    if "chunk_index" not in head or "n_peptides" not in head:
        raise ValueError(f"manifest {path} lacks chunk_index/n_peptides columns: {head}")
    ci, pi = head.index("chunk_index"), head.index("n_peptides")
    man = {}
    for ln in lines[1:]:
        f = ln.split("\t")
        idx = int(f[ci])
        if idx in man:
            raise ValueError(f"manifest {path}: duplicate chunk index {idx}")
        man[idx] = int(f[pi])
    if not man:
        raise ValueError(f"manifest {path} lists no chunks")
    return man


def chunk_index(path):
    name = os.path.basename(path)
    hits = CHUNK_RE.findall(name)
    if len(hits) != 1:
        raise ValueError(f"cannot parse exactly one chunk index from file name {name!r}")
    return int(hits[0]), CHUNK_RE.sub("", name, count=1)


def read_tsv(path):
    with open(path) as fh:
        lines = [ln.rstrip("\r\n") for ln in fh]
    lines = [ln for ln in lines if ln]
    if not lines:
        raise ValueError(f"{path} is empty (no header)")
    return lines[0], lines[1:]


def allele_blocks(path, header, rows):
    """Return ([allele in order of appearance], {allele: [rows]}); alleles must be contiguous."""
    head = header.split("\t")
    cols = [c for c in ALLELE_COLS if c in head]
    if not cols:
        raise ValueError(f"{path}: no allele column ({'/'.join(ALLELE_COLS)}) in header")
    col = head.index(cols[0])
    order, blocks = [], {}
    for ln in rows:
        a = ln.split("\t")[col]
        if a not in blocks:
            order.append(a)
            blocks[a] = []
        elif order[-1] != a:
            raise ValueError(f"{path}: allele {a} is not contiguous (allele order broken)")
        blocks[a].append(ln)
    return order, blocks


def merge_tsvs(tsv_paths, manifest_path):
    """Return (output_name, merged_lines incl. header)."""
    check_refused(list(tsv_paths) + [manifest_path])
    man = read_manifest(manifest_path)
    by_idx, out_names = {}, set()
    for p in tsv_paths:
        idx, out_name = chunk_index(p)
        if idx in by_idx:
            raise ValueError(f"duplicate chunk index {idx}: {by_idx[idx]} and {p}")
        by_idx[idx] = p
        out_names.add(out_name)
    if len(out_names) != 1:
        raise ValueError(f"chunks belong to different outputs: {sorted(out_names)}")
    missing = sorted(set(man) - set(by_idx))
    extra = sorted(set(by_idx) - set(man))
    if missing:
        raise ValueError(f"missing chunk index(es) {missing} (manifest lists {len(man)})")
    if extra:
        raise ValueError(f"chunk index(es) not in the manifest: {extra}")

    header, chunks, n_in = None, [], 0
    for idx in sorted(by_idx):                      # numeric chunk order, never arrival order
        if man[idx] == 0 and os.path.getsize(by_idx[idx]) == 0:
            chunks.append((idx, [], {}))            # zero-peptide chunk with a headerless output
            continue
        h, rows = read_tsv(by_idx[idx])
        if header is None:
            header = h
        elif h != header:
            raise ValueError(f"header of chunk {idx} differs from the first chunk's header")
        order, blocks = allele_blocks(by_idx[idx], h, rows)
        chunks.append((idx, order, blocks))
        n_in += len(rows)

    if header is None:
        raise ValueError("every chunk output is empty (no header to write)")
    alleles = max((c[1] for c in chunks), key=len)
    if not alleles and sum(man.values()) > 0:
        raise ValueError(f"no data rows in any chunk but the manifest lists "
                         f"{sum(man.values())} peptides")
    for idx, order, blocks in chunks:
        if order and set(order) != set(alleles):
            raise ValueError(f"chunk {idx} allele set {sorted(order)} differs from "
                             f"{sorted(alleles)}")
        if order and order != alleles:
            raise ValueError(f"chunk {idx} allele order {order} differs from {alleles}")
        got = {a: len(blocks.get(a, [])) for a in alleles}
        if any(n != man[idx] for n in got.values()):
            raise ValueError(f"chunk {idx} rows per allele {got} but expected {man[idx]} "
                             f"(manifest n_peptides) for each of {len(alleles)} alleles")

    merged = [header]
    for a in alleles:
        for _, _, blocks in chunks:
            merged.extend(blocks.get(a, []))
    if len(merged) - 1 != n_in:
        raise ValueError(f"merged {len(merged) - 1} rows != {n_in} chunk rows")
    return out_names.pop(), merged


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--manifest", required=True, help="chunk_manifest.tsv from split_peptides.py")
    p.add_argument("--outdir", default=".")
    p.add_argument("tsv", nargs="+")
    a = p.parse_args(argv)
    try:
        name, merged = merge_tsvs(a.tsv, a.manifest)
        out = os.path.join(a.outdir, name)
        for src in a.tsv + [a.manifest]:
            if os.path.exists(out) and os.path.samefile(src, out):
                raise ValueError(f"refusing to overwrite input {src} via output path {out}")
    except ValueError as e:
        sys.exit(f"merge_netmhc_tsv: {e}")
    with open(out, "w") as fh:
        fh.writelines(ln + "\n" for ln in merged)
    print(f"merge_netmhc_tsv: {out} chunks={len(a.tsv)} rows={len(merged) - 1}", file=sys.stderr)


if __name__ == "__main__":
    main()
