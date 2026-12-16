#!/usr/bin/env python3
"""Rename generateMutFasta peptide FASTA headers to collision-safe ids (option B).

Each record's legacy header (``<identifier_key>_M`` / ``_W``, see
docs/superpowers/notes/2026-12-16-netmhc-id-encoding.md) becomes ``V<idx36>_<M|W>``, where idx
is the 1-based record ordinal, zero-padded base36 (6 chars; 9 chars in all, under netMHCpan's
15-char limit). MUT and WT FASTAs from one generateMutFasta call are written in lockstep, so
record k of each gets the same idx.

The legacy header carries only (chromosome, 3-letter position hash, class letter, first 3 bases
of the allele), so the variant behind a record is NOT recoverable from the FASTA. The MAF that
generateMutFasta read is therefore a required input: every MAF row is encoded with the same
``makeID`` rule and joined to the records on the legacy key. A collision is a legacy id that
appears in the FASTA and is produced by more than one distinct (Chromosome, Start_Position,
Reference_Allele, Tumor_Seq_Allele2) in the MAF, or whose records carry different sequences.

Outputs: renamed FASTA, sidecar TSV (one row per record) and collision report TSV (one row per
colliding legacy id; header only when clean). stdlib only.
"""
import argparse
import os
import re
import sys
from collections import OrderedDict

ALPHABET = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
B36 = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
IDX_WIDTH = 6
CLASS_LETTER = {
    "missense_mutation": "M", "nonsense_mutation": "X", "silent_mutation": "S", "silent": "S",
    "frame_shift_ins": "Fi", "frame_shift_del": "Fd", "in_frame_ins": "If",
    "in_frame_del": "Id", "splice_site": "Sp",
}
REQUIRED_MAF = ["Chromosome", "Start_Position", "Reference_Allele", "Tumor_Seq_Allele2",
                "Variant_Classification"]
VARIANT_COLS = [
    ("chromosome", "Chromosome"), ("start_position", "Start_Position"),
    ("reference_allele", "Reference_Allele"), ("tumor_seq_allele2", "Tumor_Seq_Allele2"),
    ("variant_classification", "Variant_Classification"), ("variant_type", "Variant_Type"),
    ("hugo_symbol", "Hugo_Symbol"), ("transcript_id", "Transcript_ID"),
    ("hgvsp_short", "HGVSp_Short"),
]
SIDECAR_COLS = (["new_id", "legacy_id", "wt_or_mut", "window_len", "record_index",
                 "variant_match", "collision", "mutation_key"]
                + [c for c, _ in VARIANT_COLS] + ["maf_row_index"])
COLLISION_COLS = ["legacy_id", "reason", "n_variants", "n_records", "new_ids", "mutation_keys",
                  "hugo_symbols", "maf_row_indices"]


def _enc2(two_digits):
    v = int(two_digits)
    return ALPHABET[v] if v < 26 else ALPHABET[v // 4]


def legacy_key(row):
    """generateMutFasta ``identifier_key`` (= generate_input ``makeID`` without ``_M``), 1.6.1."""
    pos = str(row["Start_Position"])
    middle = ALPHABET[sum(int(d) for d in pos[2:-2]) % 26]
    ref, alt = row["Reference_Allele"], row["Tumor_Seq_Allele2"]
    allele = ref[0:3] if alt == "-" else alt[0:3]
    letter = CLASS_LETTER.get(row["Variant_Classification"].lower(), "SY")
    return str(row["Chromosome"]) + _enc2(pos[0:2]) + middle + _enc2(pos[-2:]) + "_" + letter + allele


def mutation_key(row):
    """generate_input's canonical ``mutations[].id`` (INS/DEL spellings as in 1.6.1)."""
    c, p = row["Chromosome"], row["Start_Position"]
    ref, alt, vt = row["Reference_Allele"], row["Tumor_Seq_Allele2"], row.get("Variant_Type", "")
    if vt == "DEL":
        return f"{c}_{p}_{ref}_D"
    if vt == "INS":
        return f"{c}_{p}_I_{alt}"
    return f"{c}_{p}_{ref}_{alt}"


def variant_of(row):
    return (row["Chromosome"], row["Start_Position"], row["Reference_Allele"],
            row["Tumor_Seq_Allele2"])


def new_id(idx, suffix):
    if not 0 <= idx < 36 ** IDX_WIDTH:
        raise ValueError(f"record index {idx} exceeds the {IDX_WIDTH}-char base36 capacity")
    digits = ""
    for _ in range(IDX_WIDTH):
        idx, r = divmod(idx, 36)
        digits = B36[r] + digits
    return f"V{digits}_{suffix}"


def read_maf(path):
    with open(path) as fh:
        lines = [ln.rstrip("\r\n") for ln in fh if not ln.startswith("#")]
    lines = [ln for ln in lines if ln]
    if not lines:
        raise ValueError(f"MAF {path} has no header line")
    head = lines[0].split("\t")
    missing = [c for c in REQUIRED_MAF if c not in head]
    if missing:
        raise ValueError(f"MAF {path} lacks required columns: {missing}")
    rows = []
    for i, ln in enumerate(lines[1:]):
        vals = ln.split("\t")
        if len(vals) != len(head):
            raise ValueError(f"MAF {path} data row {i}: {len(vals)} fields, header has {len(head)}")
        row = dict(zip(head, vals))
        row["_index"] = i
        rows.append(row)
    return rows


def read_fasta(path):
    records = []
    with open(path) as fh:
        for ln in fh:
            ln = ln.strip()
            if ln.startswith(">"):
                records.append([ln[1:], ""])
            elif ln:
                if not records:
                    raise ValueError(f"FASTA {path}: sequence before the first header")
                records[-1][1] += ln
    return [tuple(r) for r in records]


def check_headers(records):
    """Return the shared suffix (M or W); refuse anything generateMutFasta's primary FASTAs never hold."""
    bare = [h for h, _ in records if re.fullmatch(r"\d+", h)]
    if bare:
        raise ValueError(f"{len(bare)} bare-integer headers (multi-transcript surrogates, e.g. "
                         f">{bare[0]}): *.altMUT.fa/*.altWT.fa are not supported here")
    bad = [h for h, _ in records if not re.fullmatch(r"\S+_[MW]", h)]
    if bad:
        raise ValueError(f"{len(bad)} headers are not legacy <key>_M/<key>_W names: {bad[:5]}")
    suffixes = {h[-1] for h, _ in records}
    if len(suffixes) > 1:
        raise ValueError("FASTA mixes _M and _W records; rename the MUT and WT FASTAs separately")
    return suffixes.pop() if suffixes else "M"


def _variant_fields(row):
    out = {c: row.get(src, "") for c, src in VARIANT_COLS}
    if not out["transcript_id"]:
        out["transcript_id"] = row.get("Feature", "")
    out["mutation_key"] = mutation_key(row)
    return out


def _assign(key, rec_idx, records, rows):
    """Sidecar variant fields per record of one legacy key, plus a collision row or None."""
    variants = list(OrderedDict.fromkeys(variant_of(r) for r in rows))
    if len(rec_idx) > len(rows):
        raise ValueError(f"legacy id {key}: {len(rec_idx)} FASTA records but only {len(rows)} "
                         "MAF rows; the FASTA was not produced from this MAF")
    if len(rec_idx) == len(rows):  # generateMutFasta writes in MAF order: exact pairing
        fields = [dict(_variant_fields(r), variant_match="positional",
                       maf_row_index=str(r["_index"])) for r in rows]
    else:
        cand = ",".join(str(r["_index"]) for r in rows)
        base = _variant_fields(rows[0]) if len(variants) == 1 else {}
        match = "unique_key" if len(variants) == 1 else "ambiguous"
        fields = [dict(base, variant_match=match, maf_row_index=cand) for _ in rec_idx]
    seqs = {records[i][1] for i in rec_idx}
    reason = ("distinct_variants" if len(variants) > 1
              else "distinct_sequences" if len(seqs) > 1 else None)
    return fields, reason, rows


def _write_tsv(path, cols, dict_rows):
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in dict_rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")


def _collision_row(key, reason, rows, ids):
    seen = OrderedDict()
    for r in rows:
        seen.setdefault(variant_of(r), r)
    return {"legacy_id": key, "reason": reason, "n_variants": len(seen), "n_records": len(ids),
            "new_ids": ",".join(ids),
            "mutation_keys": ",".join(mutation_key(r) for r in seen.values()),
            "hugo_symbols": ",".join(r.get("Hugo_Symbol", "") for r in seen.values()),
            "maf_row_indices": ",".join(str(r["_index"]) for r in rows)}


def refuse_overwrite(inputs, outputs):
    """Staged inputs are symlinks: never write an output through one onto its source."""
    for dst in outputs:
        for src in inputs:
            if os.path.exists(dst) and os.path.samefile(src, dst):
                raise ValueError(f"refusing to overwrite input {src} via output path {dst}")


def rename_fasta(fasta_in, fasta_out, sidecar_out, *, maf, collisions_out):
    """Write the renamed FASTA, sidecar and collision report; return counts."""
    refuse_overwrite([fasta_in, maf], [fasta_out, sidecar_out, collisions_out])
    records = read_fasta(fasta_in)
    suffix = check_headers(records)
    by_key = OrderedDict()
    for row in read_maf(maf):
        by_key.setdefault(legacy_key(row), []).append(row)
    rec_by_key = OrderedDict()
    for i, (h, _) in enumerate(records):
        rec_by_key.setdefault(h[:-2], []).append(i)
    absent = [k for k in rec_by_key if k not in by_key]
    if absent:
        raise ValueError(f"{len(absent)} FASTA legacy ids not produced by any MAF row: {absent[:5]}")

    ids = [new_id(i + 1, suffix) for i in range(len(records))]
    side, collisions = [None] * len(records), []
    for key, rec_idx in rec_by_key.items():
        fields, reason, rows = _assign(key, rec_idx, records, by_key[key])
        for i, f in zip(rec_idx, fields):
            h, seq = records[i]
            side[i] = dict(f, new_id=ids[i], legacy_id=h, wt_or_mut=suffix, window_len=len(seq),
                           record_index=i, collision=str(reason is not None))
        if reason:
            collisions.append(_collision_row(key + "_" + suffix, reason, by_key[key],
                                             [ids[i] for i in rec_idx]))

    with open(fasta_out, "w") as fh:
        fh.writelines(f">{ids[i]}\n{seq}\n" for i, (_, seq) in enumerate(records))
    _write_tsv(sidecar_out, SIDECAR_COLS, side)
    _write_tsv(collisions_out, COLLISION_COLS, collisions)
    return {"n_records": len(records), "n_legacy_ids": len(rec_by_key),
            "n_collisions": len(collisions),
            "n_collision_records": sum(c["n_records"] for c in collisions),
            "collision_ids": [c["legacy_id"] for c in collisions]}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--fasta", required=True, help="generateMutFasta *.MUT/WT.sequences.fa")
    ap.add_argument("--maf", required=True, help="the MAF generateMutFasta was run on")
    ap.add_argument("--out-fasta", required=True)
    ap.add_argument("--sidecar", required=True)
    ap.add_argument("--collisions", required=True)
    ap.add_argument("--fail-on-collision", action="store_true",
                    help="exit 1 when any legacy id is shared by distinct variants")
    a = ap.parse_args(argv)
    try:
        s = rename_fasta(a.fasta, a.out_fasta, a.sidecar, maf=a.maf, collisions_out=a.collisions)
    except ValueError as e:
        print(f"ERROR: rename_peptide_ids: {e}", file=sys.stderr)
        return 2
    print(f"rename_peptide_ids: {s['n_records']} records, {s['n_legacy_ids']} legacy ids, "
          f"{s['n_collisions']} colliding legacy ids ({s['n_collision_records']} records)",
          file=sys.stderr)
    if s["n_records"] == 0:
        print("WARNING: rename_peptide_ids: FASTA has 0 records", file=sys.stderr)
    if s["n_collisions"] and a.fail_on_collision:
        print(f"ERROR: {s['n_collisions']} colliding legacy ids ({s['n_collision_records']} "
              f"FASTA records), see {a.collisions}: {', '.join(s['collision_ids'][:20])}",
              file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
