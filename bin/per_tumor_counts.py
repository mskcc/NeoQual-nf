#!/usr/bin/env python3
"""Per-tumor neoantigen outputs for patient-level (joint-tree) mode -- Option B.

In patient-level mode generate_input runs on the patient's UNION MAF, so one view's
`neoantigens[]` is the patient's union, not that tumor's count. This post-step gives each
tumor the file it would get in a sample-level run: the same columns, holding only the
neoantigens whose variant that tumor CALLED -- called meaning the variant is a row in that
tumor's own (already FILTER-ed) MAF. A variant filtered in one tumor and called in a later one
counts only where it appears; that gap is accepted (design note §1.4, John 2026-12-16).

Outputs, per view:
  <prefix>.neoantigens.tsv      convertannotjson.py 1.1 columns, filtered rows, nothing appended
  <prefix>.per_tumor_counts.tsv one row: the six union/called/private counts
  <prefix>.tree_nodes.tsv       sample_id tree_idx clone_id parent X x TMB neoantigen_load NA_Mut
                                F_I F_P, then neoantigen_load_called NA_Mut_called APPENDED LAST

`neoantigen_load` and `NA_Mut` keep their name, position and clone-intrinsic meaning: they are
properties of the clone and are identical across a patient's views. Only the appended `_called`
columns are per tumor. Nothing here feeds back into TMB/F_I/F_P.

Two id spellings, both built per tumor and each matched against its own field (1.6.1 keeps the
`chrom_pos_dict` KEY, which `neoantigens[].mutation_id` carries, and its `["id"]`, which
`mutations[].id` and `clone_mutations` carry; for DEL they differ by one -- the off-by-one fixed
upstream in 1.6.2 by a3f0c93):

  mutation_ids    SNP/DNP/TNP {chrom}_{start}_{ref}_{alt} | INS {chrom}_{start}_I_{alt}
                  | DEL {chrom}_{start}_{ref}_D
  neoantigen_keys the same, except DEL {chrom}_{start-1}_{ref}_D

It RAISES, never reports a plausible 0, on: a header-only MAF, a tumor key absent from the
supplied MAFs, a neoantigen whose mutation id is in no tumor's MAF, a TSV id that is not
resolvable, and duplicate ids. stdlib only (container neoantigen-utils-base:1.6.1).
"""
import argparse
import json
import sys

# generate_input.py only emits mutations of these types (1.6.1 lines 267-431).
ALLOWED_VARIANT_TYPES = ("SNP", "DNP", "TNP", "DEL", "INS")
REQUIRED_MAF_COLUMNS = ("Chromosome", "Start_Position", "Reference_Allele", "Tumor_Seq_Allele2",
                        "Variant_Type")
# convertannotjson.py 1.1 writes this header but only values for the first 14 fields, so every
# data row has one field fewer than the header. Mirrored exactly, quirk included.
NEOANTIGEN_TSV_COLUMNS = [
    "id", "mutation_id", "Gene", "HLA_gene_id", "sequence", "WT_sequence", "mutated_position",
    "Kd", "KdWT", "R", "logC", "logA", "quality", "NMD", "git_branch",
]
COUNT_COLUMNS = [
    "view", "tumor", "n_variants_union", "n_variants_called_in_tumor",
    "n_variants_private_to_tumor", "n_neoantigens_union", "n_neoantigens_called_in_tumor",
    "n_mut_with_neoantigen_called_in_tumor",
]
TREE_NODE_COLUMNS = [
    "sample_id", "tree_idx", "clone_id", "parent", "X", "x", "TMB", "neoantigen_load", "NA_Mut",
    "F_I", "F_P", "neoantigen_load_called", "NA_Mut_called",
]
PRESENCE_FIXED_COLUMNS = ["id", "mutation_id", "Gene", "HLA_gene_id", "sequence"]


# --- MAF -> the two id sets ---------------------------------------------------------------------

def _read_maf(path):
    """MAF rows as dicts, skipping only the LEADING `#` comment lines (as generate_input does)."""
    with open(path) as fh:
        lines = [ln.rstrip("\r\n") for ln in fh]
    while lines and (lines[0].startswith("#") or not lines[0].strip()):
        lines.pop(0)
    if not lines:
        raise ValueError(f"MAF {path}: no header line")
    header = lines[0].split("\t")
    missing = [c for c in REQUIRED_MAF_COLUMNS if c not in header]
    if missing:
        raise ValueError(f"MAF {path}: missing required columns {missing}")
    rows = []
    for i, line in enumerate(lines[1:]):
        if not line.strip():
            continue
        values = line.split("\t")
        if len(values) != len(header):
            raise ValueError(
                f"MAF {path} data row {i}: {len(values)} fields, header has {len(header)}"
            )
        rows.append(dict(zip(header, values)))
    if not rows:
        raise ValueError(f"MAF {path}: no data rows (header only) -- refusing to report 0 called")
    return rows


def _clean(value):
    """A MAF cell, with the literal `""` some exports write treated as empty."""
    value = (value or "").strip()
    return "" if value == '""' else value


def called_ids(maf_path):
    """Return {'mutation_ids': set, 'neoantigen_keys': set} for one tumor's own MAF.

    Both spellings of every variant generate_input would emit. Raises on a header-only MAF, a
    missing required column, an unparseable position and a duplicated variant (a duplicate would
    make generate_input emit the mutation twice, so it is an input error, not something to
    silently collapse).
    """
    mutation_ids, neoantigen_keys, seen = set(), set(), {}
    for i, row in enumerate(_read_maf(maf_path)):
        variant_type = _clean(row["Variant_Type"])
        if variant_type not in ALLOWED_VARIANT_TYPES:
            continue
        chrom = _clean(row["Chromosome"])
        start_raw = _clean(row["Start_Position"])
        try:
            start = int(float(start_raw))
        except ValueError:
            raise ValueError(
                f"MAF {maf_path} data row {i}: unparseable Start_Position {start_raw!r}"
            ) from None
        ref, alt = _clean(row["Reference_Allele"]), _clean(row["Tumor_Seq_Allele2"])
        if variant_type == "DEL":
            mutation_id = f"{chrom}_{start}_{ref}_D"
            neoantigen_key = f"{chrom}_{start - 1}_{ref}_D"
        elif variant_type == "INS":
            mutation_id = neoantigen_key = f"{chrom}_{start}_I_{alt}"
        else:
            mutation_id = neoantigen_key = f"{chrom}_{start}_{ref}_{alt}"
        if mutation_id in seen:
            raise ValueError(
                f"MAF {maf_path}: duplicate variant {mutation_id} (rows {seen[mutation_id]} "
                f"and {i})"
            )
        seen[mutation_id] = i
        mutation_ids.add(mutation_id)
        neoantigen_keys.add(neoantigen_key)
    if not mutation_ids:
        raise ValueError(
            f"MAF {maf_path}: no rows of type {'/'.join(ALLOWED_VARIANT_TYPES)} -- refusing to "
            "report 0 called"
        )
    return {"mutation_ids": mutation_ids, "neoantigen_keys": neoantigen_keys}


def called_by_tumor_from_specs(specs):
    """`['t1=a.maf', 't2=b.maf']` -> {'t1': called_ids(a.maf), ...}. Raises on a repeated key."""
    out = {}
    for spec in specs:
        if "=" not in spec:
            raise ValueError(f"--all-tumors-mafs entry {spec!r} is not <tumor>=<path>")
        tumor, path = spec.split("=", 1)
        if tumor in out:
            raise ValueError(f"tumor {tumor} given more than once in --all-tumors-mafs")
        out[tumor] = called_ids(path)
    if not out:
        raise ValueError("--all-tumors-mafs is empty")
    return out


def _require_tumor(tumor, called_by_tumor):
    if tumor not in called_by_tumor:
        raise ValueError(
            f"tumor {tumor!r} is not among the supplied tumors "
            f"({', '.join(sorted(called_by_tumor))}) -- refusing to report 0 called"
        )
    return called_by_tumor[tumor]


# --- the neoantigen TSV ---------------------------------------------------------------------------

def read_neoantigens_tsv(path):
    """Return (header, rows). Rows are dicts over the header's first len(row) columns.

    convertannotjson writes one field fewer than its header (no `git_branch` value), so rows are
    zipped against the header prefix rather than required to match its width.
    """
    with open(path) as fh:
        lines = [ln.rstrip("\r\n") for ln in fh if ln.strip()]
    if not lines:
        raise ValueError(f"neoantigen TSV {path} is empty (not even a header)")
    header = lines[0].split("\t")
    if "id" not in header or "mutation_id" not in header:
        raise ValueError(f"neoantigen TSV {path}: header lacks id/mutation_id: {header}")
    rows, seen = [], {}
    for i, line in enumerate(lines[1:]):
        values = line.split("\t")
        if len(values) not in (len(header), len(header) - 1):
            raise ValueError(
                f"neoantigen TSV {path} row {i}: {len(values)} fields, header has {len(header)}"
            )
        row = dict(zip(header, values))
        neo_id = row.get("id", "")
        if not neo_id:
            raise ValueError(f"neoantigen TSV {path} row {i}: empty id")
        if neo_id in seen:
            raise ValueError(
                f"neoantigen TSV {path}: duplicate id {neo_id} (rows {seen[neo_id]} and {i})"
            )
        seen[neo_id] = i
        rows.append(row)
    return header, rows


def write_neoantigens_tsv(path, header, rows):
    """Write in convertannotjson's shape: its header, rows one field shorter, no trailing newline."""
    out = ["\t".join(header)]
    fields = header[:-1] if header[-1] == "git_branch" else header
    for row in rows:
        out.append("\t".join(str(row.get(f, "")) for f in fields))
    with open(path, "w") as fh:
        fh.write("\n".join(out))


def check_resolvable(tsv_in, called_by_tumor):
    """Every TSV row's mutation_id must be called by at least one of the patient's tumors."""
    _, rows = read_neoantigens_tsv(tsv_in)
    known = set()
    for called in called_by_tumor.values():
        known |= called["neoantigen_keys"]
    orphans = sorted({r["mutation_id"] for r in rows if r["mutation_id"] not in known})
    if orphans:
        raise ValueError(
            f"{len(orphans)} neoantigen mutation id(s) are in no tumor's MAF, so the union lost a "
            f"variant or the MAFs are not the ones it was built from: {orphans[:5]}"
        )
    return rows


def filter_neoantigens_tsv(tsv_in, called, out):
    """Write the Option B per-tumor file: the same columns, only this tumor's called rows."""
    header, rows = read_neoantigens_tsv(tsv_in)
    keep = [r for r in rows if r["mutation_id"] in called["neoantigen_keys"]]
    write_neoantigens_tsv(out, header, keep)
    return {"n_in": len(rows), "n_out": len(keep)}


def presence_matrix(tsvs_by_tumor_or_union_tsv, called_by_tumor):
    """One row per neoantigen of the patient, a TRUE/FALSE column per tumor, and n_tumors.

    Accepts the union TSV (a path) or a {tumor: per-tumor TSV path} mapping, in which case the
    union is their id union and every tumor's rows must agree on the fixed columns.
    """
    tumors = sorted(called_by_tumor)
    if isinstance(tsvs_by_tumor_or_union_tsv, dict):
        unknown = sorted(set(tsvs_by_tumor_or_union_tsv) - set(called_by_tumor))
        if unknown:
            raise ValueError(f"TSV given for tumor(s) not among the supplied tumors: {unknown}")
        merged = {}
        for tumor in sorted(tsvs_by_tumor_or_union_tsv):
            for row in read_neoantigens_tsv(tsvs_by_tumor_or_union_tsv[tumor])[1]:
                fixed = {k: row.get(k, "") for k in PRESENCE_FIXED_COLUMNS}
                if row["id"] in merged and merged[row["id"]] != fixed:
                    raise ValueError(
                        f"neoantigen {row['id']} differs between tumors' TSVs: "
                        f"{merged[row['id']]} vs {fixed}"
                    )
                merged[row["id"]] = fixed
        rows = [merged[i] for i in sorted(merged)]
    else:
        rows = [
            {k: r.get(k, "") for k in PRESENCE_FIXED_COLUMNS}
            for r in check_resolvable(tsvs_by_tumor_or_union_tsv, called_by_tumor)
        ]

    out = []
    for row in rows:
        flags = {
            t: "TRUE" if row["mutation_id"] in called_by_tumor[t]["neoantigen_keys"] else "FALSE"
            for t in tumors
        }
        n_tumors = sum(1 for t in tumors if flags[t] == "TRUE")
        if n_tumors == 0:
            raise ValueError(
                f"neoantigen {row['id']} ({row['mutation_id']}) is called in no tumor -- the "
                "union holds a variant no tumor's MAF has"
            )
        entry = dict(row)
        entry.update(flags)
        entry["n_tumors"] = n_tumors
        out.append(entry)
    return out


# --- counts ---------------------------------------------------------------------------------------

def _load_json(path):
    with open(path) as fh:
        return json.load(fh)


def per_tumor_counts(tumor, called_by_tumor, input_json, neoantigens_tsv, view=""):
    """The six per-(view, tumor) counts. `input_json` is the view's *_input.json or its dict."""
    called = _require_tumor(tumor, called_by_tumor)
    data = input_json if isinstance(input_json, dict) else _load_json(input_json)
    mutations = data.get("mutations")
    if not mutations:
        raise ValueError(f"{input_json}: mutations[] is missing or empty")
    rows = check_resolvable(neoantigens_tsv, called_by_tumor)

    others = set()
    for other, other_called in called_by_tumor.items():
        if other != tumor:
            others |= other_called["mutation_ids"]
    union_ids = {m["id"] for m in mutations}
    absent = sorted(called["mutation_ids"] - union_ids)
    if absent:
        raise ValueError(
            f"{len(absent)} variant(s) of tumor {tumor} are absent from the view's mutations[], "
            f"so the union MAF lost them: {absent[:5]}"
        )

    called_mutations = [m for m in mutations if m["id"] in called["mutation_ids"]]
    if not called_mutations:
        raise ValueError(
            f"tumor {tumor}: none of its {len(called['mutation_ids'])} variants matched the "
            "view's mutations[] -- refusing to report 0 called"
        )
    called_rows = [r for r in rows if r["mutation_id"] in called["neoantigen_keys"]]
    return {
        "view": view,
        "tumor": tumor,
        "n_variants_union": len(mutations),
        "n_variants_called_in_tumor": len(called_mutations),
        "n_variants_private_to_tumor": sum(
            1 for m in called_mutations if m["id"] not in others
        ),
        "n_neoantigens_union": len(rows),
        "n_neoantigens_called_in_tumor": len(called_rows),
        "n_mut_with_neoantigen_called_in_tumor": len({r["mutation_id"] for r in called_rows}),
    }


# --- tree nodes -------------------------------------------------------------------------------------

def _walk(topology, parent=-1):
    """(node, parent clone id) for every node, root first."""
    stack = [(topology, parent)]
    while stack:
        node, par = stack.pop()
        yield node, par
        for child in node.get("children", []):
            stack.append((child, node["clone_id"]))


def _clone_mutations(input_tree):
    """{clone_id: all_mutations} for one *_input.json tree, as compute_fitness builds it."""
    out = {}
    stack = [(input_tree["topology"], [])]
    while stack:
        node, ancestors = stack.pop()
        allm = sorted(set(node.get("clone_mutations", []) + ancestors))
        out[node["clone_id"]] = allm
        for child in node.get("children", []):
            stack.append((child, allm))
    return out


def tree_nodes_rows(input_json, annotated_json, called, sample_id):
    """(columns, rows) for `<prefix>.tree_nodes.tsv`, one row per (tree, clone).

    `clone_mutations` lives only in the *_input.json (compute_fitness deletes it, along with
    `all_mutations` and the per-clone neoantigen id list); the per-neoantigen `quality` and
    `is_eligible_fitness` live only in the annotated JSON. Both files of the SAME view are
    required, and the reconstruction is checked against the annotated JSON's own
    `neoantigen_load`/`NA_Mut` -- a mismatch means the two files are not one view's pair.

    `mut2neo` is keyed on the RAW `neoantigens[].mutation_id`, exactly as compute_fitness:370
    keys it, so the `_called` columns are the per-tumor restriction of the same quantity (and
    inherit 1.6.1's DEL off-by-one rather than silently diverging from `neoantigen_load`).
    """
    data = input_json if isinstance(input_json, dict) else _load_json(input_json)
    annotated = annotated_json if isinstance(annotated_json, dict) else _load_json(annotated_json)
    if len(data["sample_trees"]) != len(annotated["sample_trees"]):
        raise ValueError(
            f"{input_json} has {len(data['sample_trees'])} trees but {annotated_json} has "
            f"{len(annotated['sample_trees'])}: not the same view"
        )

    mut2neo, mut2neo_called = {}, {}
    for neo in annotated.get("neoantigens", []):
        if "is_eligible_fitness" not in neo:
            raise ValueError(
                f"{annotated_json}: neoantigen {neo.get('id')} has no is_eligible_fitness -- this "
                "is not a compute_fitness output"
            )
        if not neo["is_eligible_fitness"]:
            continue
        mut2neo.setdefault(neo["mutation_id"], []).append(neo["id"])
        if neo["mutation_id"] in called["neoantigen_keys"]:
            mut2neo_called.setdefault(neo["mutation_id"], []).append(neo["id"])

    rows = []
    for tree_idx, (in_tree, ann_tree) in enumerate(
        zip(data["sample_trees"], annotated["sample_trees"]), start=1
    ):
        all_mutations = _clone_mutations(in_tree)
        for node, parent in _walk(ann_tree["topology"]):
            clone_id = node["clone_id"]
            if clone_id not in all_mutations:
                raise ValueError(
                    f"tree {tree_idx}: clone {clone_id} is in the annotated JSON but not in "
                    f"{input_json}: not the same view"
                )
            allm = all_mutations[clone_id]
            load = sum(len(mut2neo.get(mid, ())) for mid in allm)
            if load != node["neoantigen_load"]:
                raise ValueError(
                    f"tree {tree_idx}, clone {clone_id}: reconstructed neoantigen_load {load} != "
                    f"the annotated JSON's {node['neoantigen_load']} -- the *_input.json and the "
                    "annotated JSON are not one view's pair"
                )
            na_mut = sum(1 for mid in allm if mut2neo.get(mid))
            if na_mut != node["NA_Mut"]:
                raise ValueError(
                    f"tree {tree_idx}, clone {clone_id}: reconstructed NA_Mut {na_mut} != the "
                    f"annotated JSON's {node['NA_Mut']}"
                )
            rows.append({
                "sample_id": sample_id,
                "tree_idx": tree_idx,
                "clone_id": clone_id,
                "parent": parent,
                "X": node.get("X"),
                "x": node.get("x"),
                "TMB": node.get("TMB"),
                "neoantigen_load": node.get("neoantigen_load"),
                "NA_Mut": node.get("NA_Mut"),
                "F_I": node.get("F_I"),
                "F_P": node.get("F_P"),
                "neoantigen_load_called": sum(
                    len(mut2neo_called.get(mid, ())) for mid in allm
                ),
                "NA_Mut_called": sum(1 for mid in allm if mut2neo_called.get(mid)),
            })
    rows.sort(key=lambda r: (r["tree_idx"], r["clone_id"]))
    return TREE_NODE_COLUMNS, rows


# --- writers / CLI ------------------------------------------------------------------------------------

def write_table(path, columns, rows):
    with open(path, "w") as fh:
        fh.write("\t".join(columns) + "\n")
        for row in rows:
            fh.write("\t".join("" if row.get(c) is None else str(row[c]) for c in columns) + "\n")


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--tumor", required=True, help="the tumor this view is counted for")
    parser.add_argument("--maf", required=True, help="that tumor's own MAF")
    parser.add_argument("--all-tumors-mafs", nargs="+", required=True, metavar="TUMOR=PATH",
                        help="every tumor of the patient, as <tumor>=<path>")
    parser.add_argument("--neoantigens-tsv", required=True,
                        help="the view's union neoantigens TSV (convertannotjson output)")
    parser.add_argument("--input-json", required=True,
                        help="the view's *_input.json (holds clone_mutations)")
    parser.add_argument("--annotated-json", required=True,
                        help="the view's *_annotated.json (holds quality/is_eligible_fitness)")
    parser.add_argument("--out-prefix", required=True)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    called_by_tumor = called_by_tumor_from_specs(args.all_tumors_mafs)
    own = called_ids(args.maf)
    declared = _require_tumor(args.tumor, called_by_tumor)
    if own != declared:
        raise ValueError(
            f"--maf disagrees with the --all-tumors-mafs entry for {args.tumor}: "
            f"{len(own['mutation_ids'])} vs {len(declared['mutation_ids'])} variants"
        )

    view = args.out_prefix.rsplit("/", 1)[-1]
    filter_neoantigens_tsv(args.neoantigens_tsv, own, f"{args.out_prefix}.neoantigens.tsv")
    counts = per_tumor_counts(args.tumor, called_by_tumor, args.input_json,
                              args.neoantigens_tsv, view=view)
    write_table(f"{args.out_prefix}.per_tumor_counts.tsv", COUNT_COLUMNS, [counts])
    columns, rows = tree_nodes_rows(args.input_json, args.annotated_json, own, args.tumor)
    write_table(f"{args.out_prefix}.tree_nodes.tsv", columns, rows)
    print(json.dumps(counts, indent=1))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except ValueError as exc:
        sys.stderr.write(f"per_tumor_counts.py: {exc}\n")
        sys.exit(2)
