#!/usr/bin/env python3
"""Per-tumor neoantigen outputs for patient-level (joint-tree) mode -- Option B.

In patient-level mode generate_input runs on the patient's UNION MAF, so one view's
`neoantigens[]` is the patient's union, not that tumor's count. This post-step gives each
tumor what it would get in a sample-level run, restricted to what that tumor CALLED -- called
meaning the variant is a row in that tumor's own (already FILTER-ed) MAF. A variant filtered in
one tumor and called in a later one counts only where it appears; that gap is accepted (design
note §1.4, John 2026-12-16).

Outputs, per view (<prefix> = the view id):
  <prefix>_neoantigens.tsv        convertannotjson.py 1.1 columns, filtered rows, nothing appended
  <prefix>.annotated.json         the view's annotated JSON with neoantigens[] and mutations[]
                                  filtered to the tumor; every tree field untouched; per node
                                  `neoantigen_load_called`, `NA_Mut_called` appended. This is what
                                  neoantigen-utils' cbioportal_export reads as `annotated_json`.
  <prefix>.input.json             the view's *_input.json with mutations[], neoantigens[] and each
                                  clone's clone_mutations filtered to the tumor: the exporter's
                                  `tree_json` (it builds mutation->clone rows from it).
  <prefix>.per_tumor_counts.tsv   one row of counts
  <prefix>.clone_called_counts.tsv one row per (tree, clone): tree_rank tree_key score clone_id
                                  neoantigen_load NA_Mut neoantigen_load_called NA_Mut_called.
                                  No frequency columns: X/x come from the annotated JSON (the
                                  exporter recomputes x as exclusive prevalence).

`TMB`, `neoantigen_load`, `NA_Mut`, `F_I`, `F_P`, `X`, `x`, `score`, `Effective_N` are clone- or
patient-level and are never changed. Only `neoantigen_load` and `NA_Mut` get a `_called`
counterpart; TMB has none (a per-tumor missense count is `n_missense_called_in_tumor`).

Two id sets, both built per tumor and each matched against its own field (`mutations[].id` /
`clone_mutations` against `mutation_ids`, `neoantigens[].mutation_id` against `neoantigen_keys`).
With the pinned neoantigen-utils >= 1.6.2 both carry the canonical spelling:

  mutation_ids    SNP/DNP/TNP {chrom}_{start}_{ref}_{alt} | INS {chrom}_{start}_I_{alt}
                  | DEL {chrom}_{start}_{ref}_D
  neoantigen_keys the same

neoantigen-utils 1.6.1 wrote a DEL neoantigen's mutation_id as {chrom}_{start-1}_{ref}_D (its
`chrom_pos_dict` KEY, not its `["id"]`; fixed upstream in 1.6.2 by a3f0c93). Artifacts in that
spelling are not matched: they raise, naming both versions.

Genotyped MAFs (amendment 2026-12-17, Rulings 5-6). A per-sample `<id>.genotyped.maf` holds EVERY
union variant, so membership would make `called` trivially TRUE. When a MAF has a `called` column
it is honoured instead: TRUE rows are called, FALSE rows are not, anything else raises (never a
default). `n_variants_genotyped_support` (last count column) is descriptive only: with
`--min-genotyped-alt N >= 1` and that tumor's `--genotyped-maf`, the union variants this tumor did
NOT call whose genotyped t_alt_count >= N; with N = 0 (default) it is `NA` (not computed, never 0).
It never feeds any other count.

It RAISES, never reports a plausible 0, on: a header-only MAF, a tumor key absent from the
supplied MAFs, a neoantigen whose mutation id is in no tumor's MAF (naming the 1.6.1/1.6.2 DEL
spelling when that is the cause), a TSV that is not the annotated JSON's view, and duplicate ids.
stdlib only (container neoantigen-utils-base:1.6.4).
"""
import argparse
import copy
import json
import sys

from union_maf import CANONICAL, norm_chrom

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
    "n_variants_private_to_tumor", "n_missense_called_in_tumor", "n_neoantigens_union",
    "n_neoantigens_called_in_tumor", "n_neoantigens_eligible_called_in_tumor",
    "n_mut_with_neoantigen_called_in_tumor", "n_mutations_removed", "n_neoantigens_removed",
    "n_variants_genotyped_support",
]
CALLED_VALUES = ("TRUE", "FALSE")
CLONE_COLUMNS = [
    "tree_rank", "tree_key", "score", "clone_id", "neoantigen_load", "NA_Mut",
    "neoantigen_load_called", "NA_Mut_called",
]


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


def variant_ids(row, where="MAF"):
    """(mutation_id, neoantigen_key) of one MAF row, or None for a type generate_input skips."""
    variant_type = _clean(row["Variant_Type"])
    if variant_type not in ALLOWED_VARIANT_TYPES:
        return None
    chrom = _clean(row["Chromosome"])
    start_raw = _clean(row["Start_Position"])
    try:
        start = int(float(start_raw))
    except ValueError:
        raise ValueError(f"{where}: unparseable Start_Position {start_raw!r}") from None
    ref, alt = _clean(row["Reference_Allele"]), _clean(row["Tumor_Seq_Allele2"])
    if variant_type == "DEL":
        return (f"{chrom}_{start}_{ref}_D",) * 2
    if variant_type == "INS":
        return (f"{chrom}_{start}_I_{alt}",) * 2
    return (f"{chrom}_{start}_{ref}_{alt}",) * 2


def _check_called_column(maf_path, rows):
    """Raise when a `called` column holds anything but TRUE/FALSE (naming values and count)."""
    bad = [r["called"] for r in rows if r["called"].strip() not in CALLED_VALUES]
    if bad:
        raise ValueError(
            f"MAF {maf_path}: {len(bad)} row(s) have a 'called' value other than TRUE/FALSE: "
            f"{sorted(set(bad))[:5]}"
        )


def called_ids(maf_path):
    """Return {'mutation_ids': set, 'neoantigen_keys': set} for one tumor's own MAF.

    A `called` column, when present, decides membership (genotyped MAFs hold every union row).
    Raises on a header-only MAF, a missing required column, an unparseable position, a
    duplicated variant (generate_input would emit it twice, so it is an input error) and a
    `called` value other than TRUE/FALSE.
    """
    rows = _read_maf(maf_path)
    if "called" in rows[0]:
        _check_called_column(maf_path, rows)
    mutation_ids, neoantigen_keys, seen = set(), set(), {}
    for i, row in enumerate(rows):
        if "called" in row and row["called"].strip() == "FALSE":
            continue
        ids = variant_ids(row, f"MAF {maf_path} data row {i}")
        if ids is None:
            continue
        mutation_id, neoantigen_key = ids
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


def genotyped_support(genotyped_maf, tumor, called, union_ids, min_alt):
    """Union variants NOT called in `tumor` whose genotyped t_alt_count >= min_alt.

    Raises when the file is another tumor's (Tumor_Sample_Barcode), lacks t_alt_count, has a
    count that is not a non-negative (ASCII) integer, repeats a variant, misses a called variant
    on a canonical contig (non-canonical ones are never genotyped), or holds a variant outside
    the union.
    """
    rows = _read_maf(genotyped_maf)
    if "t_alt_count" not in rows[0] or "Tumor_Sample_Barcode" not in rows[0]:
        raise ValueError(f"genotyped MAF {genotyped_maf}: needs t_alt_count and Tumor_Sample_Barcode")
    barcodes = {r["Tumor_Sample_Barcode"] for r in rows}
    if barcodes != {tumor}:
        raise ValueError(f"genotyped MAF {genotyped_maf}: Tumor_Sample_Barcode {sorted(barcodes)}, "
                         f"expected only {tumor!r}")
    alt = {}
    for i, r in enumerate(rows):
        ids = variant_ids(r, f"genotyped MAF {genotyped_maf} data row {i}")
        if ids is None:
            continue
        v = r["t_alt_count"].strip()
        if not (v.isascii() and v.isdigit()):
            raise ValueError(f"genotyped MAF {genotyped_maf} data row {i}: t_alt_count {v!r} "
                             "is not a non-negative integer")
        if ids[0] in alt:
            raise ValueError(f"genotyped MAF {genotyped_maf}: duplicate variant {ids[0]} "
                             f"(data row {i})")
        alt[ids[0]] = int(v)
    # the genotyped MAF holds canonical contigs only (the GBCMS site list drops chrM, GL*, ...),
    # so a called variant on another contig is not expected there. Ids are chrom_pos_ref_alt and
    # only the contig may hold '_' (hg38 `chr1_KI270706v1_random`), so split from the right.
    called_canon = {m for m in called if norm_chrom(m.rsplit("_", 3)[0]) in CANONICAL}
    lost = called_canon - alt.keys()
    if lost:
        raise ValueError(f"genotyped MAF {genotyped_maf}: {len(lost)} called variant(s) "
                         f"not in the genotyped MAF, e.g. {sorted(lost)[:3]}")
    extra = alt.keys() - union_ids
    if extra:
        raise ValueError(f"genotyped MAF {genotyped_maf}: {len(extra)} variant(s) not in the "
                         f"view's union mutations[], e.g. {sorted(extra)[:3]}")
    return sum(1 for m, a in alt.items() if m not in called and a >= min_alt)


def parse_specs(specs, flag):
    """`['t1=a', 't2=b']` -> {'t1': 'a', 't2': 'b'}. Raises on a malformed or repeated key."""
    out = {}
    for spec in specs:
        if "=" not in spec:
            raise ValueError(f"{flag} entry {spec!r} is not <tumor>=<path>")
        tumor, path = spec.split("=", 1)
        if tumor in out:
            raise ValueError(f"tumor {tumor} given more than once in {flag}")
        out[tumor] = path
    if not out:
        raise ValueError(f"{flag} is empty")
    return out


def called_by_tumor_from_specs(specs):
    return {t: called_ids(p) for t, p in parse_specs(specs, "--all-tumors-mafs").items()}


def _require_tumor(tumor, called_by_tumor):
    if tumor not in called_by_tumor:
        raise ValueError(
            f"tumor {tumor!r} is not among the supplied tumors "
            f"({', '.join(sorted(called_by_tumor))}) -- refusing to report 0 called"
        )
    return called_by_tumor[tumor]


def check_mutation_ids_resolvable(neo_mutation_ids, called_by_tumor, where):
    """Every neoantigen mutation id must be called by >= 1 tumor, in the canonical spelling.

    When the unresolved ids are DELs in neoantigen-utils 1.6.1's {chrom}_{start-1}_{ref}_D
    spelling instead, the artifacts came from 1.6.1 (before a3f0c93) and the error says so.
    """
    keys = set()
    for called in called_by_tumor.values():
        keys |= called["neoantigen_keys"]
    orphans = sorted({m for m in neo_mutation_ids if m not in keys})
    if not orphans:
        return
    old_spelling = {_del_id_1_6_1(k) for k in keys if k.endswith("_D")}
    other_spelling = [m for m in orphans if m in old_spelling]
    if len(other_spelling) == len(orphans):
        raise ValueError(
            f"{where}: {len(orphans)} DEL neoantigen mutation id(s) use neoantigen-utils 1.6.1's "
            "{chrom}_{start-1}_{ref}_D spelling, but this step implements the canonical "
            "{chrom}_{start}_{ref}_D of neoantigen-utils >= 1.6.2 (the pinned "
            f"neoantigen-utils-base:1.6.4). Mixed versions? e.g. {orphans[:3]}"
        )
    raise ValueError(
        f"{where}: {len(orphans)} neoantigen mutation id(s) are in no tumor's MAF, so the union "
        f"lost a variant or the MAFs are not the ones it was built from: {orphans[:5]}"
        + (f" ({len(other_spelling)} of them are DELs in the 1.6.1 spelling)"
           if other_spelling else "")
    )


def _del_id_1_6_1(canonical_del_id):
    """{chrom}_{start}_{ref}_D -> the {chrom}_{start-1}_{ref}_D neoantigen-utils 1.6.1 wrote."""
    chrom, start, ref, _d = canonical_del_id.rsplit("_", 3)
    return f"{chrom}_{int(start) - 1}_{ref}_D"


# --- the neoantigen TSV ---------------------------------------------------------------------------

def read_neoantigens_tsv(path):
    """Return (header, rows); rows are zipped against the header prefix (convertannotjson quirk)."""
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
    """The TSV's rows, after checking every mutation_id is called by some tumor."""
    _, rows = read_neoantigens_tsv(tsv_in)
    check_mutation_ids_resolvable([r["mutation_id"] for r in rows], called_by_tumor, str(tsv_in))
    return rows


def filter_neoantigens_tsv(tsv_in, called, out):
    """Write the Option B per-tumor file: the same columns, only this tumor's called rows."""
    header, rows = read_neoantigens_tsv(tsv_in)
    keep = [r for r in rows if r["mutation_id"] in called["neoantigen_keys"]]
    write_neoantigens_tsv(out, header, keep)
    return {"n_in": len(rows), "n_out": len(keep)}


# --- JSONs ----------------------------------------------------------------------------------------

def _load_json(obj):
    if isinstance(obj, dict):
        return obj
    with open(obj) as fh:
        return json.load(fh)


def _neoantigen_ids(doc, where):
    ids = [n["id"] for n in doc.get("neoantigens", [])]
    if len(ids) != len(set(ids)):
        raise ValueError(f"{where}: duplicate neoantigens[] ids")
    return ids


def check_tsv_matches_annotated(tsv_in, annotated_json):
    """The TSV must be convertannotjson of THIS annotated JSON: identical neoantigen id sets."""
    tsv_ids = {r["id"] for r in read_neoantigens_tsv(tsv_in)[1]}
    json_ids = set(_neoantigen_ids(_load_json(annotated_json), "annotated JSON"))
    if tsv_ids != json_ids:
        raise ValueError(
            f"{tsv_in} and the annotated JSON are not one view: {len(tsv_ids - json_ids)} TSV "
            f"ids not in the JSON, {len(json_ids - tsv_ids)} JSON ids not in the TSV"
        )


def _walk(topology):
    stack = [topology]
    while stack:
        node = stack.pop()
        yield node
        stack.extend(node.get("children", []))


def _all_mutations(input_tree):
    """{clone_id: all_mutations} for one *_input.json tree, as compute_fitness:34-43 builds it."""
    out = {}
    stack = [(input_tree["topology"], [])]
    while stack:
        node, ancestors = stack.pop()
        allm = sorted(set(node.get("clone_mutations", []) + ancestors))
        out[node["clone_id"]] = allm
        for child in node.get("children", []):
            stack.append((child, allm))
    return out


def _mut2neo(annotated, called):
    """(all eligible, eligible and called) neoantigen ids per RAW mutation_id."""
    everything, mine = {}, {}
    for neo in annotated.get("neoantigens", []):
        if "is_eligible_fitness" not in neo:
            raise ValueError(f"neoantigen {neo.get('id')} has no is_eligible_fitness -- the "
                             "annotated JSON is not a compute_fitness output")
        if neo["is_eligible_fitness"]:
            everything.setdefault(neo["mutation_id"], []).append(neo["id"])
            if neo["mutation_id"] in called["neoantigen_keys"]:
                mine.setdefault(neo["mutation_id"], []).append(neo["id"])
    return everything, mine


def clone_called_counts(input_json, annotated_json, called):
    """One row per (tree, clone) in CLONE_COLUMNS, best tree first.

    `clone_mutations` lives only in the *_input.json; `is_eligible_fitness` only in the annotated
    JSON. `mut2neo` is keyed on the RAW `neoantigens[].mutation_id`, as compute_fitness:370 keys
    it, so `_called` is the per-tumor restriction of the same quantity. The rebuilt
    neoantigen_load/NA_Mut are checked against the annotated JSON's own: a mismatch means the two
    files are not one view's pair. tree_rank orders by score descending, ties by tree_key (the
    0-based position in sample_trees) -- the order cbioportal_flatten.select_top_trees uses.
    """
    data, annotated = _load_json(input_json), _load_json(annotated_json)
    if len(data["sample_trees"]) != len(annotated["sample_trees"]):
        raise ValueError(
            f"*_input.json has {len(data['sample_trees'])} trees but the annotated JSON has "
            f"{len(annotated['sample_trees'])}: not the same view"
        )
    mut2neo, mut2neo_called = _mut2neo(annotated, called)
    ann_trees = annotated["sample_trees"]
    order = sorted(range(len(ann_trees)), key=lambda k: (-ann_trees[k]["score"], k))
    rows = []
    for rank, key in enumerate(order, start=1):
        in_tree, ann_tree = data["sample_trees"][key], ann_trees[key]
        if in_tree.get("score") != ann_tree["score"]:
            raise ValueError(f"tree {key}: score differs between the two JSONs: not the same view")
        all_mutations = _all_mutations(in_tree)
        for node in sorted(_walk(ann_tree["topology"]), key=lambda n: n["clone_id"]):
            clone_id = node["clone_id"]
            if clone_id not in all_mutations:
                raise ValueError(f"tree {key}: clone {clone_id} missing from the *_input.json")
            allm = all_mutations[clone_id]
            load = sum(len(mut2neo.get(m, ())) for m in allm)
            na_mut = sum(1 for m in allm if mut2neo.get(m))
            if (load, na_mut) != (node["neoantigen_load"], node["NA_Mut"]):
                raise ValueError(
                    f"tree {key}, clone {clone_id}: rebuilt (neoantigen_load, NA_Mut) = "
                    f"{(load, na_mut)} != the annotated JSON's "
                    f"{(node['neoantigen_load'], node['NA_Mut'])} -- not one view's pair"
                )
            rows.append({
                "tree_rank": rank, "tree_key": key, "score": ann_tree["score"],
                "clone_id": clone_id, "neoantigen_load": load, "NA_Mut": na_mut,
                "neoantigen_load_called": sum(len(mut2neo_called.get(m, ())) for m in allm),
                "NA_Mut_called": sum(1 for m in allm if mut2neo_called.get(m)),
            })
    return rows


def per_tumor_annotated_json(input_json, annotated_json, called):
    """The view's annotated JSON restricted to one tumor (see module docstring)."""
    annotated = copy.deepcopy(_load_json(annotated_json))
    by_node = {(r["tree_key"], r["clone_id"]): r
               for r in clone_called_counts(input_json, annotated, called)}
    annotated["neoantigens"] = [n for n in annotated["neoantigens"]
                                if n["mutation_id"] in called["neoantigen_keys"]]
    annotated["mutations"] = [m for m in annotated["mutations"]
                              if m["id"] in called["mutation_ids"]]
    for key, tree in enumerate(annotated["sample_trees"]):
        for node in _walk(tree["topology"]):
            row = by_node[(key, node["clone_id"])]
            node["neoantigen_load_called"] = row["neoantigen_load_called"]
            node["NA_Mut_called"] = row["NA_Mut_called"]
    return annotated


def per_tumor_input_json(input_json, called):
    """The view's *_input.json restricted to one tumor: the exporter's `tree_json`.

    Only the lists the exporter turns into per-sample rows are filtered (mutations[],
    neoantigens[], clone_mutations); topology, frequencies and scores are untouched.
    """
    data = copy.deepcopy(_load_json(input_json))
    data["mutations"] = [m for m in data["mutations"] if m["id"] in called["mutation_ids"]]
    data["neoantigens"] = [n for n in data.get("neoantigens", [])
                           if n["mutation_id"] in called["neoantigen_keys"]]
    for tree in data["sample_trees"]:
        for node in _walk(tree["topology"]):
            node["clone_mutations"] = [m for m in node.get("clone_mutations", [])
                                       if m in called["mutation_ids"]]
    return data


# --- counts ---------------------------------------------------------------------------------------

def per_tumor_counts(tumor, called_by_tumor, input_json, neoantigens_tsv, annotated_json,
                     view="", genotyped_maf=None, min_genotyped_alt=0):
    """The per-(view, tumor) counts in COUNT_COLUMNS.

    Eligibility (`n_neoantigens_eligible_called_in_tumor`) is the annotated JSON's own
    `is_eligible_fitness`, i.e. compute_fitness's `Kd <= kd_cutoff_fitness` -- the rule that
    gates neoantigen_load, so it is the tumor-level ceiling of every clone's
    neoantigen_load_called.
    """
    called = _require_tumor(tumor, called_by_tumor)
    data, annotated = _load_json(input_json), _load_json(annotated_json)
    mutations = data.get("mutations")
    if not mutations:
        raise ValueError("*_input.json: mutations[] is missing or empty")
    rows = check_resolvable(neoantigens_tsv, called_by_tumor)
    check_tsv_matches_annotated(neoantigens_tsv, annotated)

    union_ids = {m["id"] for m in mutations}
    absent = sorted(called["mutation_ids"] - union_ids)
    if absent:
        raise ValueError(
            f"{len(absent)} variant(s) of tumor {tumor} are absent from the view's mutations[], "
            f"so the union MAF lost them: {absent[:5]}"
        )
    others = set()
    for other, other_called in called_by_tumor.items():
        if other != tumor:
            others |= other_called["mutation_ids"]
    called_mutations = [m for m in mutations if m["id"] in called["mutation_ids"]]
    called_rows = [r for r in rows if r["mutation_id"] in called["neoantigen_keys"]]
    eligible = [n for n in annotated["neoantigens"]
                if n["mutation_id"] in called["neoantigen_keys"] and n["is_eligible_fitness"]]
    return {
        "view": view,
        "tumor": tumor,
        "n_variants_union": len(mutations),
        "n_variants_called_in_tumor": len(called_mutations),
        "n_variants_private_to_tumor": sum(1 for m in called_mutations if m["id"] not in others),
        "n_missense_called_in_tumor": sum(int(m.get("missense", 0)) for m in called_mutations),
        "n_neoantigens_union": len(rows),
        "n_neoantigens_called_in_tumor": len(called_rows),
        "n_neoantigens_eligible_called_in_tumor": len(eligible),
        "n_mut_with_neoantigen_called_in_tumor": len({r["mutation_id"] for r in called_rows}),
        "n_mutations_removed": len(mutations) - len(called_mutations),
        "n_neoantigens_removed": len(rows) - len(called_rows),
        "n_variants_genotyped_support": "NA" if min_genotyped_alt < 1 else genotyped_support(
            genotyped_maf, tumor, called["mutation_ids"], union_ids, min_genotyped_alt),
    }


# --- writers / CLI ----------------------------------------------------------------------------------

def write_table(path, columns, rows):
    with open(path, "w") as fh:
        fh.write("\t".join(columns) + "\n")
        for row in rows:
            fh.write("\t".join("" if row.get(c) is None else str(row[c]) for c in columns) + "\n")


def write_json(path, doc):
    with open(path, "w") as fh:
        json.dump(doc, fh, indent=1)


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
                        help="the view's *_annotated.json (holds is_eligible_fitness)")
    parser.add_argument("--out-prefix", required=True)
    parser.add_argument("--genotyped-maf",
                        help="this tumor's <id>.genotyped.maf (MAF_SPLITGENOTYPED)")
    parser.add_argument("--min-genotyped-alt", type=int, default=0,
                        help="n_variants_genotyped_support threshold; 0 (default) writes NA")
    args = parser.parse_args(argv)
    if args.min_genotyped_alt < 0:
        parser.error(f"--min-genotyped-alt must be >= 0; got {args.min_genotyped_alt}")
    if args.min_genotyped_alt >= 1 and not args.genotyped_maf:
        parser.error(f"--min-genotyped-alt {args.min_genotyped_alt} needs --genotyped-maf "
                     "(it would otherwise be a silent NA)")
    return args


def main(argv=None):
    args = parse_args(argv)
    called_by_tumor = called_by_tumor_from_specs(args.all_tumors_mafs)
    own = called_ids(args.maf)
    if own != _require_tumor(args.tumor, called_by_tumor):
        raise ValueError(f"--maf disagrees with the --all-tumors-mafs entry for {args.tumor}")
    data, annotated = _load_json(args.input_json), _load_json(args.annotated_json)
    check_mutation_ids_resolvable([n["mutation_id"] for n in annotated["neoantigens"]],
                                  called_by_tumor, args.annotated_json)

    view = args.out_prefix.rsplit("/", 1)[-1]
    counts = per_tumor_counts(args.tumor, called_by_tumor, data, args.neoantigens_tsv,
                              annotated, view=view, genotyped_maf=args.genotyped_maf,
                              min_genotyped_alt=args.min_genotyped_alt)
    filter_neoantigens_tsv(args.neoantigens_tsv, own, f"{args.out_prefix}_neoantigens.tsv")
    write_json(f"{args.out_prefix}.annotated.json", per_tumor_annotated_json(data, annotated, own))
    write_json(f"{args.out_prefix}.input.json", per_tumor_input_json(data, own))
    write_table(f"{args.out_prefix}.per_tumor_counts.tsv", COUNT_COLUMNS, [counts])
    write_table(f"{args.out_prefix}.clone_called_counts.tsv", CLONE_COLUMNS,
                clone_called_counts(data, annotated, own))
    print(json.dumps(counts, indent=1))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except ValueError as exc:
        sys.stderr.write(f"per_tumor_counts.py: {exc}\n")
        sys.exit(2)
