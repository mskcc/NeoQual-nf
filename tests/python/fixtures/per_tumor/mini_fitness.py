#!/usr/bin/env python3
"""Fixture tooling: turn a generate_input `*_input.json` into the two artifacts the
per-tumor post-step consumes, following the authors' own rules.

`compute_fitness.py` (neoantigen-editing:1.1) is not stdlib-importable here and needs the
IEDB alignment inputs, so the fixtures are produced by this minimal stand-in, which mirrors
exactly the three things the post-step depends on:

  * `neoantigens[].is_eligible_fitness` = `Kd <= kd_cutoff_fitness` (compute_fitness:339)
  * per-clone `all_mutations` = clone_mutations of the clone and its ancestors (compute_fitness:39)
  * per-clone `neoantigen_load` = len([neo for mid in all_mutations for neo in mut2neo[mid]]),
    `NA_Mut` = number of those mutations with >=1 eligible neoantigen (compute_fitness:65-69),
    where `mut2neo` is keyed on the RAW `neoantigens[].mutation_id` -- which is why 1.6.1
    deletion neoantigens attach to no clone at all.

`quality`/`R`/`logC`/`logA` are deterministic stand-ins (the post-step only copies them).
`convert_annot_json_tsv` reproduces convertannotjson.py 1.1 byte-for-byte, including its
header/row column-count mismatch (the trailing `git_branch` header has no data field).
"""
import json

KD_CUTOFF_FITNESS = 500.0
DRIVER_GENES = {"TP53", "KRAS", "CDKN2A", "SMAD4"}
TSV_HEADER = [
    "id", "mutation_id", "Gene", "HLA_gene_id", "sequence", "WT_sequence", "mutated_position",
    "Kd", "KdWT", "R", "logC", "logA", "quality", "NMD", "git_branch",
]


def _nodes(topology):
    stack = [topology]
    while stack:
        node = stack.pop()
        yield node
        stack.extend(node.get("children", []))


def annotate(data, kd_cutoff_fitness=KD_CUTOFF_FITNESS):
    """Return an annotated-JSON-shaped copy of a generate_input `*_input.json` dict."""
    out = json.loads(json.dumps(data))
    mut2neo = {}
    for i, neo in enumerate(out["neoantigens"]):
        neo["R"] = 1.0
        neo["logC"] = round(-0.1 * (i + 1), 4)
        neo["logA"] = round(0.2 * (i + 1), 4)
        neo["quality"] = round(1.0 / (i + 1), 6)
        neo["is_eligible_fitness"] = neo["Kd"] <= kd_cutoff_fitness
        if neo["is_eligible_fitness"]:
            mut2neo.setdefault(neo["mutation_id"], []).append(neo)

    missense = {m["id"]: m.get("missense", 0) for m in out["mutations"]}
    driver = {m["id"]: int(m.get("gene") in DRIVER_GENES) for m in out["mutations"]}

    for tree in out["sample_trees"]:
        stack = [(tree["topology"], [])]
        while stack:
            node, ancestors = stack.pop()
            allm = sorted(set(node.get("clone_mutations", []) + ancestors))
            node["all_mutations"] = allm
            node["TMB"] = sum(missense.get(mid, 0) for mid in allm)
            node["F_P"] = sum(driver.get(mid, 0) for mid in allm)
            neos = [neo for mid in allm for neo in mut2neo.get(mid, [])]
            node["neoantigens"] = [neo["id"] for neo in neos]
            node["neoantigen_load"] = len(neos)
            node["NA_Mut"] = sum(1 for mid in allm if mut2neo.get(mid))
            node["F_I"] = -max([neo["quality"] for neo in neos], default=0.0)
            for child in node.get("children", []):
                stack.append((child, allm))
        # compute_fitness.clean_data deletes these before writing the annotated JSON.
        for node in _nodes(tree["topology"]):
            node.pop("clone_mutations", None)
            node.pop("all_mutations", None)
            node.pop("neoantigens", None)
    out.pop("all_mutations", None)
    return out


def convert_annot_json_tsv(annotated):
    """convertannotjson.py 1.1 output for an annotated JSON dict (no trailing newline)."""
    lines = ["\t".join(TSV_HEADER)]
    for neo in annotated["neoantigens"]:
        lines.append("\t".join(str(neo.get(f, "")) for f in TSV_HEADER[:-1]))
    return "\n".join(lines)


def make_ineligible(data, n):
    """Raise Kd of the first `n` neoantigens above the fitness cutoff (fixture knob, in place)."""
    for neo in data["neoantigens"][:n]:
        neo["Kd"] = 900.0
    return data


def write_pair(input_json_path, annotated_path, tsv_path, n_ineligible=0):
    """Annotated JSON + convertannotjson TSV for one *_input.json; returns the annotated dict.

    `n_ineligible` > 0 also rewrites the Kd of the first n neoantigens in the RETURNED/written
    artifacts only (the input file is not touched), so eligible < called in the fixture.
    """
    with open(input_json_path) as fh:
        data = make_ineligible(json.load(fh), n_ineligible)
    annotated = annotate(data)
    with open(annotated_path, "w") as fh:
        json.dump(annotated, fh, indent=1)
    with open(tsv_path, "w") as fh:
        fh.write(convert_annot_json_tsv(annotated))
    return annotated


if __name__ == "__main__":
    import sys

    write_pair(*sys.argv[1:4], n_ineligible=int(sys.argv[4]) if len(sys.argv) > 4 else 0)
