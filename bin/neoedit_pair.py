#!/usr/bin/env python3
"""Per-pair NeoantigenEditing downstream steps: tilde_x, step 4 (fitness weights, delta log-likelihood)
and step 3 (per-clone predicted vs observed growth) for one (primary, later tumor) pair.

Numerical functions (set_fitness_on_a_tree, get_property, KL_*, predict*, optimize_weights,
compute_predicted_cumulative_frequencies, the step 3 table filters) are copied from
LukszaLab/NeoantigenEditing@6877bf2 (predictions_aggregated_loglikelihood_scores.py and
predictions_clones.py; Copyright (C) 2022 Marta Luksza), with the glob/cohort __main__ removed.
Changes from the originals: optimize_weights takes a basinhopping seed; the two predict_on_a_tree
variants are renamed (x for step 3, tilde_x for step 4); the table builder takes weights/tables
explicitly. tilde_x itself is not in the authors' repo; see the design doc section 6.
"""

import argparse
import copy
import json
import sys

import numpy as np
import pandas as pd

NEW_CLONE_THRESHOLD = 0.03


# ---------------------------------------------------------------- tree helpers
def _iter_nodes(tree):
    nodes = [tree["topology"]]
    while nodes:
        node = nodes.pop(0)
        nodes.extend(node.get("children", []))
        yield node


def _clone_ids(tree):
    return sorted(n["clone_id"] for n in _iter_nodes(tree))


def _parent_map(tree):
    """clone_id -> parent clone_id (None for the root). Identifies the tree's topology."""
    parents = {tree["topology"]["clone_id"]: None}
    for node in _iter_nodes(tree):
        for child in node.get("children", []):
            parents[child["clone_id"]] = node["clone_id"]
    return parents


# ---------------------------------------------------------------- contract
def check_pair(prim: dict, rec: dict) -> None:
    """Raise ValueError naming the first mismatch between the two views of a pair."""
    pt, rt = prim["sample_trees"], rec["sample_trees"]
    if len(pt) != len(rt):
        raise ValueError(f"tree count mismatch: primary {len(pt)} vs later {len(rt)}")
    if not pt:
        raise ValueError("no trees")
    for i, (a, b) in enumerate(zip(pt, rt)):
        if a["score"] != b["score"]:
            raise ValueError(f"tree {i}: score mismatch: primary {a['score']} vs later {b['score']}")
        ia, ib = _clone_ids(a), _clone_ids(b)
        if ia != ib:
            raise ValueError(f"tree {i}: clone_id sets differ: primary {ia} vs later {ib}")
        # Same clone ids are not enough: the two views must be the SAME tree, so every
        # clone must have the same parent in both (a permuted topology would silently
        # pair unrelated clones in tilde_x and in the step 3 table).
        pa, pb = _parent_map(a), _parent_map(b)
        if pa != pb:
            diff = sorted(c for c in pa if pa[c] != pb.get(c, "<missing>"))
            raise ValueError(f"tree {i}: parent/child topology differs for clones {diff}: "
                             f"primary parents {({c: pa[c] for c in diff})} vs later parents "
                             f"{({c: pb.get(c) for c in diff})}")
        for name, t in (("primary", a), ("later", b)):
            root = t["topology"]
            if abs(root["X"] - 1.0) > 1e-6:
                raise ValueError(f"tree {i} ({name}): root X = {root['X']}, expected 1")
            for n in _iter_nodes(t):
                kids = sum(c["X"] for c in n.get("children", []))
                if n["x"] < -1e-6 or abs(n["x"] - (n["X"] - kids)) > 1e-6:
                    raise ValueError(f"tree {i} ({name}): clone {n['clone_id']}: x={n['x']} != X - sum(child X)")


# ---------------------------------------------------------------- tilde_x (design doc section 6)
def set_tilde_x(prim: dict, rec: dict, thr: float = NEW_CLONE_THRESHOLD) -> int:
    """Set tilde_x on both views; return the number of new clones summed over trees.

    A clone is new if X_prim < thr and X_rec >= thr. tilde_x = x / sum(x) over non-new clones
    with x > 0, and 0 otherwise.
    """
    n_new_total = 0
    for pt, rt in zip(prim["sample_trees"], rec["sample_trees"]):
        pn = {n["clone_id"]: n for n in _iter_nodes(pt)}
        rn = {n["clone_id"]: n for n in _iter_nodes(rt)}
        if pn.keys() != rn.keys():
            raise ValueError("clone_id sets differ between views")
        new = {c for c in pn if pn[c]["X"] < thr and rn[c]["X"] >= thr}
        n_new_total += len(new)
        # Every non-root clone new means there is nothing to renormalise against: the root
        # alone is not a composition (renormalising onto it would silently return tilde_x = 1
        # for the root and 0 everywhere else), so raise instead, whatever the root's x.
        root_id = pt["topology"]["clone_id"]
        non_root = set(pn) - {root_id}
        if non_root and non_root <= new:
            raise ValueError("no non-new clones")
        for nodes in (pn, rn):
            keep = [c for c, n in nodes.items() if c not in new and n["x"] > 0]
            total = sum(nodes[c]["x"] for c in keep)
            if total <= 0:
                raise ValueError("no non-new clones with x > 0" if len(new) < len(nodes) - 1
                                 else "no non-new clones")
            for c, n in nodes.items():
                n["tilde_x"] = n["x"] / total if c in keep else 0.0
    return n_new_total


# ---------------------------------------------------------------- authors' functions
def set_fitness_on_a_tree(tree, weights):
    """Fitness of all clones: F_I * Sigma_I + F_P * Sigma_P (authors')."""
    nodes = [tree["topology"]]
    while nodes:
        node = nodes[0]
        nodes = nodes[1:]
        if "predicted_x" in node:
            del node["predicted_x"]
        if "predicted_X" in node:
            del node["predicted_X"]
        if "children" in node:
            for child in node["children"]:
                nodes.append(child)
        node["fitness"] = node["F_I"] * weights["Sigma_I"] + node["F_P"] * weights["Sigma_P"]


def get_property(tree, property):
    """Clone attribute values as a list ordered by clone_id (authors')."""
    nodes = [tree["topology"]]
    vals = []
    while nodes:
        node = nodes[0]
        nodes = nodes[1:]
        if "children" in node:
            for child in node["children"]:
                nodes.append(child)
        vals.append((node["clone_id"], node[property]))
    vals.sort(key=lambda x: x[0])
    return [x for (_, x) in vals]


def KL_null_tree(prim_tree, rec_tree):
    x0 = get_property(prim_tree, "tilde_x")
    observed_x = get_property(rec_tree, "tilde_x")
    pairs = [x for x in zip(x0, observed_x) if x[1] > 0 and x[0] > 0]
    return sum(obs_x * np.log(obs_x / null_x) for (null_x, obs_x) in pairs)


def KL_prediction_tree(prim_tree, rec_tree):
    x0 = get_property(prim_tree, "tilde_x")
    observed_x = get_property(rec_tree, "tilde_x")
    predicted_x = get_property(prim_tree, "predicted_x")
    pairs = [x for x in zip(predicted_x, observed_x, x0) if x[2] > 0 and x[1] > 0]
    return sum(obs_x * np.log(obs_x / pred_x) for (pred_x, obs_x, _) in pairs)


def _tree_weights(prim_json):
    w = np.array([tree["score"] for tree in prim_json["sample_trees"]])
    w = np.exp(w - max(w))
    return w / sum(w)


def KL_prediction(prim_json, rec_json):
    """Tree-likelihood-weighted KL between observed and predicted later-tumor composition."""
    weights = _tree_weights(prim_json)
    return sum(w * KL_prediction_tree(p, r)
               for (p, r, w) in zip(prim_json["sample_trees"], rec_json["sample_trees"], weights))


def KL_null(prim_json, rec_json):
    """Tree-likelihood-weighted KL between primary and later composition (no selection)."""
    weights = _tree_weights(prim_json)
    return sum(w * KL_null_tree(p, r)
               for (p, r, w) in zip(prim_json["sample_trees"], rec_json["sample_trees"], weights))


def _predict_on_a_tree(tree, key):
    nodes = list(_iter_nodes(tree))
    Z = 0.0
    for node in nodes:
        node["predicted_x"] = node[key] * np.exp(node["fitness"])
        Z += node["predicted_x"]
    for node in nodes:
        node["predicted_x"] /= Z


def predict_tilde_x_on_a_tree(tree):
    """Step 4 projection (authors' predictions_aggregated_loglikelihood_scores.predict_on_a_tree)."""
    _predict_on_a_tree(tree, "tilde_x")


def predict_x_on_a_tree(tree):
    """Step 3 projection (authors' predictions_clones.predict_on_a_tree), plus cumulative X."""
    _predict_on_a_tree(tree, "x")
    compute_predicted_cumulative_frequencies(tree)


def compute_predicted_cumulative_frequencies(tree):
    """Predicted inclusive clone frequency (CCF), sets predicted_X (authors')."""
    def path2root(nid, parent):
        if nid == 0:
            return [nid]
        return [nid] + path2root(parent[nid], parent)

    id2node = {}
    parent = {}
    nodes = [tree["topology"]]
    while nodes:
        node = nodes[0]
        node["predicted_X"] = 0
        id2node[node["clone_id"]] = node
        nodes = nodes[1:]
        if "children" in node:
            for child in node["children"]:
                parent[child["clone_id"]] = node["clone_id"]
                nodes.append(child)
    for nid in id2node:
        for aid in path2root(nid, parent):
            id2node[aid]["predicted_X"] += id2node[nid]["predicted_x"]


def predict_tilde_x(tumor_json, weights):
    for tree in tumor_json["sample_trees"]:
        set_fitness_on_a_tree(tree, weights)
        predict_tilde_x_on_a_tree(tree)


def predict_x(tumor_json, weights):
    for tree in tumor_json["sample_trees"]:
        set_fitness_on_a_tree(tree, weights)
        predict_x_on_a_tree(tree)


def optimize_weights(prim_json, rec_json, seed=0):
    """Fit Sigma_I, Sigma_P in [0, 10] by basinhopping (authors'; seed added)."""
    from scipy.optimize import LinearConstraint, basinhopping

    def distance_fun(x, *args):
        prim_json, rec_json = args[0], args[1]
        predict_tilde_x(prim_json, {"Sigma_I": x[0], "Sigma_P": x[1]})
        return KL_prediction(prim_json, rec_json)

    x0 = (0, 0)
    linear_constraint = LinearConstraint(np.diag([1, 1]), 0, 10)
    minkwargs = {"args": (prim_json, rec_json), "constraints": linear_constraint}
    val = basinhopping(distance_fun, x0, niter=500, minimizer_kwargs=minkwargs, seed=seed)
    return {"Sigma_I": val["x"][0], "Sigma_P": val["x"][1]}


# ---------------------------------------------------------------- dropped-mutation proxy
def count_empty_clones(view: dict, tree_index: int = 0) -> int:
    """Non-root clones of one tree carrying no mutations (TMB == 0).

    generate_input.py drops SSMs it cannot annotate (its own `dropped X of Y` lines), and a
    clone can lose all of its mutations that way while staying in the tree. Such a clone has
    no fitness signal, so report the count next to n_clones_new rather than leaving it in
    the task log. TMB is written by generate_input for every clone; a non-root clone without
    it is a contract break, not a zero.
    """
    tree = view["sample_trees"][tree_index]
    root_id = tree["topology"]["clone_id"]
    n_empty = 0
    for node in _iter_nodes(tree):
        if node["clone_id"] == root_id:
            continue
        if "TMB" not in node:
            raise ValueError(f"clone {node['clone_id']} has no TMB field (cannot count empty clones)")
        if node["TMB"] == 0:
            n_empty += 1
    return n_empty


# ---------------------------------------------------------------- step 4
def fit_step4(prim, rec, seed: int = 0) -> dict:
    """Fit weights and compute the BIC-corrected delta log-likelihood. Inputs are not modified."""
    N = rec.get("Effective_N")
    if N is None or not N > 0:
        raise ValueError(f"Effective_N missing or not positive: {N}")
    prim, rec = copy.deepcopy(prim), copy.deepcopy(rec)
    check_pair(prim, rec)
    n_new = set_tilde_x(prim, rec)
    w = optimize_weights(prim, rec, seed=seed)
    predict_tilde_x(prim, w)
    kl_pred = KL_prediction(prim, rec)
    kl_null = KL_null(prim, rec)
    # BIC correction of the 2-parameter model (2 * log N / 2); the null model has no parameters
    delta_ll = (-N * kl_pred - np.log(N)) - (-N * kl_null)
    # Reported Sigma_P is clamped to the optimiser's own bounds [0, 10]: basinhopping can
    # return -8e-17 style values just outside them on a flat surface. This is a REPORTING
    # clamp only -- the fit above, and the fitness/predictions derived from it, use the raw
    # value, so delta_ll is unaffected.
    return {
        "Sigma_I": float(w["Sigma_I"]), "Sigma_P": float(min(max(w["Sigma_P"], 0.0), 10.0)),
        "KL_prediction": float(kl_pred), "KL_null": float(kl_null), "N_eff": float(N),
        "delta_ll": float(delta_ll), "n_trees": len(prim["sample_trees"]), "n_clones_new": int(n_new),
        "n_empty_clones_primary": count_empty_clones(prim),
        "n_empty_clones_later": count_empty_clones(rec),
    }


# ---------------------------------------------------------------- step 3
def step3_table(prim, rec, weights: dict) -> pd.DataFrame:
    """Top-tree per-clone table with predicted X from the x-based projection (authors' filters)."""
    prim = copy.deepcopy(prim)
    predict_x(prim, weights)
    pt, rt = prim["sample_trees"][0], rec["sample_trees"][0]
    tab = pd.DataFrame({
        "clone": get_property(pt, "clone_id"),
        "X_prim": get_property(pt, "X"),
        "X_rec": get_property(rt, "X"),
        "X_pred": get_property(pt, "predicted_X"),
        "fitness": get_property(pt, "fitness"),
    })
    tab = tab[tab.X_prim > 0.03]
    # root excluded: obs_ratio = model_ratio = 1 by construction
    tab = tab[tab.clone != 0]
    tab = tab[[not (r.X_rec < 0.03 and r.X_prim < 3 * 0.03) for r in tab.itertuples()]]
    tab = tab.assign(obs_ratio=tab.X_rec / tab.X_prim, model_ratio=tab.X_pred / tab.X_prim)
    return tab.reset_index(drop=True)


# ---------------------------------------------------------------- CLI
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--primary", required=True)
    ap.add_argument("--later", required=True)
    ap.add_argument("--engine", required=True)
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args(argv)

    with open(a.primary) as f:
        prim = json.load(f)
    with open(a.later) as f:
        rec = json.load(f)
    check_pair(prim, rec)
    set_tilde_x(prim, rec)
    for name, j in (("primary", prim), ("later", rec)):
        with open(f"{a.prefix}.{name}.tilde.json", "w") as f:
            json.dump(j, f)

    res = fit_step4(prim, rec, seed=a.seed)
    res["engine"] = a.engine
    with open(f"{a.prefix}.step4.json", "w") as f:
        json.dump(res, f, indent=1)
    tab = step3_table(prim, rec, {"Sigma_I": res["Sigma_I"], "Sigma_P": res["Sigma_P"]})
    tab.to_csv(f"{a.prefix}.step3_clones.tsv", sep="\t", index=False)
    return 0


if __name__ == "__main__":
    sys.exit(main())
