#!/usr/bin/env python3
"""Per-view dropped-SSM metric.

A joint PhyloWGS fit assigns SSMs to clones using every tumor's MAF. generate_input.py, run per
view, silently drops the SSMs its own MAF/netMHC inputs cannot annotate. This compares, for the
top tree of one view:

  joint  = sum of populations[c].num_ssms of the view's summ.json (untouched by select_sample_view)
  kept   = sum of len(clone_mutations) of the view's *_input.json (generate_input output, BEFORE
           compute_fitness deletes clone_mutations)

over the non-root clones. A clone is `emptied` when it had joint SSMs and kept none, `partial` when
it kept some but fewer than joint. A parent's mutations never hide a child's loss: the comparison is
per clone, against the joint count.

Usage: view_ssm_metrics.py --summ S.json.gz --input V_input.json --out M.tsv [--fail-on-drop]
"""
import argparse
import gzip
import json
import sys

COLUMNS = ["n_ssm_joint", "n_ssm_kept", "n_ssm_dropped", "frac_ssm_dropped",
           "n_clones_emptied", "n_clones_partial"]


def _load(path):
    with open(path, "rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    with (gzip.open(path, "rt") if gz else open(path)) as fh:
        return json.load(fh)


def _need(d, key, what):
    if not isinstance(d, dict) or key not in d:
        raise ValueError(f"{what}: missing key '{key}'")
    return d[key]


def _nodes(tree):
    stack = [_need(tree, "topology", "input tree")]
    while stack:
        n = stack.pop()
        yield n
        stack.extend(n.get("children", []))


def _key_order(k):
    return (0, int(k), k) if str(k).lstrip("-").isdigit() else (1, 0, k)


def _edges(tree):
    out = set()
    stack = [_need(tree, "topology", "input tree")]
    while stack:
        n = stack.pop()
        for c in n.get("children", []):
            out.add((str(_need(n, "clone_id", "input node")), str(_need(c, "clone_id", "input node"))))
            stack.append(c)
    return out


def _summ_edges(t):
    return {(str(p), str(c)) for p, kids in t["structure"].items() for c in kids}


def view_ssm_metrics(summ: dict, view_input: dict) -> dict:
    """Metrics of the top tree. Raises on any missing key or clone-set mismatch (never reports 0 for unknown)."""
    trees = _need(summ, "trees", "summ")
    if not trees:
        raise ValueError("summ: no trees")
    sample_trees = _need(view_input, "sample_trees", "input")
    if not sample_trees:
        raise ValueError("input: sample_trees is empty")
    tree = sample_trees[0]
    in_edges = _edges(tree)
    in_score = tree.get("score")
    # generate_input.py (neoantigen-utils 1.6.1) builds sample_trees in the order of
    # select_top_trees (line ~124: sorted by llh, descending, stable), so input tree 0 should be the
    # top-llh summ tree. That is an ASSUMPTION about another tool, so it is not trusted: among the
    # summ trees with the maximal llh (ties taken in ascending tree-key order, deterministic) we pick
    # the first whose parent/child edge set equals the input tree's, and raise if none does.
    for t in trees:
        _need(trees[t], "llh", f"summ tree {t}")
        _need(trees[t], "structure", f"summ tree {t}")
    best = max(trees[t]["llh"] for t in trees)
    tied = sorted((t for t in trees if trees[t]["llh"] == best), key=_key_order)
    top_id = next((t for t in tied if _summ_edges(trees[t]) == in_edges), None)
    if top_id is None:
        raise ValueError(
            f"input tree 0 (edges {sorted(in_edges)}) matches no top-llh summ tree "
            f"(trees {tied}: {[sorted(_summ_edges(trees[t])) for t in tied]}); "
            "summ and input are not from the same view or the tree order assumption broke")
    if in_score is not None and abs(in_score - trees[top_id]["llh"]) > 1e-6:
        raise ValueError(f"input tree 0 score {in_score} != summ tree {top_id} llh {trees[top_id]['llh']}")
    pops = _need(trees[top_id], "populations", f"summ tree {top_id}")
    root_id = _need(_need(tree, "topology", "input tree"), "clone_id", "input root")

    kept_by_clone = {}
    for n in _nodes(tree):
        cid = _need(n, "clone_id", "input node")
        if cid == root_id:
            continue
        kept_by_clone[str(cid)] = len(_need(n, "clone_mutations", f"input clone {cid}"))
    joint_by_clone = {str(c): _need(p, "num_ssms", f"summ clone {c}")
                      for c, p in pops.items() if str(c) != str(root_id)}

    for c in joint_by_clone:
        if c not in kept_by_clone:
            raise ValueError(f"clone {c} is in summ tree {top_id} but missing from the input JSON's top tree")
    for c in kept_by_clone:
        if c not in joint_by_clone:
            raise ValueError(f"clone {c} is in the input JSON's top tree but missing from summ tree {top_id}")

    joint = kept = emptied = partial = 0
    for c, j in joint_by_clone.items():
        k = kept_by_clone[c]
        if k > j:
            raise ValueError(f"clone {c}: input has more mutations ({k}) than the joint fit assigned ({j}); "
                             "summ and input are not from the same view")
        joint += j
        kept += k
        if j > 0 and k == 0:
            emptied += 1
        elif k < j:
            partial += 1
    return {"n_ssm_joint": joint, "n_ssm_kept": kept, "n_ssm_dropped": joint - kept,
            "frac_ssm_dropped": round((joint - kept) / joint, 4) if joint else "NA",
            "n_clones_emptied": emptied, "n_clones_partial": partial}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--summ", required=True)
    ap.add_argument("--input", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--fail-on-drop", action="store_true", help="exit non-zero when n_ssm_dropped > 0")
    a = ap.parse_args(argv)
    m = view_ssm_metrics(_load(a.summ), _load(a.input))
    with open(a.out, "w") as fh:
        fh.write("\t".join(COLUMNS) + "\n" + "\t".join(str(m[c]) for c in COLUMNS) + "\n")
    print(" ".join(f"{c}={m[c]}" for c in COLUMNS), file=sys.stderr)
    if a.fail_on_drop and m["n_ssm_dropped"] > 0:
        print(f"ERROR: {m['n_ssm_dropped']} of {m['n_ssm_joint']} joint SSMs were dropped in this view "
              "(--fail-on-drop)", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
