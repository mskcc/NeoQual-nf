#!/usr/bin/env python3
"""Rewrite a joint (S-tumor) PhyloWGS summ.json as a single-sample view for tumor `index`.

Downstream generate_input.py reads only cellular_prevalence[0], so each per-sample list is
reduced to [value_at_index]. llh, tree structure and all other fields are left unchanged.
"""
import argparse
import copy
import gzip
import json

PER_SAMPLE_KEYS = ("cellular_prevalence", "cellular_prevalence_std", "phi")


def select_view(summ, index):
    if index < 0:
        raise IndexError(f"sample index must be >= 0, got {index}")
    view = copy.deepcopy(summ)
    if not view.get("trees"):
        raise ValueError("summ has no (or empty) 'trees': refusing to pass the joint values through")
    for tid, tree in view["trees"].items():
        for cid, pop in tree.get("populations", {}).items():
            if "cellular_prevalence" not in pop:
                raise ValueError(f"tree {tid} clone {cid} has no cellular_prevalence")
            for key in PER_SAMPLE_KEYS:
                if key not in pop:
                    continue
                vals = pop[key]
                if index >= len(vals):
                    raise IndexError(
                        f"index {index} out of range for tree {tid} clone {cid} "
                        f"{key} (length {len(vals)})"
                    )
                pop[key] = [vals[index]]
    return view


def _open(path, mode):
    return gzip.open(path, mode + "t") if str(path).endswith(".gz") else open(path, mode)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--summ", required=True, help="joint summ.json[.gz]")
    ap.add_argument("--index", required=True, type=int, help="0-based tumor index")
    ap.add_argument("--out", required=True, help="output summ.json[.gz]")
    a = ap.parse_args()
    with _open(a.summ, "r") as f:
        summ = json.load(f)
    view = select_view(summ, a.index)
    with _open(a.out, "w") as f:
        json.dump(view, f)


if __name__ == "__main__":
    main()
