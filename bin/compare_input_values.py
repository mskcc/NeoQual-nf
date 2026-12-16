#!/usr/bin/env python3
"""Compare the computed VALUES of two *_input.json (or annotated) documents.

Row order and raw bytes are ignored. neoantigens[] and mutations[] are keyed by
"id"; sample_trees are compared by index, nodes by clone_id (clone_mutations
and children as sets). Every other field, at top level, tree level and node
level (score, X, x, F_I, F_P, TMB, Effective_N, ...), is deep-compared: numbers
with rtol/atol, everything else exactly (True != 1). Duplicate ids/clone_ids,
missing keys and two empty neoantigen lists are reported.

Messages name the field and the record id only (no values), so they are safe to
log. Exit status is 1 when any difference is reported.
"""
import argparse
import gzip
import json
import math
import sys


def _load(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        return json.load(fh)


def _is_num(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def _deep(a, b, path, rtol, atol, msgs):
    """Generic deep compare. Numbers use tolerance; bool/number or any other
    type mismatch is a difference; lists are compared by index. Messages carry
    the path only, never values."""
    if _is_num(a) and _is_num(b):
        same = (math.isnan(a) and math.isnan(b)) if (math.isnan(a) or math.isnan(b)) \
            else math.isclose(a, b, rel_tol=rtol, abs_tol=atol)
        if not same:
            msgs.append(f"{path}: differs")
    elif type(a) is not type(b):
        msgs.append(f"{path}: type differs")
    elif isinstance(a, dict):
        for k in sorted(set(a) | set(b), key=str):
            if k not in a or k not in b:
                msgs.append(f"{path}.{k}: present in only one document")
            else:
                _deep(a[k], b[k], f"{path}.{k}", rtol, atol, msgs)
    elif isinstance(a, list):
        if len(a) != len(b):
            msgs.append(f"{path}: length differs")
        for i, (x, y) in enumerate(zip(a, b)):
            _deep(x, y, f"{path}[{i}]", rtol, atol, msgs)
    elif a != b:
        msgs.append(f"{path}: differs")


def _index(records, name, msgs):
    out = {}
    for pos, rec in enumerate(records):
        rid = rec.get("id") if isinstance(rec, dict) else None
        if rid is None or isinstance(rid, (dict, list)):
            msgs.append(f"{name}: record at index {pos} has no usable id")
            continue
        if rid in out:
            msgs.append(f"{name} {rid}: duplicate id (second record's values not compared)")
            continue
        out[rid] = rec
    return out


def _compare_records(name, a, b, rtol, atol):
    msgs = []
    ia = _index(a, f"A {name}", msgs)
    ib = _index(b, f"B {name}", msgs)
    for rid in sorted(set(ia) - set(ib), key=str):
        msgs.append(f"{name} {rid}: missing in B")
    for rid in sorted(set(ib) - set(ia), key=str):
        msgs.append(f"{name} {rid}: missing in A")
    for rid in sorted(set(ia) & set(ib), key=str):
        _deep(ia[rid], ib[rid], f"{name} {rid}", rtol, atol, msgs)
    return msgs


def _flatten_tree(node, out, tidx, msgs, side):
    """clone_id -> node fields (children replaced by child clone_ids)."""
    if not isinstance(node, dict):
        msgs.append(f"{side} tree {tidx}: malformed node")
        return
    cid = node.get("clone_id")
    if cid in out:
        msgs.append(f"{side} tree {tidx}: duplicate clone_id {cid}")
        return
    kids = [c for c in node.get("children") or [] if isinstance(c, dict)]
    rec = {k: v for k, v in node.items() if k != "children"}
    rec["children"] = sorted(str(c.get("clone_id")) for c in kids)
    if isinstance(rec.get("clone_mutations"), list):
        rec["clone_mutations"] = sorted(map(str, rec["clone_mutations"]))
    out[cid] = rec
    for c in kids:
        _flatten_tree(c, out, tidx, msgs, side)


def _compare_trees(a, b, rtol, atol):
    """Trees are compared by index; within a tree by clone_id (clone_mutations
    and children as sets). Every other tree/node field (score, X, x, F_I, ...)
    is deep-compared."""
    msgs = []
    if len(a) != len(b):
        msgs.append(f"sample_trees: count differs ({len(a)} vs {len(b)})")
    for i, (ta, tb) in enumerate(zip(a, b)):
        if not isinstance(ta, dict) or not isinstance(tb, dict):
            msgs.append(f"tree {i}: malformed")
            continue
        for k in sorted((set(ta) | set(tb)) - {"topology"}, key=str):
            if k not in ta or k not in tb:
                msgs.append(f"tree {i} {k}: present in only one document")
            else:
                _deep(ta[k], tb[k], f"tree {i} {k}", rtol, atol, msgs)
        fa, fb = {}, {}
        _flatten_tree(ta.get("topology"), fa, i, msgs, "A")
        _flatten_tree(tb.get("topology"), fb, i, msgs, "B")
        for cid in sorted(set(fa) ^ set(fb), key=str):
            msgs.append(f"tree {i}: clone {cid} present in only one document")
        for cid in sorted(set(fa) & set(fb), key=str):
            _deep(fa[cid], fb[cid], f"tree {i} clone {cid}", rtol, atol, msgs)
    return msgs


_LISTS = ("neoantigens", "mutations", "sample_trees")


def summarize(doc):
    return {k: len(doc[k]) for k in _LISTS if isinstance(doc.get(k), list)}


def compare_input_values(a, b, rtol=1e-9, atol=1e-12, allow_empty=False):
    """Return a list of difference strings (empty list = equal).

    neoantigens[] and mutations[] are order-insensitive (keyed by id);
    sample_trees are compared by index. All other top-level keys are
    deep-compared. A missing list key is a difference; two documents with zero
    neoantigens fail unless allow_empty=True (a broken dedupe/scatter yields that).
    """
    if not isinstance(a, dict) or not isinstance(b, dict):
        return ["top level: document is not a JSON object"]
    msgs = []
    for k in _LISTS:
        for side, d in (("A", a), ("B", b)):
            if not isinstance(d.get(k), list):
                msgs.append(f"{side}: {k} missing or not a list")
    if msgs:
        return msgs
    if not allow_empty and not a["neoantigens"] and not b["neoantigens"]:
        msgs.append("both documents have zero neoantigens (pass allow_empty to accept)")
    msgs += _compare_records("neoantigen", a["neoantigens"], b["neoantigens"], rtol, atol)
    msgs += _compare_records("mutation", a["mutations"], b["mutations"], rtol, atol)
    msgs += _compare_trees(a["sample_trees"], b["sample_trees"], rtol, atol)
    for k in sorted((set(a) | set(b)) - set(_LISTS), key=str):
        if k not in a or k not in b:
            msgs.append(f"{k}: present in only one document")
        else:
            _deep(a[k], b[k], k, rtol, atol, msgs)
    return msgs


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("a")
    ap.add_argument("b")
    ap.add_argument("--rtol", type=float, default=1e-9)
    ap.add_argument("--atol", type=float, default=1e-12)
    ap.add_argument("--allow-empty", action="store_true",
                    help="do not fail when both documents have zero neoantigens")
    args = ap.parse_args(argv)
    da, db = _load(args.a), _load(args.b)
    msgs = compare_input_values(da, db, args.rtol, args.atol, args.allow_empty)
    for m in msgs:
        print(m)
    sa = summarize(da) if isinstance(da, dict) else {}
    sb = summarize(db) if isinstance(db, dict) else {}
    print(f"compared A {sa} B {sb}", file=sys.stderr)
    print(f"{len(msgs)} difference(s)", file=sys.stderr)
    return 1 if msgs else 0


if __name__ == "__main__":
    sys.exit(main())
