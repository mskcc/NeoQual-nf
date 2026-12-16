#!/usr/bin/env python3
"""Compare the computed VALUES of two *_input.json documents.

Row order and raw bytes are ignored. neoantigens[] and mutations[] are keyed by
"id"; every field of a record is compared (numbers with rtol/atol, everything
else exactly). Duplicate ids inside one document are reported. sample_trees are
compared per tree index: score numerically, and per clone_id the set of
clone_mutations and the set of child clone_ids.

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


def _same(x, y, rtol, atol):
    if _is_num(x) and _is_num(y):
        if math.isnan(x) or math.isnan(y):
            return math.isnan(x) and math.isnan(y)
        return math.isclose(x, y, rel_tol=rtol, abs_tol=atol)
    return x == y


def _index(records, name, msgs):
    out = {}
    for rec in records or []:
        rid = rec.get("id") if isinstance(rec, dict) else None
        if rid is None:
            msgs.append(f"{name}: record without id")
            continue
        if rid in out:
            msgs.append(f"{name} {rid}: duplicate id")
            continue
        out[rid] = rec
    return out


def _compare_records(name, a, b, rtol, atol):
    msgs = []
    ia = _index(a, f"A {name}", msgs)
    ib = _index(b, f"B {name}", msgs)
    for rid in sorted(set(ia) - set(ib)):
        msgs.append(f"{name} {rid}: missing in B")
    for rid in sorted(set(ib) - set(ia)):
        msgs.append(f"{name} {rid}: missing in A")
    for rid in sorted(set(ia) & set(ib)):
        ra, rb = ia[rid], ib[rid]
        for field in sorted(set(ra) | set(rb)):
            if field not in ra or field not in rb:
                msgs.append(f"{name} {rid}: field {field} present in only one document")
            elif not _same(ra[field], rb[field], rtol, atol):
                msgs.append(f"{name} {rid}: field {field} differs")
    return msgs


def _flatten_tree(node, out):
    out[node.get("clone_id")] = (
        frozenset(node.get("clone_mutations") or []),
        frozenset(c.get("clone_id") for c in node.get("children") or []),
    )
    for child in node.get("children") or []:
        _flatten_tree(child, out)


def _compare_trees(a, b, rtol, atol):
    msgs = []
    a, b = a or [], b or []
    if len(a) != len(b):
        msgs.append(f"sample_trees: count differs ({len(a)} vs {len(b)})")
    for i, (ta, tb) in enumerate(zip(a, b)):
        if not _same(ta.get("score"), tb.get("score"), rtol, atol):
            msgs.append(f"tree {i}: score differs")
        fa, fb = {}, {}
        _flatten_tree(ta.get("topology") or {}, fa)
        _flatten_tree(tb.get("topology") or {}, fb)
        for cid in sorted(set(fa) ^ set(fb), key=str):
            msgs.append(f"tree {i}: clone {cid} present in only one document")
        for cid in sorted(set(fa) & set(fb), key=str):
            if fa[cid][0] != fb[cid][0]:
                msgs.append(f"tree {i}: clone {cid} clone_mutations differ")
            if fa[cid][1] != fb[cid][1]:
                msgs.append(f"tree {i}: clone {cid} children differ")
    return msgs


def compare_input_values(a, b, rtol=1e-9, atol=1e-12):
    msgs = []
    msgs += _compare_records("neoantigen", a.get("neoantigens"), b.get("neoantigens"), rtol, atol)
    msgs += _compare_records("mutation", a.get("mutations"), b.get("mutations"), rtol, atol)
    msgs += _compare_trees(a.get("sample_trees"), b.get("sample_trees"), rtol, atol)
    return msgs


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("a")
    ap.add_argument("b")
    ap.add_argument("--rtol", type=float, default=1e-9)
    ap.add_argument("--atol", type=float, default=1e-12)
    args = ap.parse_args(argv)
    msgs = compare_input_values(_load(args.a), _load(args.b), args.rtol, args.atol)
    for m in msgs:
        print(m)
    print(f"{len(msgs)} difference(s)", file=sys.stderr)
    return 1 if msgs else 0


if __name__ == "__main__":
    sys.exit(main())
