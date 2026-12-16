import copy
import gzip
import json
import pathlib
import subprocess
import sys

import pytest

HERE = pathlib.Path(__file__).parent
BIN = HERE.parent.parent / "bin"
FIX = HERE / "fixtures" / "view_ssm"
sys.path.insert(0, str(BIN))
import view_ssm_metrics as vm  # noqa: E402

# Tree: root 0 -> 1 -> {2, 3}. Joint num_ssms: clone1=10, clone2=14, clone3=3 (root has 0).
JOINT = {"1": 10, "2": 14, "3": 3}


STRUCT = {"0": [1], "1": [2, 3], "2": [], "3": []}


def make_summ(joint=JOINT, llhs=(-1.0,), structure=STRUCT):
    trees = {}
    for i, llh in enumerate(llhs):
        pops = {"0": {"num_ssms": 0}}
        pops.update({c: {"num_ssms": n} for c, n in joint.items()})
        trees[str(i)] = {"llh": llh, "populations": pops, "structure": structure}
    return {"trees": trees}


def make_input(kept, root_muts=0):
    """kept: {clone_id: number of surviving mutations}; tree 0 -> 1 -> {2, 3}."""
    def node(cid, children):
        n = kept.get(cid, 0) if cid else root_muts
        return {"clone_id": cid, "clone_mutations": [f"m{cid}_{i}" for i in range(n)], "children": children}
    topo = node(0, [node(1, [node(2, []), node(3, [])])])
    return {"sample_trees": [{"topology": topo}]}


def test_no_drop_all_zero():
    m = vm.view_ssm_metrics(make_summ(), make_input({1: 10, 2: 14, 3: 3}))
    assert m == {"n_ssm_joint": 27, "n_ssm_kept": 27, "n_ssm_dropped": 0,
                 "frac_ssm_dropped": 0.0, "n_clones_emptied": 0, "n_clones_partial": 0}


def test_partial_drop_counts():
    m = vm.view_ssm_metrics(make_summ(), make_input({1: 10, 2: 11, 3: 3}))
    assert (m["n_ssm_dropped"], m["n_clones_partial"], m["n_clones_emptied"]) == (3, 1, 0)
    assert m["frac_ssm_dropped"] == pytest.approx(3 / 27, abs=1e-4)


def test_emptied_clone_counted_even_if_parent_has_mutations():
    # parent (clone 1) keeps all its mutations, child clone 3 loses every one: it is emptied
    # although TMB-style "no mutations in this node" logic is blind to a parent's mutations.
    m = vm.view_ssm_metrics(make_summ(), make_input({1: 10, 2: 14, 3: 0}))
    assert m["n_clones_emptied"] == 1
    assert m["n_clones_partial"] == 0
    assert m["n_ssm_dropped"] == 3


def test_root_excluded():
    # root mutations in the input must not count as kept, and root is never emptied/partial
    m = vm.view_ssm_metrics(make_summ(), make_input({1: 10, 2: 14, 3: 3}, root_muts=5))
    assert m["n_ssm_kept"] == 27 and m["n_ssm_dropped"] == 0


def test_clone_without_joint_ssms_is_not_emptied():
    m = vm.view_ssm_metrics(make_summ({"1": 10, "2": 14, "3": 0}), make_input({1: 10, 2: 14, 3: 0}))
    assert m["n_clones_emptied"] == 0 and m["n_ssm_dropped"] == 0


def test_more_kept_than_joint_raises():
    with pytest.raises(ValueError, match="more mutations"):
        vm.view_ssm_metrics(make_summ(), make_input({1: 10, 2: 15, 3: 3}))


def test_missing_clone_in_input_raises():
    summ = make_summ({"1": 10, "2": 14, "3": 3, "4": 2})
    with pytest.raises(ValueError, match="clone 4"):
        vm.view_ssm_metrics(summ, make_input({1: 10, 2: 14, 3: 3}))


def test_clone_in_input_missing_from_summ_raises():
    summ = make_summ({"1": 10, "2": 14})
    with pytest.raises(ValueError, match="clone 3"):
        vm.view_ssm_metrics(summ, make_input({1: 10, 2: 14, 3: 3}))


def test_missing_keys_raise():
    inp = make_input({1: 10, 2: 14, 3: 3})
    del inp["sample_trees"][0]["topology"]["children"][0]["clone_mutations"]
    with pytest.raises(ValueError, match="clone_mutations"):
        vm.view_ssm_metrics(make_summ(), inp)
    summ = make_summ()
    del summ["trees"]["0"]["populations"]["1"]["num_ssms"]
    with pytest.raises(ValueError, match="num_ssms"):
        vm.view_ssm_metrics(summ, make_input({1: 10, 2: 14, 3: 3}))
    with pytest.raises(ValueError, match="sample_trees"):
        vm.view_ssm_metrics(make_summ(), {})


def test_zero_joint_gives_nan_fraction_not_zero():
    m = vm.view_ssm_metrics(make_summ({"1": 0, "2": 0, "3": 0}), make_input({}))
    assert m["frac_ssm_dropped"] == "NA"


def test_different_tree_same_clone_ids_raises():
    # same clone ids {1,2,3}, but summ's tree is 0 -> 1 -> 2 -> 3 (a chain), the input's is 0 -> 1 -> {2, 3}
    chain = {"0": [1], "1": [2], "2": [3], "3": []}
    with pytest.raises(ValueError, match="matches no top-llh summ tree"):
        vm.view_ssm_metrics(make_summ(structure=chain), make_input({1: 10, 2: 14, 3: 3}))


def test_matching_tree_passes_with_score():
    inp = make_input({1: 10, 2: 14, 3: 3})
    inp["sample_trees"][0]["score"] = -1.0
    assert vm.view_ssm_metrics(make_summ(), inp)["n_ssm_dropped"] == 0


def test_score_mismatch_raises():
    inp = make_input({1: 10, 2: 14, 3: 3})
    inp["sample_trees"][0]["score"] = -9.0
    with pytest.raises(ValueError, match="score"):
        vm.view_ssm_metrics(make_summ(), inp)


def test_llh_tie_takes_tree_matching_input_lowest_key_first():
    chain = {"0": [1], "1": [2], "2": [3], "3": []}
    summ = make_summ(llhs=(-1.0, -1.0))
    summ["trees"]["0"]["structure"] = chain      # tie: lowest key 0 does not match, key 1 does
    summ["trees"]["1"]["populations"]["3"]["num_ssms"] = 4
    m = vm.view_ssm_metrics(summ, make_input({1: 10, 2: 14, 3: 3}))
    assert m["n_ssm_joint"] == 28
    # both tied trees match: the lowest key (0) is used, deterministically
    summ["trees"]["0"]["structure"] = STRUCT
    assert vm.view_ssm_metrics(summ, make_input({1: 10, 2: 14, 3: 3}))["n_ssm_joint"] == 27


def test_top_tree_is_highest_llh():
    # input tree 0 is the top-llh tree; summ tree "1" is the better one here
    summ = make_summ(llhs=(-5.0, -1.0))
    summ["trees"]["1"]["populations"]["3"]["num_ssms"] = 5
    m = vm.view_ssm_metrics(summ, make_input({1: 10, 2: 14, 3: 3}))
    assert m["n_ssm_joint"] == 29 and m["n_ssm_dropped"] == 2


def run_cli(tmp_path, summ, inp, *flags):
    s, i, o = tmp_path / "s.json.gz", tmp_path / "v_input.json", tmp_path / "m.tsv"
    with gzip.open(s, "wt") as f:
        json.dump(summ, f)
    i.write_text(json.dumps(inp))
    r = subprocess.run([sys.executable, str(BIN / "view_ssm_metrics.py"), "--summ", str(s),
                        "--input", str(i), "--out", str(o), *flags], capture_output=True, text=True)
    return r, o


def test_cli_writes_tsv_header_and_row(tmp_path):
    r, o = run_cli(tmp_path, make_summ(), make_input({1: 10, 2: 14, 3: 0}))
    assert r.returncode == 0, r.stderr
    head, row = o.read_text().splitlines()
    assert head.split("\t") == ["n_ssm_joint", "n_ssm_kept", "n_ssm_dropped", "frac_ssm_dropped",
                                "n_clones_emptied", "n_clones_partial"]
    assert row.split("\t")[:3] == ["27", "24", "3"]


def test_fail_on_drop_exits_nonzero(tmp_path):
    r, o = run_cli(tmp_path, make_summ(), make_input({1: 10, 2: 14, 3: 0}), "--fail-on-drop")
    assert r.returncode != 0
    assert "dropped" in r.stderr
    assert o.exists()  # metrics are still written for diagnosis


def test_fail_on_drop_passes_without_drop(tmp_path):
    r, _ = run_cli(tmp_path, make_summ(), make_input({1: 10, 2: 14, 3: 3}), "--fail-on-drop")
    assert r.returncode == 0, r.stderr


@pytest.mark.parametrize("name,joint,kept,dropped,emptied,partial", [
    ("view_a", 27, 24, 3, 0, 1),
    ("view_b", 27, 24, 3, 1, 0),
    ("union_a", 27, 27, 0, 0, 0),
    ("union_b", 27, 27, 0, 0, 0),
])
def test_synthetic_fixture_views(name, joint, kept, dropped, emptied, partial):
    summ = json.loads((FIX / f"{name}.summ.json").read_text())
    inp = json.loads((FIX / f"{name}_input.json").read_text())
    m = vm.view_ssm_metrics(summ, inp)
    assert (m["n_ssm_joint"], m["n_ssm_kept"], m["n_ssm_dropped"], m["n_clones_emptied"],
            m["n_clones_partial"]) == (joint, kept, dropped, emptied, partial)


def test_neoedit_pair_no_longer_emits_empty_clone_columns():
    import neoedit_pair as nep
    assert not hasattr(nep, "count_empty_clones")
    assert "n_empty_clones" not in (BIN / "neoedit_pair.py").read_text()
