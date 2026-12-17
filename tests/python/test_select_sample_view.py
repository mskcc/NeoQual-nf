import copy
import gzip
import json
import pathlib
import subprocess
import sys

import pytest

HERE = pathlib.Path(__file__).parent
BIN = HERE.parent.parent / "bin"
sys.path.insert(0, str(BIN))
import select_sample_view as ssv  # noqa: E402

FIX = HERE / "fixtures" / "joint_summ_s2.json"
PER_SAMPLE = ("cellular_prevalence", "cellular_prevalence_std", "phi")


@pytest.fixture
def summ():
    return json.loads(FIX.read_text())


def test_view_picks_index(summ):
    for tree in summ["trees"].values():  # optional keys: injected, not in the real writer's shape
        for pop in tree["populations"].values():
            pop["cellular_prevalence_std"] = [0.01, 0.02]
            pop["phi"] = [0.3, 0.4]
    orig = copy.deepcopy(summ)
    view = ssv.select_view(summ, 1)
    assert summ == orig  # input untouched (deep copy)
    n = 0
    for t, tree in view["trees"].items():
        for c, pop in tree["populations"].items():
            for k in PER_SAMPLE:
                assert pop[k] == [orig["trees"][t]["populations"][c][k][1]]
                n += 1
    assert n == 3 * 4 * 3


def test_llh_and_structure_unchanged(summ):
    view = ssv.select_view(summ, 0)
    for t, tree in view["trees"].items():
        o = summ["trees"][t]
        assert tree["llh"] == o["llh"]
        assert tree["structure"] == o["structure"]
        for k in ("linearity_index", "branching_index", "clustering_index"):
            assert tree[k] == o[k]
        assert set(tree["populations"]) == set(o["populations"])
    assert view["tree_densities"] == summ["tree_densities"]


@pytest.mark.parametrize("bad", [2, -1])
def test_index_out_of_range_raises(summ, bad):
    with pytest.raises(IndexError):
        ssv.select_view(summ, bad)


def test_single_sample_input_index0_is_identity(summ):
    for tree in summ["trees"].values():
        for pop in tree["populations"].values():
            pop["cellular_prevalence"] = pop["cellular_prevalence"][:1]
    assert ssv.select_view(summ, 0) == summ


def test_wrong_length_optional_key_raises(summ):
    pop = summ["trees"]["0"]["populations"]["1"]
    pop["phi"] = [0.3]
    with pytest.raises(IndexError):
        ssv.select_view(summ, 1)


def test_cli_roundtrip_gz(summ, tmp_path):
    src, out = tmp_path / "in.json.gz", tmp_path / "out.json.gz"
    with gzip.open(src, "wt") as f:
        json.dump(summ, f)
    subprocess.run([sys.executable, str(BIN / "select_sample_view.py"),
                    "--summ", str(src), "--index", "1", "--out", str(out)], check=True)
    with gzip.open(out, "rt") as f:
        got = json.load(f)
    assert got == ssv.select_view(summ, 1)


@pytest.mark.parametrize("mutate", ["no_trees", "empty_trees", "no_cp"])
def test_missing_trees_or_cellular_prevalence_raises(summ, mutate):
    if mutate == "no_trees":
        del summ["trees"]
    elif mutate == "empty_trees":
        summ["trees"] = {}
    else:
        del summ["trees"]["0"]["populations"]["1"]["cellular_prevalence"]
    with pytest.raises(ValueError):
        ssv.select_view(summ, 1)
