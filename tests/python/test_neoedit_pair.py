import copy
import json
import math
import pathlib
import sys

import pytest

HERE = pathlib.Path(__file__).parent
sys.path.insert(0, str(HERE.parent.parent / "bin"))
import neoedit_pair as nep  # noqa: E402

FIX = HERE / "fixtures" / "ref_pair"


@pytest.fixture
def ref():
    prim = json.loads((FIX / "prim.json").read_text())
    rec = json.loads((FIX / "rec.json").read_text())
    exp = json.loads((FIX / "expected.json").read_text())
    return prim, rec, exp


def _nodes(tree):
    st = [tree["topology"]]
    while st:
        n = st.pop()
        st.extend(n.get("children", []))
        yield n


def _node(cid, X, x, children=(), F_I=0.0, F_P=0.0):
    return {"clone_id": cid, "X": X, "x": x, "F_I": F_I, "F_P": F_P, "children": list(children)}


def _json(trees, N=100.0):
    return {"Effective_N": N, "sample_trees": [{"topology": t, "score": s} for t, s in trees]}


def _flat_pair(prim_X, rec_X, scores=(0.0,)):
    """Root with one child per entry; x = X (leaves), root x = 0."""
    def mk(Xs):
        kids = [_node(i + 1, X, X) for i, X in enumerate(Xs)]
        return _node(0, 1.0, 0.0, kids)
    return (_json([(mk(prim_X), s) for s in scores]), _json([(mk(rec_X), s) for s in scores]))


def test_tilde_x_matches_reference(ref):
    prim, rec, exp = ref
    for j in (prim, rec):  # kill check: the stored reference values must not leak through
        for t in j["sample_trees"]:
            for n in _nodes(t):
                n["tilde_x"] = -99.0
    n_new = nep.set_tilde_x(prim, rec)
    assert n_new >= 1  # fixture includes at least one new clone, else the test is vacuous
    for j, key in ((prim, "tilde_x_prim"), (rec, "tilde_x_rec")):
        assert len(j["sample_trees"]) == len(exp[key])
        for t, e in zip(j["sample_trees"], exp[key]):
            got = {str(n["clone_id"]): n["tilde_x"] for n in _nodes(t)}
            assert got.keys() == e.keys()
            for k in e:
                assert got[k] == pytest.approx(e[k], abs=1e-6)


def test_cutoff_is_strict():
    # clone 1: X_prim exactly 0.03 -> not new; clone 2: just below -> new
    prim, rec = _flat_pair([0.03, 0.0299, 0.5], [0.4, 0.4, 0.2])
    assert nep.set_tilde_x(prim, rec) == 1
    kids = {n["clone_id"]: n for n in _nodes(prim["sample_trees"][0])}
    assert kids[2]["tilde_x"] == 0.0
    assert kids[1]["tilde_x"] > 0.0
    assert kids[1]["tilde_x"] + kids[3]["tilde_x"] == pytest.approx(1.0)


def test_no_new_clones_is_plain_renormalisation():
    prim, rec = _flat_pair([0.2, 0.3, 0.1], [0.1, 0.5, 0.2])
    assert nep.set_tilde_x(prim, rec) == 0
    for j, Xs in ((prim, [0.2, 0.3, 0.1]), (rec, [0.1, 0.5, 0.2])):
        by = {n["clone_id"]: n["tilde_x"] for n in _nodes(j["sample_trees"][0])}
        assert by[0] == 0.0
        for i, X in enumerate(Xs):
            assert by[i + 1] == pytest.approx(X / sum(Xs))


def test_all_nonroot_new_raises():
    prim, rec = _flat_pair([0.01, 0.02], [0.4, 0.5])
    with pytest.raises(ValueError, match="no non-new clones"):
        nep.set_tilde_x(prim, rec)


def test_all_nonroot_new_raises_even_with_root_x():
    # Review focus 4: the root keeping x > 0 must not hide "every non-root clone is new"
    # (renormalising onto the root alone would silently give tilde_x = 1 for the root).
    prim, rec = _flat_pair([0.01, 0.02], [0.4, 0.5])
    for j in (prim, rec):
        root = j["sample_trees"][0]["topology"]
        root["x"] = 0.97 if j is prim else 0.1
    assert prim["sample_trees"][0]["topology"]["x"] > 0
    with pytest.raises(ValueError, match="no non-new clones"):
        nep.set_tilde_x(prim, rec)


def test_check_pair_rejects_permuted_topology():
    # Same clone ids and an x/X bookkeeping that adds up in both views: the only difference
    # is that clone 2 hangs off clone 1 in the primary and off the root in the later view.
    # Nothing but the parent/child comparison can catch this.
    prim = _json([(_node(0, 1.0, 0.4, [_node(1, 0.6, 0.3, [_node(2, 0.3, 0.3)])]), 0.0)])
    rec = _json([(_node(0, 1.0, 0.1, [_node(1, 0.6, 0.6), _node(2, 0.3, 0.3)]), 0.0)])
    nep.check_pair(prim, prim)   # each view satisfies x = X - sum(child X) on its own
    nep.check_pair(rec, rec)
    with pytest.raises(ValueError, match="topology differs"):
        nep.check_pair(prim, rec)


def test_check_pair_accepts_reference(ref):
    prim, rec, _ = ref
    nep.check_pair(prim, rec)


def test_check_pair_rejects_score_mismatch(ref):
    prim, rec, _ = ref
    rec["sample_trees"][1]["score"] += 1.0
    with pytest.raises(ValueError, match="score"):
        nep.check_pair(prim, rec)


def test_check_pair_rejects_tree_count_mismatch(ref):
    prim, rec, _ = ref
    rec["sample_trees"].pop()
    with pytest.raises(ValueError, match="tree"):
        nep.check_pair(prim, rec)


def test_check_pair_rejects_clone_id_mismatch(ref):
    prim, rec, _ = ref
    next(n for n in _nodes(rec["sample_trees"][0]) if n["clone_id"] == 3)["clone_id"] = 99
    with pytest.raises(ValueError, match="clone"):
        nep.check_pair(prim, rec)


def test_step3_filters():
    prim_kids = [_node(1, 0.02, 0.02), _node(2, 0.05, 0.05), _node(3, 0.10, 0.10)]
    rec_kids = [_node(1, 0.5, 0.5), _node(2, 0.01, 0.01), _node(3, 0.01, 0.01)]
    prim = _json([(_node(0, 1.0, 0.0, prim_kids), 0.0)])
    rec = _json([(_node(0, 1.0, 0.0, rec_kids), 0.0)])
    tab = nep.step3_table(prim, rec, {"Sigma_I": 0.0, "Sigma_P": 0.0})
    assert list(tab.columns) == ["clone", "X_prim", "X_rec", "X_pred", "fitness", "obs_ratio", "model_ratio"]
    # root is excluded (obs_ratio = model_ratio = 1 by construction); only clone 3 survives
    assert list(tab.clone) == [3]
    assert tab.loc[tab.clone == 3, "obs_ratio"].iloc[0] == pytest.approx(0.01 / 0.10)


def test_step3_model_ratio_uses_x_not_tilde_x():
    prim_kids = [_node(1, 0.5, 0.5), _node(2, 0.5, 0.5)]
    rec_kids = [_node(1, 0.5, 0.5), _node(2, 0.5, 0.5)]
    prim = _json([(_node(0, 1.0, 0.0, prim_kids), 0.0)])
    rec = _json([(_node(0, 1.0, 0.0, rec_kids), 0.0)])
    for k in prim["sample_trees"][0]["topology"]["children"]:
        k["tilde_x"] = 0.0  # must be ignored by step 3
    tab = nep.step3_table(prim, rec, {"Sigma_I": 0.0, "Sigma_P": 0.0})
    assert tab.X_pred.tolist() == pytest.approx([0.5, 0.5])


def _published_delta_ll(prim, rec, w):
    p, r = copy.deepcopy(prim), copy.deepcopy(rec)
    nep.set_tilde_x(p, r)
    nep.predict_tilde_x(p, w)
    N = rec["Effective_N"]
    return (-N * nep.KL_prediction(p, r) - math.log(N)) - (-N * nep.KL_null(p, r))


@pytest.mark.slow
def test_step4_with_published_weights(ref):
    prim, rec, exp = ref
    w = {"Sigma_I": exp["Sigma_I"], "Sigma_P": exp["Sigma_P"]}
    pub = _published_delta_ll(prim, rec, w)
    res = nep.fit_step4(prim, rec, seed=0)
    assert set(res) >= {"Sigma_I", "Sigma_P", "KL_prediction", "KL_null", "N_eff", "delta_ll",
                        "n_trees", "n_clones_new"}
    assert res["N_eff"] == pytest.approx(exp["Effective_N"])
    assert res["n_trees"] == len(prim["sample_trees"])
    assert all(-1e-6 <= res[k] <= 10.0 + 1e-6 for k in ("Sigma_I", "Sigma_P"))  # SLSQP tolerance
    assert res["delta_ll"] >= pub - max(0.5, 0.01 * abs(pub))
    N = res["N_eff"]
    assert res["delta_ll"] == pytest.approx((-N * res["KL_prediction"] - math.log(N)) + N * res["KL_null"])


def test_step3_table_does_not_mutate_inputs(ref):
    prim, rec, _ = ref
    before = copy.deepcopy((prim, rec))
    nep.step3_table(prim, rec, {"Sigma_I": 1.0, "Sigma_P": 0.0})
    assert (prim, rec) == before


def test_cli_writes_outputs(tmp_path, monkeypatch):
    monkeypatch.setattr(nep, "optimize_weights", lambda p, r, seed=0: {"Sigma_I": 1.0, "Sigma_P": 0.5})
    pre = tmp_path / "out"
    rc = nep.main(["--primary", str(FIX / "prim.json"), "--later", str(FIX / "rec.json"),
                   "--engine", "python", "--prefix", str(pre)])
    assert rc == 0
    s4 = json.loads((tmp_path / "out.step4.json").read_text())
    assert s4["engine"] == "python" and s4["Sigma_I"] == 1.0
    assert (tmp_path / "out.step3_clones.tsv").read_text().startswith("clone\tX_prim\tX_rec")
    for name in ("primary", "later"):
        j = json.loads((tmp_path / f"out.{name}.tilde.json").read_text())
        assert all("predicted_x" not in n for t in j["sample_trees"] for n in _nodes(t))
        assert all("tilde_x" in n for t in j["sample_trees"] for n in _nodes(t))


@pytest.mark.parametrize("bad", [None, 0, -5.0])
def test_fit_step4_requires_positive_effective_n(ref, bad):
    prim, rec, _ = ref
    if bad is None:
        del rec["Effective_N"]
    else:
        rec["Effective_N"] = bad
    with pytest.raises(ValueError, match="Effective_N"):
        nep.fit_step4(prim, rec)


def test_count_empty_clones_counts_non_root_tmb_zero(ref):
    prim, _rec, _ = ref
    before = nep.count_empty_clones(prim)
    kids = prim["sample_trees"][0]["topology"]["children"]
    kids[0]["TMB"] = 0
    assert nep.count_empty_clones(prim) == before + 1
    # the root is never counted, even though its TMB is 0 by construction
    assert prim["sample_trees"][0]["topology"]["TMB"] == 0


def test_count_empty_clones_raises_on_missing_tmb(ref):
    prim, _rec, _ = ref
    del prim["sample_trees"][0]["topology"]["children"][0]["TMB"]
    with pytest.raises(ValueError, match="no TMB"):
        nep.count_empty_clones(prim)


def test_fit_step4_reports_empty_clone_counts_and_clamps_sigma_p(ref):
    prim, rec, _ = ref
    rec["sample_trees"][0]["topology"]["children"][0]["TMB"] = 0
    res = nep.fit_step4(prim, rec)
    assert res["n_empty_clones_primary"] == nep.count_empty_clones(prim)
    assert res["n_empty_clones_later"] == nep.count_empty_clones(rec)
    assert res["n_empty_clones_later"] >= 1
    assert 0.0 <= res["Sigma_P"] <= 10.0
    assert 0.0 <= res["Sigma_I"] <= 10.0
