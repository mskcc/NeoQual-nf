import copy
import gzip
import json
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))
from compare_input_values import compare_input_values  # noqa: E402

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "compare_input_values.py"


def doc():
    return {
        "id": "S",
        "mutations": [
            {"id": "1_100_C_T", "gene": "GA", "missense": 1},
            {"id": "2_200_G_A", "gene": "GB", "missense": 0},
        ],
        "neoantigens": [
            {"id": "n1", "mutation_id": "1_100_C_T", "Gene": "GA", "Kd": 12.5,
             "KdWT": 300.0, "NMD": "False", "sequence": "AAAAAAAAA"},
            {"id": "n2", "mutation_id": "2_200_G_A", "Gene": "GB", "Kd": 55.0,
             "KdWT": 80.0, "NMD": "False", "sequence": "CCCCCCCCC"},
        ],
        "sample_trees": [
            {"score": -1.5, "topology": {"clone_id": 0, "clone_mutations": [], "children": [
                {"clone_id": 1, "clone_mutations": ["a", "b"], "children": []}]}}
        ],
    }


def test_identical_documents_equal():
    assert compare_input_values(doc(), doc()) == []


def test_order_of_neoantigens_does_not_matter():
    b = doc()
    b["neoantigens"].reverse()
    b["mutations"].reverse()
    assert compare_input_values(doc(), b) == []


def test_changed_kd_beyond_tolerance_reported():
    b = doc()
    b["neoantigens"][0]["Kd"] = 12.6
    msgs = compare_input_values(doc(), b)
    assert len(msgs) == 1 and "n1" in msgs[0] and "Kd" in msgs[0]


def test_kd_within_tolerance_equal():
    b = doc()
    b["neoantigens"][0]["Kd"] = 12.5 * (1 + 1e-12)
    assert compare_input_values(doc(), b) == []


def test_missing_neoantigen_reported():
    b = doc()
    del b["neoantigens"][1]
    msgs = compare_input_values(doc(), b)
    assert any("n2" in m and "missing" in m for m in msgs)
    assert compare_input_values(b, doc())  # symmetric


def test_duplicate_id_reported():
    b = doc()
    b["neoantigens"].append(copy.deepcopy(b["neoantigens"][0]))
    msgs = compare_input_values(doc(), b)
    assert any("duplicate" in m and "n1" in m for m in msgs)


def test_non_numeric_exact_and_mutation_change():
    b = doc()
    b["neoantigens"][0]["NMD"] = "True"
    b["mutations"][1]["gene"] = "GX"
    msgs = compare_input_values(doc(), b)
    assert any("n1" in m and "NMD" in m for m in msgs)
    assert any("2_200_G_A" in m and "gene" in m for m in msgs)


def test_missing_field_reported():
    b = doc()
    del b["neoantigens"][0]["KdWT"]
    assert any("KdWT" in m for m in compare_input_values(doc(), b))


def test_tree_clone_mutations_compared_as_sets():
    b = doc()
    b["sample_trees"][0]["topology"]["children"][0]["clone_mutations"] = ["b", "a"]
    assert compare_input_values(doc(), b) == []
    b["sample_trees"][0]["topology"]["children"][0]["clone_mutations"] = ["a", "c"]
    assert any("tree 0" in m for m in compare_input_values(doc(), b))


def test_cli_exit_code(tmp_path):
    a, b, c = tmp_path / "a.json", tmp_path / "b.json.gz", tmp_path / "c.json"
    a.write_text(json.dumps(doc()))
    with gzip.open(b, "wt") as fh:
        json.dump(doc(), fh)
    bad = doc()
    bad["neoantigens"][0]["Kd"] = 99.0
    c.write_text(json.dumps(bad))
    ok = subprocess.run([sys.executable, str(SCRIPT), str(a), str(b)], capture_output=True)
    assert ok.returncode == 0
    ko = subprocess.run([sys.executable, str(SCRIPT), str(a), str(c)], capture_output=True, text=True)
    assert ko.returncode != 0 and "Kd" in ko.stdout


def annotated():
    d = doc()
    d["Effective_N"] = 10.0
    d["TMB"] = 3
    t = d["sample_trees"][0]
    t["X"] = [[0.5, 0.2]]
    t["topology"]["children"][0].update({"x": [0.4, 0.1], "F_I": 1.0, "F_P": 0.5})
    return d


def test_empty_vs_empty_fails_unless_allowed():
    a, b = doc(), doc()
    a["neoantigens"], b["neoantigens"] = [], []
    assert any("zero neoantigens" in m for m in compare_input_values(a, b))
    assert compare_input_values(a, b, allow_empty=True) == []


def test_missing_key_reported_distinct_from_empty():
    b = doc()
    del b["neoantigens"]
    assert any("neoantigens missing" in m for m in compare_input_values(doc(), b))
    c = doc()
    del c["sample_trees"]
    assert any("sample_trees missing" in m for m in compare_input_values(c, c))


def test_node_fitness_difference_reported():
    b = annotated()
    b["sample_trees"][0]["topology"]["children"][0]["F_I"] = 2.0
    msgs = compare_input_values(annotated(), b)
    assert any("F_I" in m for m in msgs)


def test_effective_n_and_toplevel_reported():
    b = annotated()
    b["Effective_N"] = 11.0
    assert any("Effective_N" in m for m in compare_input_values(annotated(), b))
    assert compare_input_values(annotated(), annotated()) == []


def test_node_frequency_difference_reported():
    b = annotated()
    b["sample_trees"][0]["topology"]["children"][0]["x"][1] = 0.3
    assert any("clone 1" in m and "x" in m for m in compare_input_values(annotated(), b))
    c = annotated()
    c["sample_trees"][0]["X"][0][0] = 0.6
    assert any("X" in m for m in compare_input_values(annotated(), c))


def test_bool_vs_int_reported():
    b = doc()
    b["mutations"][0]["missense"] = True
    assert any("missense" in m for m in compare_input_values(doc(), b))


def test_duplicate_clone_id_reported():
    b = doc()
    b["sample_trees"][0]["topology"]["children"].append(
        {"clone_id": 1, "clone_mutations": [], "children": []})
    assert any("duplicate clone_id" in m for m in compare_input_values(doc(), b))


def test_tree_score_difference():
    b = doc()
    b["sample_trees"][0]["score"] = -9.0
    assert any("tree 0 score" in m for m in compare_input_values(doc(), b))


def test_non_dict_and_bad_ids_do_not_crash():
    assert compare_input_values([], doc())
    b = doc()
    b["neoantigens"].append({"id": None})
    b["neoantigens"].append({"id": ["x"]})
    b["neoantigens"].append("junk")
    assert len([m for m in compare_input_values(doc(), b) if "usable id" in m]) == 3


def test_cli_mutation_only_difference_and_gz_diff(tmp_path):
    bad = doc()
    bad["mutations"][0]["gene"] = "ZZ"
    a, b = tmp_path / "a.json", tmp_path / "b.json.gz"
    a.write_text(json.dumps(doc()))
    with gzip.open(b, "wt") as fh:
        json.dump(bad, fh)
    r = subprocess.run([sys.executable, str(SCRIPT), str(a), str(b)], capture_output=True, text=True)
    assert r.returncode == 1 and "1_100_C_T" in r.stdout and "gene" in r.stdout
    assert "neoantigens" in r.stderr  # compared counts


def test_cli_non_dict_clean_error(tmp_path):
    a = tmp_path / "a.json"
    a.write_text("[1]")
    r = subprocess.run([sys.executable, str(SCRIPT), str(a), str(a)], capture_output=True, text=True)
    assert r.returncode == 1 and "Traceback" not in r.stderr
