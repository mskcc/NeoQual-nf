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
