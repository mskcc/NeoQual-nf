"""Per-tumor neoantigen outputs in patient-level mode (Option B).

Fixtures: the synthetic 2-tumor joint fit of
docs/superpowers/notes/2026-12-16-dual-mode-counts-and-netmhc-reuse.md §1.5 -- 27 union SSMs,
24 per tumor (3 private each), clones 0 -> 1 -> {2,3}, 3 trees. `union_t{1,2}_input.json` and
`sample_t{1,2}_input.json` are REAL output of the pinned generate_input 1.6.1 (runs C/D and A/B
of the note); `t{1,2}.maf` and `union.maf` are its inputs. The annotated JSON and the
convertannotjson TSV are derived in-test by fixtures/per_tumor/mini_fitness.py.

Each kill-check of the note's §1.5 table is a test here: K1 cross-tumor filter
(test_cross_tumor_filter_differs_by_private_count), K2 truncated MAF
(test_truncated_maf_drops_exactly_its_rows), K3 header-only MAF (test_header_only_maf_raises),
K4 unknown tumor key (test_unknown_tumor_key_raises). K3/K4 reported a clean `0` in the
prototype; here they must raise.
"""
import json
import pathlib
import subprocess
import sys

import pytest

HERE = pathlib.Path(__file__).parent
BIN = HERE.parent.parent / "bin"
FIX = HERE / "fixtures" / "per_tumor"
sys.path.insert(0, str(BIN))
sys.path.insert(0, str(FIX))
import mini_fitness  # noqa: E402
import per_tumor_counts as ptc  # noqa: E402

CONVERTANNOTJSON_COLUMNS = [
    "id", "mutation_id", "Gene", "HLA_gene_id", "sequence", "WT_sequence", "mutated_position",
    "Kd", "KdWT", "R", "logC", "logA", "quality", "NMD", "git_branch",
]
TREE_NODE_COLUMNS = [
    "sample_id", "tree_idx", "clone_id", "parent", "X", "x", "TMB", "neoantigen_load", "NA_Mut",
    "F_I", "F_P", "neoantigen_load_called", "NA_Mut_called",
]


@pytest.fixture
def view(tmp_path):
    """Union view of tumor t1: annotated JSON + union neoantigens.tsv + both tumors' id sets."""
    annotated = mini_fitness.write_pair(
        FIX / "union_t1_input.json", tmp_path / "t1_annotated.json", tmp_path / "union.tsv"
    )
    return {
        "annotated": annotated,
        "annotated_path": tmp_path / "t1_annotated.json",
        "input_path": FIX / "union_t1_input.json",
        "tsv": tmp_path / "union.tsv",
        "called": {"t1": ptc.called_ids(FIX / "t1.maf"), "t2": ptc.called_ids(FIX / "t2.maf")},
    }


def _sample_level_tsv(tmp_path, tumor):
    out = tmp_path / f"sample_{tumor}.tsv"
    mini_fitness.write_pair(FIX / f"sample_{tumor}_input.json", tmp_path / f"{tumor}_ann.json", out)
    return out


def _ids(tsv_path):
    lines = pathlib.Path(tsv_path).read_text().splitlines()
    return {ln.split("\t")[0] for ln in lines[1:]}


def _truncate_maf(src, dest, n_rows):
    lines = pathlib.Path(src).read_text().splitlines()
    pathlib.Path(dest).write_text("\n".join(lines[: len(lines) - n_rows]) + "\n")


# --- the equality result the design rests on -------------------------------------------------

def test_filtered_union_equals_sample_level_ids(tmp_path, view):
    """The union view filtered to what t1 called == the sample-level run on t1's own MAF."""
    out = tmp_path / "t1.neoantigens.tsv"
    ptc.filter_neoantigens_tsv(view["tsv"], view["called"]["t1"], out)
    assert _ids(out) == _ids(_sample_level_tsv(tmp_path, "t1"))
    assert len(_ids(out)) == 24


def test_private_neoantigens_only_in_owner(tmp_path, view):
    """A variant only t1 called yields neoantigens in t1's file and in no other tumor's."""
    t1_out, t2_out = tmp_path / "t1.tsv", tmp_path / "t2.tsv"
    ptc.filter_neoantigens_tsv(view["tsv"], view["called"]["t1"], t1_out)
    ptc.filter_neoantigens_tsv(view["tsv"], view["called"]["t2"], t2_out)
    private_t1 = view["called"]["t1"]["neoantigen_keys"] - view["called"]["t2"]["neoantigen_keys"]
    assert len(private_t1) == 3
    rows = {r["id"]: r for r in ptc.read_neoantigens_tsv(view["tsv"])[1]}
    owned = {i for i, r in rows.items() if r["mutation_id"] in private_t1}
    assert owned <= _ids(t1_out)
    assert owned.isdisjoint(_ids(t2_out))


def test_cross_tumor_filter_differs_by_private_count(tmp_path, view):
    """K1: filtering t1's view for t2 must differ from the sample-level t1 set by 3 + 3."""
    cross = tmp_path / "cross.tsv"
    ptc.filter_neoantigens_tsv(view["tsv"], view["called"]["t2"], cross)
    sample_t1 = _ids(_sample_level_tsv(tmp_path, "t1"))
    assert _ids(cross) != sample_t1
    assert len(_ids(cross) ^ sample_t1) == 6


def test_truncated_maf_drops_exactly_its_rows(tmp_path, view):
    """K2: two fewer MAF rows -> exactly two fewer called variants and their neoantigens."""
    trunc = tmp_path / "t1_trunc.maf"
    _truncate_maf(FIX / "t1.maf", trunc, 2)
    full, cut = view["called"]["t1"], ptc.called_ids(trunc)
    assert len(full["mutation_ids"]) - len(cut["mutation_ids"]) == 2
    out_full, out_cut = tmp_path / "full.tsv", tmp_path / "cut.tsv"
    ptc.filter_neoantigens_tsv(view["tsv"], full, out_full)
    ptc.filter_neoantigens_tsv(view["tsv"], cut, out_cut)
    dropped = full["neoantigen_keys"] - cut["neoantigen_keys"]
    rows = ptc.read_neoantigens_tsv(view["tsv"])[1]
    assert len(_ids(out_full)) - len(_ids(out_cut)) == sum(
        1 for r in rows if r["mutation_id"] in dropped
    )


# --- kill checks that must raise, never report 0 ----------------------------------------------

def test_header_only_maf_raises(tmp_path):
    """K3: the prototype reported 0 called variants for a header-only MAF."""
    empty = tmp_path / "empty.maf"
    lines = (FIX / "t1.maf").read_text().splitlines()
    empty.write_text("\n".join(lines[:2]) + "\n")
    with pytest.raises(ValueError, match="no data rows"):
        ptc.called_ids(empty)


def test_unknown_tumor_key_raises(tmp_path, view):
    """K4: the prototype reported 0 for a tumor key absent from the supplied MAFs."""
    with pytest.raises(ValueError, match="not among the supplied tumors"):
        ptc.per_tumor_counts(
            tumor="t_nonexistent",
            called_by_tumor=view["called"],
            input_json=view["input_path"],
            neoantigens_tsv=view["tsv"],
        )


def test_unresolvable_neoantigen_mutation_id_raises(tmp_path, view):
    """A neoantigen whose variant is in no tumor's MAF means the union lost a variant."""
    header, rows = ptc.read_neoantigens_tsv(view["tsv"])
    rows[0]["mutation_id"] = "99_1_X_Y"
    doctored = tmp_path / "doctored.tsv"
    ptc.write_neoantigens_tsv(doctored, header, rows)
    with pytest.raises(ValueError, match="in no tumor's MAF"):
        ptc.check_resolvable(doctored, view["called"])


def test_duplicate_neoantigen_ids_raise(tmp_path, view):
    header, rows = ptc.read_neoantigens_tsv(view["tsv"])
    dup = tmp_path / "dup.tsv"
    ptc.write_neoantigens_tsv(dup, header, rows + [rows[0]])
    with pytest.raises(ValueError, match="duplicate"):
        ptc.read_neoantigens_tsv(dup)


# --- the two id spellings of 1.6.1 --------------------------------------------------------------

DEL_MAF = (
    "#version 2.4\n"
    "Hugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tVariant_Classification\t"
    "Variant_Type\tReference_Allele\tTumor_Seq_Allele1\tTumor_Seq_Allele2\tFeature\n"
    "GENEA\t1\t1000000\t1000000\tMissense_Mutation\tSNP\tC\tC\tT\tENST1\n"
    "GENEB\t2\t2000100\t2000102\tFrame_Shift_Del\tDEL\tAGG\tAGG\t-\tENST2\n"
    "GENEC\t3\t3000000\t3000001\tFrame_Shift_Ins\tINS\t-\t-\tTT\tENST3\n"
)


def test_deletion_id_spelling_both_matched(tmp_path):
    """mutations[].id is Start, neoantigens[].mutation_id is Start-1, for a DEL in 1.6.1.

    Each field must be matched against its own set: the mutation id against `mutation_ids`,
    the neoantigen's mutation_id against `neoantigen_keys`.
    """
    maf = tmp_path / "del.maf"
    maf.write_text(DEL_MAF)
    called = ptc.called_ids(maf)
    assert "2_2000100_AGG_D" in called["mutation_ids"]
    assert "2_2000099_AGG_D" in called["neoantigen_keys"]
    assert "2_2000100_AGG_D" not in called["neoantigen_keys"]
    # SNP and INS have one spelling only, in both sets.
    assert {"1_1000000_C_T", "3_3000000_I_TT"} <= called["mutation_ids"] & called["neoantigen_keys"]

    tsv = tmp_path / "u.tsv"
    header = list(CONVERTANNOTJSON_COLUMNS)
    rows = [
        dict.fromkeys(header[:-1], ""),
        dict.fromkeys(header[:-1], ""),
    ]
    rows[0].update(id="neo_snp", mutation_id="1_1000000_C_T")
    rows[1].update(id="neo_del", mutation_id="2_2000099_AGG_D")
    ptc.write_neoantigens_tsv(tsv, header, rows)
    out = tmp_path / "f.tsv"
    ptc.filter_neoantigens_tsv(tsv, called, out)
    assert _ids(out) == {"neo_snp", "neo_del"}


def test_real_maf_fixtures_del_spelling_and_overlap():
    """The real-shaped two-tumor MAFs: both spellings built, and the tumors genuinely differ.

    tests/fixtures/multisample/s1.maf carries literal `""` cells in 267 rows (s2.maf has true
    empties); they sit in annotation columns, never in the id fields, and `_clean` would absorb
    them anyway, so the committed fixtures are read unmodified.
    """
    mult = HERE.parent / "fixtures" / "multisample"
    s1, s2 = ptc.called_ids(mult / "s1.maf"), ptc.called_ids(mult / "s2.maf")
    assert len(s1["mutation_ids"]) == 267 and len(s2["mutation_ids"]) == 243
    dels = {i for i in s1["mutation_ids"] if i.endswith("_D")}
    assert dels and dels.isdisjoint(s1["neoantigen_keys"])
    # In these fixtures s2's variants are a strict subset of s1's: 24 are private to s1, none
    # to s2 -- so a filter that matched everything would be invisible on s2 and visible on s1.
    assert len(s1["mutation_ids"] - s2["mutation_ids"]) == 24
    assert s2["mutation_ids"] < s1["mutation_ids"]


# --- file shapes ---------------------------------------------------------------------------------

def test_per_tumor_file_has_sample_level_columns_only(tmp_path, view):
    """Option B: the per-tumor file is the sample-level file, filtered. No called_in_tumor."""
    out = tmp_path / "t1.neoantigens.tsv"
    ptc.filter_neoantigens_tsv(view["tsv"], view["called"]["t1"], out)
    lines = out.read_text().splitlines()
    assert lines[0].split("\t") == CONVERTANNOTJSON_COLUMNS
    assert "called_in_tumor" not in lines[0]
    sample_header = _sample_level_tsv(tmp_path, "t1").read_text().splitlines()[0]
    assert lines[0] == sample_header
    # convertannotjson writes no value for the trailing git_branch header column.
    assert all(len(ln.split("\t")) == len(CONVERTANNOTJSON_COLUMNS) - 1 for ln in lines[1:])


def test_presence_matrix_shape_and_n_tumors(tmp_path, view):
    rows = ptc.presence_matrix(view["tsv"], view["called"])
    assert len(rows) == 27
    assert list(rows[0]) == ["id", "mutation_id", "Gene", "HLA_gene_id", "sequence",
                             "t1", "t2", "n_tumors"]
    assert {r["n_tumors"] for r in rows} == {1, 2}
    shared = [r for r in rows if r["n_tumors"] == 2]
    assert len(shared) == 21
    for r in rows:
        assert r["n_tumors"] == sum(1 for t in ("t1", "t2") if r[t] == "TRUE")


def test_neoantigen_load_called_columns_appended_last_and_originals_unchanged(tmp_path, view):
    columns, rows = ptc.tree_nodes_rows(
        view["input_path"], view["annotated_path"], view["called"]["t1"], "t1"
    )
    assert columns == TREE_NODE_COLUMNS
    assert columns[-2:] == ["neoantigen_load_called", "NA_Mut_called"]

    # Originals keep name, position and clone-intrinsic value: identical to the annotated JSON.
    annotated = view["annotated"]
    by_key = {(r["tree_idx"], r["clone_id"]): r for r in rows}
    for tree_idx, tree in enumerate(annotated["sample_trees"], start=1):
        stack = [tree["topology"]]
        while stack:
            node = stack.pop()
            row = by_key[(tree_idx, node["clone_id"])]
            for field in ("TMB", "neoantigen_load", "NA_Mut", "F_P"):
                assert row[field] == node[field]
            assert row["neoantigen_load_called"] <= row["neoantigen_load"]
            assert row["NA_Mut_called"] <= row["NA_Mut"]
            stack.extend(node.get("children", []))

    # A tumor that called every union variant loses nothing.
    union_called = ptc.called_ids(FIX / "union.maf")
    _, all_rows = ptc.tree_nodes_rows(
        view["input_path"], view["annotated_path"], union_called, "t1"
    )
    assert [r["neoantigen_load_called"] for r in all_rows] == [
        r["neoantigen_load"] for r in all_rows
    ]
    # ... and t1, which called 24 of 27, loses at least one somewhere.
    assert sum(r["neoantigen_load"] - r["neoantigen_load_called"] for r in rows) > 0


def test_per_tumor_counts_fields(tmp_path, view):
    counts = ptc.per_tumor_counts(
        tumor="t1",
        called_by_tumor=view["called"],
        input_json=view["input_path"],
        neoantigens_tsv=view["tsv"],
    )
    assert counts["n_variants_union"] == 27
    assert counts["n_variants_called_in_tumor"] == 24
    assert counts["n_variants_private_to_tumor"] == 3
    assert counts["n_neoantigens_union"] == 27
    assert counts["n_neoantigens_called_in_tumor"] == 24
    assert counts["n_mut_with_neoantigen_called_in_tumor"] == 24


# --- CLI ------------------------------------------------------------------------------------------

def test_cli_writes_the_three_per_view_files(tmp_path, view):
    prefix = tmp_path / "pat__t1__python"
    subprocess.run(
        [sys.executable, str(BIN / "per_tumor_counts.py"),
         "--tumor", "t1",
         "--maf", str(FIX / "t1.maf"),
         "--all-tumors-mafs", f"t1={FIX / 't1.maf'}", f"t2={FIX / 't2.maf'}",
         "--neoantigens-tsv", str(view["tsv"]),
         "--input-json", str(view["input_path"]),
         "--annotated-json", str(view["annotated_path"]),
         "--out-prefix", str(prefix)],
        check=True, capture_output=True, text=True,
    )
    assert _ids(prefix.with_suffix(".neoantigens.tsv")) == _ids(_sample_level_tsv(tmp_path, "t1"))
    counts = prefix.with_suffix(".per_tumor_counts.tsv").read_text().splitlines()
    assert len(counts) == 2
    row = dict(zip(counts[0].split("\t"), counts[1].split("\t")))
    assert row["tumor"] == "t1" and row["n_variants_called_in_tumor"] == "24"
    nodes = prefix.with_suffix(".tree_nodes.tsv").read_text().splitlines()
    assert nodes[0].split("\t") == TREE_NODE_COLUMNS


def test_cli_presence_matrix(tmp_path, view):
    out = tmp_path / "pat.neoantigen_presence.tsv"
    subprocess.run(
        [sys.executable, str(BIN / "presence_matrix.py"),
         "--neoantigens-tsv", str(view["tsv"]),
         "--all-tumors-mafs", f"t1={FIX / 't1.maf'}", f"t2={FIX / 't2.maf'}",
         "--out", str(out)],
        check=True, capture_output=True, text=True,
    )
    lines = out.read_text().splitlines()
    assert lines[0].split("\t") == ["id", "mutation_id", "Gene", "HLA_gene_id", "sequence",
                                    "t1", "t2", "n_tumors"]
    assert len(lines) == 28


def test_cli_header_only_maf_exits_nonzero(tmp_path, view):
    empty = tmp_path / "empty.maf"
    empty.write_text("\n".join((FIX / "t1.maf").read_text().splitlines()[:2]) + "\n")
    res = subprocess.run(
        [sys.executable, str(BIN / "per_tumor_counts.py"),
         "--tumor", "t1", "--maf", str(empty),
         "--all-tumors-mafs", f"t1={empty}", f"t2={FIX / 't2.maf'}",
         "--neoantigens-tsv", str(view["tsv"]),
         "--input-json", str(view["input_path"]),
         "--annotated-json", str(view["annotated_path"]),
         "--out-prefix", str(tmp_path / "x")],
        capture_output=True, text=True,
    )
    assert res.returncode != 0
    assert "no data rows" in res.stderr
