"""Per-tumor neoantigen outputs in patient-level mode (Option B).

Fixtures: the synthetic 2-tumor joint fit of
docs/superpowers/notes/2026-12-16-dual-mode-counts-and-netmhc-reuse.md §1.5 -- 27 union SSMs,
24 per tumor (3 private each: t1's in clone 3, t2's in clone 2), clones 0 -> 1 -> {2,3},
3 trees. `union_t{1,2}_input.json` and `sample_t{1,2}_input.json` are REAL output of the pinned
generate_input 1.6.1 (runs C/D and A/B of the note); `t{1,2}.maf` and `union.maf` are its
inputs; `t3.maf` (20 of the union's rows) makes a third tumor for the presence matrix. The
annotated JSON and the convertannotjson TSV are derived in-test by
fixtures/per_tumor/mini_fitness.py, with the first 2 neoantigens made fitness-ineligible so
eligible < called.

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
import presence_matrix as pm  # noqa: E402

CONVERTANNOTJSON_COLUMNS = [
    "id", "mutation_id", "Gene", "HLA_gene_id", "sequence", "WT_sequence", "mutated_position",
    "Kd", "KdWT", "R", "logC", "logA", "quality", "NMD", "git_branch",
]
CLONE_COLUMNS = [
    "tree_rank", "tree_key", "score", "clone_id", "neoantigen_load", "NA_Mut",
    "neoantigen_load_called", "NA_Mut_called",
]
T1_PRIVATE = {"1_1003288_C_T", "1_1003425_C_T", "1_1003562_C_T"}
T2_PRIVATE = {"1_1001370_C_T", "1_1001507_C_T", "1_1001644_C_T"}


@pytest.fixture
def view(tmp_path):
    """Union view of tumor t1: annotated JSON + union neoantigens.tsv + both tumors' id sets."""
    annotated = mini_fitness.write_pair(
        FIX / "union_t1_input.json", tmp_path / "t1_annotated.json", tmp_path / "union.tsv",
        n_ineligible=2,
    )
    return {
        "annotated": annotated,
        "annotated_path": tmp_path / "t1_annotated.json",
        "input": json.loads((FIX / "union_t1_input.json").read_text()),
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


def _counts(view, tumor="t1", **kw):
    return ptc.per_tumor_counts(
        tumor=tumor, called_by_tumor=view["called"], input_json=view["input_path"],
        neoantigens_tsv=view["tsv"], annotated_json=view["annotated_path"], **kw,
    )


def _nodes(topology):
    stack = [topology]
    while stack:
        node = stack.pop()
        yield node
        stack.extend(node.get("children", []))


# --- the equality result the design rests on -------------------------------------------------

def test_filtered_union_equals_sample_level_ids(tmp_path, view):
    """The union view filtered to what t1 called == the sample-level run on t1's own MAF."""
    out = tmp_path / "t1_neoantigens.tsv"
    ptc.filter_neoantigens_tsv(view["tsv"], view["called"]["t1"], out)
    assert _ids(out) == _ids(_sample_level_tsv(tmp_path, "t1"))
    assert len(_ids(out)) == 24


def test_private_neoantigens_only_in_owner(tmp_path, view):
    """A variant only t1 called yields neoantigens in t1's file and in no other tumor's."""
    t1_out, t2_out = tmp_path / "t1.tsv", tmp_path / "t2.tsv"
    ptc.filter_neoantigens_tsv(view["tsv"], view["called"]["t1"], t1_out)
    ptc.filter_neoantigens_tsv(view["tsv"], view["called"]["t2"], t2_out)
    private_t1 = view["called"]["t1"]["neoantigen_keys"] - view["called"]["t2"]["neoantigen_keys"]
    assert private_t1 == T1_PRIVATE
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


def test_unknown_tumor_key_raises(view):
    """K4: the prototype reported 0 for a tumor key absent from the supplied MAFs."""
    with pytest.raises(ValueError, match="not among the supplied tumors"):
        _counts(view, tumor="t_nonexistent")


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


def test_tsv_from_another_view_raises(tmp_path, view):
    """The TSV's ids must equal the annotated JSON's neoantigens[] ids."""
    header, rows = ptc.read_neoantigens_tsv(view["tsv"])
    other = tmp_path / "other_view.tsv"
    ptc.write_neoantigens_tsv(other, header, rows[:-1])
    with pytest.raises(ValueError, match="not one view"):
        ptc.per_tumor_counts("t1", view["called"], view["input_path"], other,
                             view["annotated_path"])


def test_mismatched_input_and_annotated_pair_raises(view):
    """Rebuilt neoantigen_load must equal the annotated JSON's: a foreign *_input.json fails."""
    foreign = json.loads(json.dumps(view["input"]))
    node = foreign["sample_trees"][0]["topology"]["children"][0]
    node["clone_mutations"] = node["clone_mutations"][:-1]
    with pytest.raises(ValueError, match="not one view's pair"):
        ptc.clone_called_counts(foreign, view["annotated_path"], view["called"]["t1"])


# --- the two id spellings ---------------------------------------------------------------------------

DEL_MAF = (
    "#version 2.4\n"
    "Hugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tVariant_Classification\t"
    "Variant_Type\tReference_Allele\tTumor_Seq_Allele1\tTumor_Seq_Allele2\tFeature\n"
    "GENEA\t1\t1000000\t1000000\tMissense_Mutation\tSNP\tC\tC\tT\tENST1\n"
    "GENEB\t2\t2000100\t2000102\tFrame_Shift_Del\tDEL\tAGG\tAGG\t-\tENST2\n"
    "GENEC\t3\t3000000\t3000001\tFrame_Shift_Ins\tINS\t-\t-\tTT\tENST3\n"
)


def _del_tsv(tmp_path, del_mutation_id):
    tsv = tmp_path / "u.tsv"
    header = list(CONVERTANNOTJSON_COLUMNS)
    rows = [dict.fromkeys(header[:-1], ""), dict.fromkeys(header[:-1], "")]
    rows[0].update(id="neo_snp", mutation_id="1_1000000_C_T")
    rows[1].update(id="neo_del", mutation_id=del_mutation_id)
    ptc.write_neoantigens_tsv(tsv, header, rows)
    return tsv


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
    out = tmp_path / "f.tsv"
    ptc.filter_neoantigens_tsv(_del_tsv(tmp_path, "2_2000099_AGG_D"), called, out)
    assert _ids(out) == {"neo_snp", "neo_del"}


def test_deletion_in_1_6_2_spelling_names_both_versions(tmp_path):
    """neoantigen-utils >= 1.6.2 writes the DEL neoantigen with the canonical Start spelling.

    That is not 'the union lost a variant': the error must say which spelling it found.
    """
    maf = tmp_path / "del.maf"
    maf.write_text(DEL_MAF)
    called = {"t1": ptc.called_ids(maf)}
    with pytest.raises(ValueError, match=r">= 1\.6\.2.*1\.6\.1"):
        ptc.check_resolvable(_del_tsv(tmp_path, "2_2000100_AGG_D"), called)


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
    # In these fixtures s2's variants are a strict subset of s1's: 24 are private to s1.
    assert len(s1["mutation_ids"] - s2["mutation_ids"]) == 24
    assert s2["mutation_ids"] < s1["mutation_ids"]


# --- file shapes ---------------------------------------------------------------------------------

def test_per_tumor_file_has_sample_level_columns_only(tmp_path, view):
    """Option B: the per-tumor file is the sample-level file, filtered. No called_in_tumor."""
    out = tmp_path / "t1_neoantigens.tsv"
    ptc.filter_neoantigens_tsv(view["tsv"], view["called"]["t1"], out)
    lines = out.read_text().splitlines()
    assert lines[0].split("\t") == CONVERTANNOTJSON_COLUMNS
    assert "called_in_tumor" not in lines[0]
    sample_header = _sample_level_tsv(tmp_path, "t1").read_text().splitlines()[0]
    assert lines[0] == sample_header
    # convertannotjson writes no value for the trailing git_branch header column.
    assert all(len(ln.split("\t")) == len(CONVERTANNOTJSON_COLUMNS) - 1 for ln in lines[1:])


def test_presence_matrix_shape_and_n_tumors(view):
    rows = pm.presence_matrix(view["tsv"], view["called"])
    assert len(rows) == 27
    assert list(rows[0]) == ["id", "mutation_id", "Gene", "HLA_gene_id", "sequence",
                             "t1", "t2", "n_tumors"]
    assert sorted(r["n_tumors"] for r in rows).count(2) == 21
    assert {r["n_tumors"] for r in rows} == {1, 2}
    for r in rows:
        assert r["n_tumors"] == sum(1 for t in ("t1", "t2") if r[t] == "TRUE")


def test_presence_matrix_three_tumors(view):
    called = dict(view["called"], t3=ptc.called_ids(FIX / "t3.maf"))
    rows = pm.presence_matrix(view["tsv"], called)
    assert list(rows[0])[5:] == ["t1", "t2", "t3", "n_tumors"]
    n = [r["n_tumors"] for r in rows]
    assert (n.count(3), n.count(2), n.count(1)) == (17, 7, 3)
    for r in rows:
        assert r["t3"] == ("TRUE" if r["mutation_id"] in called["t3"]["neoantigen_keys"]
                           else "FALSE")


def test_neoantigen_load_called_columns_appended_last_and_originals_unchanged(view):
    """Clone table: the _called pair last; originals equal the annotated JSON's own values."""
    rows = ptc.clone_called_counts(view["input_path"], view["annotated_path"],
                                   view["called"]["t1"])
    assert list(rows[0]) == CLONE_COLUMNS
    assert "x" not in rows[0] and "X" not in rows[0]
    trees = view["annotated"]["sample_trees"]
    for r in rows:
        node = next(n for n in _nodes(trees[r["tree_key"]]["topology"])
                    if n["clone_id"] == r["clone_id"])
        assert (r["neoantigen_load"], r["NA_Mut"]) == (node["neoantigen_load"], node["NA_Mut"])
        assert r["neoantigen_load_called"] <= r["neoantigen_load"]
    # t1's 3 private variants are in clone 3, t2's in clone 2: t1 loses exactly clone 2's 3.
    by = {(r["tree_rank"], r["clone_id"]): r for r in rows}
    assert by[(1, 2)]["neoantigen_load"] - by[(1, 2)]["neoantigen_load_called"] == 3
    assert by[(1, 3)]["neoantigen_load"] == by[(1, 3)]["neoantigen_load_called"]
    # Ranked by score, best first, ties by key -- the exporter's order.
    scores = [r["score"] for r in rows if r["clone_id"] == 0]
    assert scores == sorted(scores, reverse=True)
    # A tumor that called every union variant loses nothing.
    union_called = ptc.called_ids(FIX / "union.maf")
    all_rows = ptc.clone_called_counts(view["input_path"], view["annotated_path"], union_called)
    assert all(r["neoantigen_load_called"] == r["neoantigen_load"] for r in all_rows)


def test_per_tumor_annotated_json(view):
    """neoantigens[]/mutations[] filtered; every tree field untouched; _called keys appended."""
    before = view["annotated"]
    after = ptc.per_tumor_annotated_json(view["input_path"], view["annotated_path"],
                                         view["called"]["t2"])
    assert len(after["neoantigens"]) == 24 and len(after["mutations"]) == 24
    assert not {n["mutation_id"] for n in after["neoantigens"]} & T1_PRIVATE
    assert not {m["id"] for m in after["mutations"]} & T1_PRIVATE
    for key in before:
        if key not in ("neoantigens", "mutations", "sample_trees"):
            assert after[key] == before[key]
    for b_tree, a_tree in zip(before["sample_trees"], after["sample_trees"]):
        assert a_tree["score"] == b_tree["score"]
        for b, a in zip(_nodes(b_tree["topology"]), _nodes(a_tree["topology"])):
            assert list(a)[: len(b)] == list(b)
            assert list(a)[len(b):] == ["neoantigen_load_called", "NA_Mut_called"]
            assert all(a[k] == b[k] for k in b if k != "children")


def test_per_tumor_input_json_filters_clone_mutations(view):
    after = ptc.per_tumor_input_json(view["input_path"], view["called"]["t2"])
    assigned = {m for t in after["sample_trees"] for n in _nodes(t["topology"])
                for m in n["clone_mutations"]}
    assert assigned and not assigned & T1_PRIVATE
    assert T2_PRIVATE <= assigned
    assert [t["score"] for t in after["sample_trees"]] == [
        t["score"] for t in view["input"]["sample_trees"]
    ]


def test_per_tumor_counts_fields(view):
    c = _counts(view)
    assert c["n_variants_union"] == 27
    assert c["n_variants_called_in_tumor"] == 24
    assert c["n_variants_private_to_tumor"] == 3
    assert c["n_missense_called_in_tumor"] == sum(
        m["missense"] for m in view["input"]["mutations"] if m["id"] in view["called"]["t1"]["mutation_ids"]
    )
    assert c["n_neoantigens_union"] == 27
    assert c["n_neoantigens_called_in_tumor"] == 24
    assert c["n_mut_with_neoantigen_called_in_tumor"] == 24
    assert c["n_mutations_removed"] == 3 and c["n_neoantigens_removed"] == 3


def test_eligible_count_is_the_ceiling_of_neoantigen_load_called(view):
    """Eligibility = is_eligible_fitness (compute_fitness's Kd <= kd_cutoff_fitness).

    2 of t1's 24 called neoantigens are ineligible, so 22. Every mutation of the fixture sits on
    a clone, so the deepest clones' neoantigen_load_called together cover exactly those 22.
    """
    c = _counts(view)
    assert c["n_neoantigens_eligible_called_in_tumor"] == 22
    rows = ptc.clone_called_counts(view["input_path"], view["annotated_path"],
                                   view["called"]["t1"])
    top = [r for r in rows if r["tree_rank"] == 1]
    assert max(r["neoantigen_load_called"] for r in top) <= 22
    shared = next(r for r in top if r["clone_id"] == 1)["neoantigen_load_called"]
    leaves = sum(r["neoantigen_load_called"] for r in top if r["clone_id"] in (2, 3))
    assert leaves - shared == 22


# --- CLI ------------------------------------------------------------------------------------------

def _run_cli(view, prefix, maf=None, check=True):
    maf = maf or FIX / "t1.maf"
    return subprocess.run(
        [sys.executable, str(BIN / "per_tumor_counts.py"),
         "--tumor", "t1", "--maf", str(maf),
         "--all-tumors-mafs", f"t1={maf}", f"t2={FIX / 't2.maf'}",
         "--neoantigens-tsv", str(view["tsv"]),
         "--input-json", str(view["input_path"]),
         "--annotated-json", str(view["annotated_path"]),
         "--out-prefix", str(prefix)],
        check=check, capture_output=True, text=True,
    )


def test_cli_writes_the_per_view_files(tmp_path, view):
    prefix = tmp_path / "pat__t1__python"
    _run_cli(view, prefix)
    out = lambda suffix: tmp_path / f"pat__t1__python{suffix}"  # noqa: E731
    assert _ids(out("_neoantigens.tsv")) == _ids(_sample_level_tsv(tmp_path, "t1"))
    counts = out(".per_tumor_counts.tsv").read_text().splitlines()
    row = dict(zip(counts[0].split("\t"), counts[1].split("\t")))
    assert counts[0].split("\t") == ptc.COUNT_COLUMNS
    assert row["tumor"] == "t1" and row["n_variants_called_in_tumor"] == "24"
    assert out(".clone_called_counts.tsv").read_text().splitlines()[0].split("\t") == CLONE_COLUMNS
    assert len(json.loads(out(".annotated.json").read_text())["neoantigens"]) == 24
    assert len(json.loads(out(".input.json").read_text())["mutations"]) == 24
    assert not out(".tree_nodes.tsv").exists()


def test_cli_presence_matrix(tmp_path, view):
    out = tmp_path / "pat.neoantigen_presence.tsv"
    subprocess.run(
        [sys.executable, str(BIN / "presence_matrix.py"),
         "--neoantigens-tsv", str(view["tsv"]),
         "--all-tumors-mafs", f"t1={FIX / 't1.maf'}", f"t2={FIX / 't2.maf'}",
         f"t3={FIX / 't3.maf'}",
         "--out", str(out)],
        check=True, capture_output=True, text=True,
    )
    lines = out.read_text().splitlines()
    assert lines[0].split("\t") == ["id", "mutation_id", "Gene", "HLA_gene_id", "sequence",
                                    "t1", "t2", "t3", "n_tumors"]
    assert len(lines) == 28


def test_cli_header_only_maf_exits_nonzero(tmp_path, view):
    empty = tmp_path / "empty.maf"
    empty.write_text("\n".join((FIX / "t1.maf").read_text().splitlines()[:2]) + "\n")
    res = _run_cli(view, tmp_path / "x", maf=empty, check=False)
    assert res.returncode == 2
    assert "no data rows" in res.stderr


# --- genotyped MAFs: the `called` column guard and genotype support (amendment Ruling 5) --------

def _genotyped_maf(tmp_path, tumor, alt=None, called_value=None, name=None):
    """A per-sample genotyped MAF as MAF_SPLITGENOTYPED writes it: EVERY union row, barcode =
    tumor, t_alt_count from `alt` (mutation_id -> count, default 7), and `called` TRUE/FALSE from
    the tumor's own MAF (or `called_value(mutation_id, default)` to corrupt it)."""
    own = ptc.called_ids(FIX / f"{tumor}.maf")["mutation_ids"]
    lines = (FIX / "union.maf").read_text().splitlines()
    out = [lines[0], lines[1] + "\tcalled"]
    header = lines[1].split("\t")
    for line in lines[2:]:
        row = dict(zip(header, line.split("\t")))
        mid = ptc.variant_ids(row)[0]
        row["Tumor_Sample_Barcode"] = tumor
        row["t_alt_count"] = str((alt or {}).get(mid, 7))
        flag = "TRUE" if mid in own else "FALSE"
        if called_value:
            flag = called_value(mid, flag)
        out.append("\t".join(row[c] for c in header) + "\t" + flag)
    path = tmp_path / (name or f"{tumor}.genotyped.maf")
    path.write_text("\n".join(out) + "\n")
    return path


def test_called_column_honoured(tmp_path):
    g = _genotyped_maf(tmp_path, "t1")
    assert len(ptc.called_ids(FIX / "union.maf")["mutation_ids"]) == 27   # every union row
    assert ptc.called_ids(g) == ptc.called_ids(FIX / "t1.maf")            # 24, not 27


def test_called_column_false_excludes_variant(tmp_path):
    victim = sorted(ptc.called_ids(FIX / "t1.maf")["mutation_ids"])[0]
    g = _genotyped_maf(tmp_path, "t1", called_value=lambda m, f: "FALSE" if m == victim else f)
    ids = ptc.called_ids(g)["mutation_ids"]
    assert victim not in ids
    assert ids == ptc.called_ids(FIX / "t1.maf")["mutation_ids"] - {victim}


@pytest.mark.parametrize("bad", ["", "NA", "0", "true"])
def test_called_column_unknown_value_raises(tmp_path, bad):
    hit = sorted(ptc.called_ids(FIX / "t1.maf")["mutation_ids"])[:2]
    g = _genotyped_maf(tmp_path, "t1", called_value=lambda m, f: bad if m in hit else f)
    with pytest.raises(ValueError, match=rf"2 row\(s\).*'called'.*{bad!r}"):
        ptc.called_ids(g)


def test_maf_without_called_column_unchanged():
    assert "called" not in (FIX / "t1.maf").read_text().splitlines()[1].split("\t")
    assert len(ptc.called_ids(FIX / "t1.maf")["mutation_ids"]) == 24
    assert len(ptc.called_ids(FIX / "t2.maf")["mutation_ids"]) == 24


def _run_cli_g(view, prefix, extra=(), mafs=None):
    t1, t2 = mafs or (FIX / "t1.maf", FIX / "t2.maf")
    return subprocess.run(
        [sys.executable, str(BIN / "per_tumor_counts.py"),
         "--tumor", "t1", "--maf", str(t1),
         "--all-tumors-mafs", f"t1={t1}", f"t2={t2}",
         "--neoantigens-tsv", str(view["tsv"]),
         "--input-json", str(view["input_path"]),
         "--annotated-json", str(view["annotated_path"]),
         "--out-prefix", str(prefix), *extra],
        capture_output=True, text=True,
    )


def _count_row(prefix):
    lines = pathlib.Path(f"{prefix}.per_tumor_counts.tsv").read_text().splitlines()
    return dict(zip(lines[0].split("\t"), lines[1].split("\t")))


def test_genotyped_support_na_when_threshold_zero(tmp_path, view):
    g = _genotyped_maf(tmp_path, "t1")
    for extra in ([], ["--genotyped-maf", str(g)], ["--genotyped-maf", str(g), "--min-genotyped-alt", "0"]):
        res = _run_cli_g(view, tmp_path / "v", extra)
        assert res.returncode == 0, res.stderr
        assert _count_row(tmp_path / "v")["n_variants_genotyped_support"] == "NA"
    assert ptc.COUNT_COLUMNS[-1] == "n_variants_genotyped_support"


def test_genotyped_support_counts_uncalled_with_alt_support(tmp_path, view):
    # t1 does not call t2's 3 private variants: give them alt 0, 1, 5; called variants get 99
    alt = {m: 99 for m in ptc.called_ids(FIX / "t1.maf")["mutation_ids"]}
    alt.update(dict(zip(sorted(T2_PRIVATE), [0, 1, 5])))
    g = _genotyped_maf(tmp_path, "t1", alt=alt)
    for n, expect in [(1, "2"), (2, "1"), (5, "1"), (6, "0")]:
        res = _run_cli_g(view, tmp_path / f"v{n}", ["--genotyped-maf", str(g), "--min-genotyped-alt", str(n)])
        assert res.returncode == 0, res.stderr
        row = _count_row(tmp_path / f"v{n}")
        assert row["n_variants_genotyped_support"] == expect
        assert row["n_variants_called_in_tumor"] == "24"   # descriptive only, never folded in


def test_genotyped_support_needs_the_genotyped_maf(tmp_path, view):
    res = _run_cli_g(view, tmp_path / "v", ["--min-genotyped-alt", "1"])
    assert res.returncode != 0 and "--genotyped-maf" in res.stderr


def test_genotyped_support_rejects_negative_threshold(tmp_path, view):
    res = _run_cli_g(view, tmp_path / "v", ["--min-genotyped-alt", "-1"])
    assert res.returncode != 0 and "--min-genotyped-alt" in res.stderr


def test_genotyped_maf_of_another_tumor_raises(tmp_path, view):
    g = _genotyped_maf(tmp_path, "t2", name="t2.genotyped.maf")
    res = _run_cli_g(view, tmp_path / "v", ["--genotyped-maf", str(g), "--min-genotyped-alt", "1"])
    assert res.returncode != 0 and "Tumor_Sample_Barcode" in res.stderr


def test_genotyped_maf_bad_alt_count_raises(tmp_path, view):
    first = sorted(T2_PRIVATE)[0]
    g = _genotyped_maf(tmp_path, "t1", alt={first: "1.5"})
    res = _run_cli_g(view, tmp_path / "v", ["--genotyped-maf", str(g), "--min-genotyped-alt", "1"])
    assert res.returncode != 0 and "t_alt_count" in res.stderr and "1.5" in res.stderr


def test_genotyped_maf_non_ascii_digit_alt_count_raises(tmp_path, view):
    first = sorted(T2_PRIVATE)[0]
    g = _genotyped_maf(tmp_path, "t1", alt={first: "\u00b2"})
    res = _run_cli_g(view, tmp_path / "v", ["--genotyped-maf", str(g), "--min-genotyped-alt", "1"])
    assert res.returncode != 0 and "is not a non-negative integer" in res.stderr


def test_genotyped_maf_duplicate_variant_raises(tmp_path, view):
    g = _genotyped_maf(tmp_path, "t1")
    lines = g.read_text().splitlines()
    g.write_text("\n".join(lines + [lines[-1]]) + "\n")
    res = _run_cli_g(view, tmp_path / "v", ["--genotyped-maf", str(g), "--min-genotyped-alt", "1"])
    assert res.returncode != 0 and "duplicate variant" in res.stderr


def test_genotyped_maf_missing_a_called_variant_raises(tmp_path, view):
    victim = sorted(ptc.called_ids(FIX / "t1.maf")["mutation_ids"])[0]
    g = _genotyped_maf(tmp_path, "t1")
    lines = g.read_text().splitlines()
    header = lines[1].split("\t")
    keep = lines[:2] + [ln for ln in lines[2:]
                        if ptc.variant_ids(dict(zip(header, ln.split("\t"))))[0] != victim]
    assert len(keep) == len(lines) - 1
    g.write_text("\n".join(keep) + "\n")
    res = _run_cli_g(view, tmp_path / "v", ["--genotyped-maf", str(g), "--min-genotyped-alt", "1"])
    assert res.returncode != 0 and "1 called variant(s)" in res.stderr and "not in the genotyped MAF" in res.stderr


def test_genotyped_mafs_as_called_source_match_original(tmp_path, view):
    """Review Focus 1: genotyped MAFs (every union row) handed in as --maf/--all-tumors-mafs
    give the same called count as the original MAFs, because the `called` column is honoured."""
    g1 = _genotyped_maf(tmp_path, "t1")
    g2 = _genotyped_maf(tmp_path, "t2")
    assert _run_cli_g(view, tmp_path / "orig").returncode == 0
    res = _run_cli_g(view, tmp_path / "geno", mafs=(g1, g2))
    assert res.returncode == 0, res.stderr
    orig, geno = _count_row(tmp_path / "orig"), _count_row(tmp_path / "geno")
    assert geno["n_variants_called_in_tumor"] == orig["n_variants_called_in_tumor"] == "24"
    assert geno["n_variants_private_to_tumor"] == orig["n_variants_private_to_tumor"] == "3"


def test_genotyped_support_ignores_called_variants_on_non_canonical_contigs(tmp_path):
    """The genotyped MAF holds canonical contigs only (the GBCMS site list drops chrM, GL*...), so a
    called MT / GL variant must not raise 'called variant(s) not in the genotyped MAF'."""
    called = ptc.called_ids(FIX / "t1.maf")["mutation_ids"]
    union_ids = ptc.called_ids(FIX / "union.maf")["mutation_ids"]
    alt = {m: 99 for m in called}
    alt.update(dict(zip(sorted(T2_PRIVATE), [0, 1, 5])))
    g = _genotyped_maf(tmp_path, "t1", alt=alt)
    base = ptc.genotyped_support(str(g), "t1", called, union_ids, 1)
    extra = called | {"MT_8993_T_G", "GL000220.1_100_A_C"}
    assert ptc.genotyped_support(str(g), "t1", extra, union_ids, 1) == base == 2
    # a CANONICAL called variant missing from the genotyped MAF still raises
    with pytest.raises(ValueError, match="1 called variant"):
        ptc.genotyped_support(str(g), "t1", called | {"1_5_A_C"}, union_ids, 1)


def test_genotyped_support_ignores_hg38_style_contigs_with_underscores(tmp_path):
    """An hg38-style contig name holds '_' (chr1_KI270706v1_random): the contig is everything left
    of the last three '_' fields, so the variant is non-canonical and not expected in the
    genotyped MAF (splitting on the first '_' would read it as chr1 and raise)."""
    called = ptc.called_ids(FIX / "t1.maf")["mutation_ids"]
    union_ids = ptc.called_ids(FIX / "union.maf")["mutation_ids"]
    alt = {m: 99 for m in called}
    alt.update(dict(zip(sorted(T2_PRIVATE), [0, 1, 5])))
    g = _genotyped_maf(tmp_path, "t1", alt=alt)
    base = ptc.genotyped_support(str(g), "t1", called, union_ids, 1)
    extra = called | {"chr1_KI270706v1_random_100_A_C", "chrUn_KI270742v1_5_G_T"}
    assert ptc.genotyped_support(str(g), "t1", extra, union_ids, 1) == base
