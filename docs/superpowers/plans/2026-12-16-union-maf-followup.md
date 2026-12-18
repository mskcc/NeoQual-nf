# Union-MAF follow-up (patient-level inputs) Implementation Plan

> **STATUS (2026-12-18): SUPERSEDED in part** by `docs/superpowers/plans/2026-12-17-gbcms-genotyped-maf.md` and the amendment `docs/superpowers/specs/2026-12-17-gbcms-genotyped-maf-amendment.md` (the step-4 table is gone, its dropped-SSM columns now live in `multisample_view_metrics.tsv`; the union MAF also emits the GBCMS site list). The task bodies below are the historical record.

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans. Steps use checkbox (`- [ ]`) syntax.

**Goal:** In `--multisample` (patient-level) mode every tumor view gets identical clone content by feeding `generate_input.py` a per-patient union MAF (and later union netMHC files), and a dropped-SSM check replaces the wrong `TMB == 0` columns. Sample-level (single-sample) behaviour stays byte-identical.

**Architecture:** A new local `bin/union_maf.py` + `modules/local/maf/union` builds one MAF per patient. A pure-pipeline metric step compares joint `num_ssms` (view `summ.json`) with `clone_mutations` (`*_input.json`) per view and fails on any dropped SSM. An HLA-equality check fails a patient whose tumors have different HLA strings. U3/U4 (per-patient peptides + netMHC, parallel netMHC, ID encoding) are NOT in this plan: they wait on the ID-encoding investigation (`docs/superpowers/notes/2026-12-16-netmhc-id-encoding.md`).

**Tech Stack:** Python 3.11 stdlib `csv` (no pandas) for the union script, pytest, Nextflow DSL2 + nf-test.

**Spec/notes:** `docs/superpowers/specs/2026-12-15-multisample-neoedit-design.md`; `docs/superpowers/notes/2026-12-15-generate-input-multisample-design.md` (§2 union spec, §3 experiment, §4 task list U1–U8); `docs/superpowers/notes/2026-12-15-dropped-ssm-and-effective-n.md` (§A3 metric).

## Global Constraints

- John's decisions (2026-12-16): annotation is always from the same VEP/Genome Nexus run, so annotation conflicts are errors, not something to tie-break; union MAF is a local module; **HLA difference between a patient's tumors FAILS the patient** (possible contamination or sample mismatch), no fallback to the primary; the sample-level path must stay byte-identical; patient-level and sample-level runs happen at different times.
- Union variant key: `Chromosome, Start_Position, Reference_Allele, Tumor_Seq_Allele2, Variant_Type`. Primary (lowest `order`) tumor's row is the representative; `Tumor_Seq_Allele2` etc. come from it.
- Must-agree columns across tumors for the same key (hard failure with a count): `Hugo_Symbol, Variant_Classification, Variant_Type, Feature, HGVSc, HGVSp_Short, Protein_position, Amino_acids, Additional_Transcripts` (a column absent from ALL inputs is skipped; present in some but not others is an error). Read-count/`FILTER`/barcode columns are free; `Tumor_Sample_Barcode` is rewritten to the patient key.
- A MAF with zero data rows, a patient with one MAF, or zero overlap are explicit errors or counted cases, never a silent empty output.
- No patient/sample IDs anywhere (synthetic names only). Nothing under `modules/msk/**` is edited. Pushing waits on John.

## Review Focus

1. Two tumors disagree on `Hugo_Symbol` for the same key → raise with a count (U1), not "first wins".
2. A column present in only one tumor's MAF header → raise (U1), not silently NaN-filled.
3. A variant called in one tumor only is kept and counted per tumor (U1).
4. Dropped-metric false negatives: a clone whose own mutations are all gone but whose parent still has mutations must count as emptied (U6; the old `TMB` proxy missed this).
5. HLA strings differing by one allele or by order (U5): order-only difference must normalise (compare sorted allele sets); a real difference fails.

---

### Task U1: `bin/union_maf.py`

**Files:**
- Create: `bin/union_maf.py`, `tests/python/test_union_maf.py`, small synthetic fixtures built in the test with `tmp_path` (no committed IDs)

**Interfaces:**
- Produces: `union_mafs(paths: list[str], patient: str) -> tuple[list[dict], dict]` (rows in primary-first order; metrics dict with `n_variants_union`, `n_variants_per_tumor` (list), `n_private_per_tumor` (list), `n_annotation_conflicts`); CLI `union_maf.py --mafs M1 M2 ... --patient P --out OUT.maf --metrics OUT.tsv` (paths given in rank order; first = primary). Exit non-zero (raise `ValueError` naming the column and count) if `n_annotation_conflicts > 0`.

- [ ] **Step 1:** Tests (names verbatim): `test_union_two_mafs_keeps_private_variants`, `test_primary_row_is_representative`, `test_conflicting_hugo_symbol_raises_with_count`, `test_free_columns_may_differ` (`t_alt_count` differs → no error), `test_column_missing_in_one_header_raises`, `test_zero_row_maf_raises`, `test_single_maf_raises`, `test_barcode_rewritten_to_patient`, `test_metrics_counts_private_per_tumor`, `test_output_keeps_header_comment_lines_and_column_order_of_primary`.
- [ ] **Step 2:** Run `uv run --with pytest pytest tests/python/test_union_maf.py -v`; expect FAIL (module missing).
- [ ] **Step 3:** Implement with `csv` only (tab dialect, preserve leading `#` comment lines of the primary).
- [ ] **Step 4:** Run; expect PASS; run a kill check: remove the Hugo_Symbol comparison and show `test_conflicting_hugo_symbol_raises_with_count` fails.
- [ ] **Step 5:** Commit `feat(multisample): union MAF per patient`.

### Task U2: `modules/local/maf/union`

**Files:**
- Create: `modules/local/maf/union/{main.nf,meta.yml,tests/main.nf.test}`

**Interfaces:**
- Consumes: U1 CLI. Produces: `PATIENT_UNION_MAF(tuple val(pmeta), val(sample_ids), path(mafs, stageAs: 'maf?/*'))` → `maf: [pmeta, <patient>.union.maf]`, `metrics: [pmeta, <patient>.union_metrics.tsv]`, `versions`. The three lists come from ONE rank-sorted stream (same rule as `PHYLOWGS_CREATEINPUTMULTI`); length mismatch fails early; container: `ghcr.io/mskcc-omics-workflows/neoantigen-utils-base:1.6.1` (stdlib-only script) — python3 availability is UNVERIFIED locally, note it in meta.yml; stub block writes both files.

- [ ] **Step 1:** nf-test `union_two_mafs` on `tests/fixtures/multisample/{s1,s2}.maf` run with the script from `bin/` (no container, `PATH` includes `bin/`): asserts row count = union of keys, two lines in metrics, and with colliding basenames (both staged as `tumor.maf`); plus `stub` and `length_mismatch_fails`.
- [ ] **Step 2:** Run → FAIL; implement; run → PASS; kill check by swapping the order of the two MAFs: the representative row for a shared variant changes → a test assertion on the representative's `t_alt_count` fails.
- [ ] **Step 3:** Commit `feat(multisample): PATIENT_UNION_MAF module`.

### Task U5: HLA equality check

**Files:**
- Create: `bin/check_hla_equal.py`, `tests/python/test_check_hla_equal.py`; module `modules/local/hla/check/{main.nf,meta.yml,tests/main.nf.test}`

**Interfaces:**
- Produces: `hla_sets(paths: list[str]) -> list[frozenset[str]]`; `check_hla_equal(paths: list[str]) -> None` raising `ValueError("HLA mismatch: ...")` naming which tumor index differs and the count of differing alleles but NOT printing allele strings beyond the allele names (HLA alleles are not IDs); CLI `check_hla_equal.py --hla H1 H2 ...`. Reads the same HLA string format `GENERATEHLASTRING` emits (inspect `modules/msk/neoantigenutils/generatehlastring` and the multisample subworkflow to see what is available per tumor; compare as sets of alleles, so order and separator differences don't matter).

- [ ] **Step 1:** Tests: `test_identical_sets_pass`, `test_order_only_difference_passes`, `test_one_allele_differs_fails`, `test_extra_allele_fails`, `test_empty_hla_raises` (never "equal because both empty"), `test_single_file_passes`.
- [ ] **Step 2:** Run → FAIL; implement; run → PASS; kill check: make the comparison ignore the last allele → `test_one_allele_differs_fails` fails.
- [ ] **Step 3:** Wire the module into `subworkflows/local/multisample_neoedit/main.nf` so a patient with a mismatch fails the run (error with the patient key); add a stub-graph nf-test assertion that `HLA` check runs once per patient; single-sample path untouched.
- [ ] **Step 4:** Commit `feat(multisample): fail patients whose tumors have different HLA`.

### Task U6: per-view dropped-SSM metric (replaces the `TMB == 0` columns)

**Files:**
- Create: `bin/view_ssm_metrics.py`, `tests/python/test_view_ssm_metrics.py`, `modules/local/neoedit/viewmetrics/{main.nf,meta.yml,tests/main.nf.test}`
- Modify: `bin/neoedit_pair.py` (remove `count_empty_clones` and the `n_empty_clones_*` keys), `subworkflows/local/multisample_neoedit/main.nf` (drop the two TSV columns, add the per-view metric columns), `tests/multisample.nf.test`, spec §5.3, tests that referenced the removed columns

**Interfaces:**
- Produces: `view_ssm_metrics(summ: dict, view_input: dict) -> dict` for the top tree: `n_ssm_joint` (sum of `populations[c].num_ssms` over non-root clones), `n_ssm_kept` (sum of `len(clone_mutations)` over non-root clones of `view_input`'s top tree), `n_ssm_dropped`, `frac_ssm_dropped`, `n_clones_emptied` (`num_ssms > 0 and len(clone_mutations) == 0`), `n_clones_partial` (`0 < kept < joint`); CLI `view_ssm_metrics.py --summ S.json.gz --input V_input.json --out M.tsv [--fail-on-drop]`; with `--fail-on-drop` exit non-zero when `n_ssm_dropped > 0`. Module `NEOEDIT_VIEWMETRICS(tuple val(meta), path(summ), path(view_input))` → `metrics: [meta, *.ssm_metrics.tsv]`, `versions`. The module runs on `NEOANTIGENUTILS_NEOANTIGENINPUT`'s `*_input.json` (BEFORE `compute_fitness`, which deletes `clone_mutations`).

- [ ] **Step 1:** Tests with a hand-built 4-clone fixture (root 0 → 1 → {2,3}): `test_no_drop_all_zero`, `test_partial_drop_counts`, `test_emptied_clone_counted_even_if_parent_has_mutations` (Review Focus 4: parent keeps mutations, child loses all → `n_clones_emptied == 1`), `test_fail_on_drop_exits_nonzero`, `test_root_excluded`, `test_missing_clone_in_input_raises`. Also `test_neoedit_pair_no_longer_emits_empty_clone_columns`.
- [ ] **Step 2:** Run → FAIL; implement; run → PASS; kill check: reintroduce the old `TMB == 0` logic → `test_emptied_clone_counted_even_if_parent_has_mutations` fails.
- [ ] **Step 3:** Wire the module after `NEOANTIGENUTILS_NEOANTIGENINPUT` in the multisample subworkflow; add the metric TSV columns to `neoedit_step4.tsv` per pair (primary and later views, prefixed `primary_`/`later_`); in the stub test fixture views drop SSMs on purpose and assert the columns; `--fail-on-drop` is OFF until U1–U4 land (record a Ruling), controlled by `params.multisample_fail_on_drop` (default false for now).
- [ ] **Step 4:** Update spec §5.3 and remove the incorrect "TMB is written by generate_input" comments (`bin/neoedit_pair.py`, `subworkflows/local/multisample_neoedit/main.nf`).
- [ ] **Step 5:** Commit `feat(multisample): artifact-based dropped-SSM metric`.

## Self-review (2026-12-16)

- **Coverage:** U1, U2, U5, U6 from the note's §4, with John's decisions (HLA mismatch fails; union is a local module; no provenance tie-break). U3/U4/U7 deferred: U3/U4 on the ID-encoding and parallel-netMHC investigations; U7 (spec edits) is folded into U6 step 4 and a final doc pass.
- **Type consistency:** `PATIENT_UNION_MAF` takes the same one-sorted-stream inputs as `PHYLOWGS_CREATEINPUTMULTI` (ids, mafs); metric names match the note §A3.
- **Proportion:** four tasks, mostly test lists.
