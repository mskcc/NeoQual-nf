# Multi-sample NeoantigenEditing (steps 3–4) Implementation Plan

> **STATUS (2026-12-18): SUPERSEDED in part** by `docs/superpowers/plans/2026-12-17-gbcms-genotyped-maf.md` and the amendment `docs/superpowers/specs/2026-12-17-gbcms-genotyped-maf-amendment.md` (NeoantigenEditing steps 3-4, `NEOEDIT_PAIR` and `tilde_x` were removed; the joint input is built from GBCMS-genotyped per-tumor MAFs instead of imputing absent variants). The task bodies below are the historical record.

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add a `--multisample` mode that fits one joint PhyloWGS tree per patient (Python, Go or both) and runs NeoantigenEditing steps 3 and 4 per (primary, later tumor) pair, then pilot it on 3–5 patients to test Go multi-sample.

**Architecture:** Per-tumor steps (CNV parsing, peptides, netMHC) are unchanged. New per-patient steps: joint input creation, the existing multievolve/write-results modules keyed by patient, a per-tumor "view" step that rewrites `summ.json` to one sample's cellular prevalence, the existing neoantigen input and editing steps per view, and a new per-pair step that computes `tilde_x`, step 4 and step 3. `meta.engine` separates Python and Go downstream.

**Tech Stack:** Nextflow DSL2 (nf-core template), nf-test, Python 3.11 (numpy, scipy, pandas) with pytest; containers `phylowgs:v1.5.2-msk`, `orgeraj/phylowgs-go:go-native-3b381c0`, `neoantigen-utils-base:1.6.1`, `neoantigen-editing:1.1`.

**Spec:** `docs/superpowers/specs/2026-12-15-multisample-neoedit-design.md`

## Global Constraints

- `--multisample` default `false`; with it off, every existing nf-test snapshot is unchanged.
- Samplesheet in multisample mode: `sample,maf,facets_hisens_cncf,hla_file,patient,order`; `order` int, 1 = primary.
- Joint fit = all of a patient's tumors; sample index k (0-based) = rank of `order`.
- Top trees: `--top_n_trees 5`, chosen by joint `llh` (identical across a patient's views).
- `tilde_x`: new clone ⇔ `X_prim < 0.03 and X_rec >= 0.03`; `tilde_x = x / Σx` over non-new clones with `x > 0`, else 0.
- Step 4: Σ_I, Σ_P ∈ [0, 10], basinhopping `niter=500`, fixed seed 0, start (0, 0); `delta_ll = (-N·KL_pred - log N) - (-N·KL_null)`, `N = rec["Effective_N"]`.
- Step 3 filter: keep `X_prim > 0.03`, drop rows with `X_rec < 0.03 and X_prim < 0.09`; top tree only.
- No `-chain-timeout` for Go. No patient/sample IDs in commits, tests, docs or logs; Iris only through `hpcgate`.
- Publishing images or pushing branches waits on John.

## Review Focus

1. **A later tumor whose MAF lacks mutations that are in the joint tree** (private to the other tumor): view generation must succeed and those mutations carry no neoantigens in that view → test in Task 3 and the Task 6 stub fixture.
2. **A patient row that fails grouping** (two `order == 1`, a single tumor, duplicate order): reject with a logged count, never drop silently → test in Task 1.
3. **Primary and later JSONs that disagree** (different tree count, scores, clone IDs, e.g. a cached single-sample JSON slipped in): `neoedit_pair.py` raises → test in Task 4.
4. **A pair with no new clones, or where every non-root clone is new** (Σx over kept = 0): no zeroing in the first case; raise `ValueError("no non-new clones")` in the second, never divide by zero → test in Task 4.
5. **3+ tumors per patient**: each later tumor pairs with the primary only (not with each other); primary view reused, `tilde_x` recomputed per pair → test in Task 6 (3-sample stub).

---

### Task 0: Reproduce and fix ALIGNTOIEDB on the Go path

**Files:**
- Modify: whichever of `modules/msk/neoantigenediting/aligntoiedb/main.nf`, `conf/modules.config`, `conf/test_go.config` holds the cause.

**Interfaces:** Produces: ALIGNTOIEDB runs under `-profile test,docker --phylowgs_engine go`.

- [ ] **Step 1:** Run `nf-test test modules/msk/neoantigenediting/aligntoiedb/tests/main.nf.test --profile docker`. Expected: PASS (shows the module itself is fine).
- [ ] **Step 2:** Run the Go e2e: `nextflow run . -profile test,docker -c conf/test_go.config --phylowgs_engine go --outdir /tmp/t0`. Expected now: FAIL with `align_neoantigens_to_IEDB.py: command not found`.
- [ ] **Step 3:** Diff the resolved container and PATH of ALIGNTOIEDB between the python and go runs (`.command.run`, `nextflow config -profile test,docker -c conf/test_go.config | grep -A3 ALIGNTOIEDB`). Fix the cause (most likely a `withName` selector in the Go config that overrides the container or `ext`), not the symptom.
- [ ] **Step 4:** Re-run Step 2. Expected: PASS, annotated JSON produced.
- [ ] **Step 5:** Commit `fix(go): ALIGNTOIEDB container/PATH on the Go path`.

### Task 1: Multisample samplesheet, param and grouping

**Files:**
- Create: `assets/schema_input_multisample.json`, `subworkflows/local/multisample_input/main.nf`, `subworkflows/local/multisample_input/tests/main.nf.test`, `tests/fixtures/multisample/samplesheet_{ok,bad}.csv`
- Modify: `nextflow.config` (`multisample = false`), `nextflow_schema.json`, `subworkflows/local/utils_nfcore_neoqual-nf_pipeline/main.nf:95` (pick schema by `params.multisample`)

**Interfaces:**
- Produces: `MULTISAMPLE_INPUT(ch_rows)` emits `tumors: [meta, maf, facets, hla]` with `meta = [id, patient, order, idx]` (`idx` = 0-based rank of `order` within patient) and `patients: [pmeta, [tumor metas sorted by order]]` with `pmeta = [id: patient, n_samples: S]`; `rejected` count is logged as `multisample: rejected N patients (reason=count …)`.

- [ ] **Step 1:** Write nf-test `groups_valid_patients`: `samplesheet_ok.csv` (patient A: orders 1,2; patient B: orders 1,2,3) → 2 patients, B has `n_samples == 3`, B's tumor with order 3 has `idx == 2`.
- [ ] **Step 2:** Write nf-test `rejects_bad_patients`: `samplesheet_bad.csv` (patient C: two `order == 1`; patient D: one tumor; patient E: orders 1,1,2) plus one valid patient → 1 patient emitted, log contains `rejected 3 patients`.
- [ ] **Step 3:** Run both. Expected: FAIL (subworkflow missing).
- [ ] **Step 4:** Implement `MULTISAMPLE_INPUT` with `groupTuple` on `patient`; schema adds `patient` (string, required) and `order` (integer ≥ 1, required).
- [ ] **Step 5:** Run both + `nf-test test tests/default.nf.test`. Expected: PASS; default snapshot unchanged.
- [ ] **Step 6:** Commit `feat(multisample): samplesheet schema and per-patient grouping`.

### Task 2: Joint PhyloWGS input (CREATEINPUT_MULTI) and a 2-sample fixture

**Files:**
- Create: `modules/local/phylowgs/createinputmulti/{main.nf,meta.yml,tests/main.nf.test}`, `tests/fixtures/multisample/make_fixture.py`, `tests/fixtures/multisample/{s1,s2}.maf`, `{s1,s2}.cnvs.txt`
- Modify: `conf/modules.config` (same `ext.args` as `PHYLOWGS_CREATEINPUT`)

**Interfaces:**
- Consumes: Task 1 `patients` channel joined with per-tumor `[meta, maf, cnv]` from `PHYLOWGS_PARSECNVS`.
- Produces: `PHYLOWGS_CREATEINPUTMULTI(tuple val(pmeta), path(mafs), path(cnvs))` → `phylowgsinput: [pmeta, cnv_data.txt, ssm_data.txt]`, `order: [pmeta, sample_order.tsv]` (`index\tsample`), `imputed: [pmeta, n_imputed]` (stdout count of union sites absent from ≥1 MAF).

- [ ] **Step 1:** Write `make_fixture.py` (deterministic, seed 0): S2 = the module's existing test MAF with `t_alt_count`/`t_ref_count` scaled by 0.6–1.4 and 10% of rows dropped; S2 CNVs = S1 CNVs. Commit the generated files (synthetic, no real IDs).
- [ ] **Step 2:** Write nf-test `two_samples`: assert every `ssm_data.txt` row's `a` and `d` have 2 comma-separated values, row count = union of the two MAFs' SNV/indel keys after filters, `sample_order.tsv` = `0\ts1`, `1\ts2`, imputed count > 0.
- [ ] **Step 3:** Run. Expected: FAIL.
- [ ] **Step 4:** Implement: command `create_phylowgs_inputs.py --cnvs S1=… --cnvs S2=… ${args} --vcf-type S1=maf --vcf-type S2=maf S1=… S2=…`, sample k from `order` rank.
- [ ] **Step 5:** Run. Expected: PASS.
- [ ] **Step 6:** Commit `feat(multisample): joint PhyloWGS input creation`.

### Task 3: Per-tumor view of a joint fit (`select_sample_view.py`)

**Files:**
- Create: `bin/select_sample_view.py`, `modules/local/phylowgs/selectview/{main.nf,meta.yml}`, `tests/python/test_select_sample_view.py`, `tests/python/fixtures/joint_summ_s2.json`

**Interfaces:**
- Produces: `select_view(summ: dict, index: int) -> dict` (deep copy; every `trees[*].populations[*].cellular_prevalence` and any `cellular_prevalence_std`/`phi` lists replaced by `[v[index]]`); CLI `select_sample_view.py --summ IN.json.gz --index i --out OUT.json.gz`; module `PHYLOWGS_SELECTVIEW(tuple val(meta), path(summ))` → `[meta, <tumor>.summ.json.gz]` (meta carries `idx`, `patient`, `engine`). `muts.json` and `mutass.zip` are passed through unchanged.

- [ ] **Step 1:** Tests: `test_view_picks_index` (index 1 → every population's list == `[original[1]]`); `test_llh_and_structure_unchanged`; `test_index_out_of_range_raises` (`index == S` → `IndexError`); `test_single_sample_input_index0_is_identity`.
- [ ] **Step 2:** Run `uv run --with pytest pytest tests/python/test_select_sample_view.py -v`. Expected: FAIL.
- [ ] **Step 3:** Implement.
- [ ] **Step 4:** Run. Expected: PASS.
- [ ] **Step 5:** Review Focus 1: real check in Task 6 stub (S2's MAF lacks 10% of tree mutations; NEOANTIGENINPUT must succeed). Note it in the module's meta.yml.
- [ ] **Step 6:** Commit `feat(multisample): per-sample view of joint summ.json`.

### Task 4: `neoedit_pair.py`: contract, tilde_x, step 4, step 3

**Files:**
- Create: `bin/neoedit_pair.py`, `tests/python/test_neoedit_pair.py`, `tests/python/fixtures/ref_pair/{prim,rec}.json` (one pair from LukszaLab/NeoantigenEditing@6877bf2 `data/Patient_data`, with `id`/`patient` fields replaced by `ref_prim`/`ref_rec`, `mutations`/`neoantigens` dropped), `tests/python/fixtures/ref_pair/expected.json` (`tilde_x` per clone per tree for both views; the authors' Σ_I, Σ_P, Effective_N for that sample from `fitness_weights.txt`)

**Interfaces:**
- Produces:
  - `check_pair(prim: dict, rec: dict) -> None` (raises `ValueError` naming the mismatch)
  - `set_tilde_x(prim: dict, rec: dict, thr: float = 0.03) -> int` (sets `tilde_x` on both, returns number of new clones summed over trees)
  - `fit_step4(prim, rec, seed: int = 0) -> dict` with keys `Sigma_I, Sigma_P, KL_prediction, KL_null, N_eff, delta_ll, n_trees, n_clones_new`
  - `step3_table(prim, rec, weights: dict) -> pandas.DataFrame` columns `clone, X_prim, X_rec, X_pred, fitness, obs_ratio, model_ratio`
  - CLI `neoedit_pair.py --primary P.json --later R.json --engine E --prefix OUT` → `OUT.step4.json`, `OUT.step3_clones.tsv`, `OUT.{primary,later}.tilde.json`
- Authors' functions (`set_fitness_on_a_tree`, `get_property`, `KL_*`, `predict*`, `optimize_weights`, `compute_predicted_cumulative_frequencies`) are copied with attribution; only change: `optimize_weights` passes `seed` to `basinhopping` and step 3's `predict_on_a_tree` keeps using `x`, step 4's uses `tilde_x`, as in the originals (keep them as two named functions: `predict_x` and `predict_tilde_x`).

- [ ] **Step 1:** Tests:
  - `test_tilde_x_matches_reference` (all trees, both views, abs tol 1e-6)
  - `test_cutoff_is_strict` (clone with X_prim exactly 0.03 is not new)
  - `test_no_new_clones_is_plain_renormalisation`
  - `test_all_nonroot_new_raises` (`ValueError("no non-new clones")`)
  - `test_check_pair_rejects_score_mismatch`, `…_tree_count_mismatch`, `…_clone_id_mismatch`
  - `test_step4_with_published_weights` (fix Σ to the authors' values → recompute delta_ll; then `fit_step4` delta_ll ≥ that value − max(0.5, 1%))
  - `test_step3_filters` (synthetic tree: clones at X_prim 0.02 / (0.05, X_rec 0.01) / (0.10, 0.01) → rows kept: only the 0.10 one)
- [ ] **Step 2:** Run `uv run --with pytest,numpy,scipy,pandas pytest tests/python/test_neoedit_pair.py -v`. Expected: FAIL.
- [ ] **Step 3:** Implement.
- [ ] **Step 4:** Run. Expected: PASS (step 4 test may take ~1–3 min; mark `@pytest.mark.slow`).
- [ ] **Step 5:** Commit `feat(neoedit): per-pair tilde_x, step 4 and step 3`.

### Task 5: NEOEDIT_PAIR module

**Files:**
- Create: `modules/local/neoedit/pair/{main.nf,meta.yml,environment.yml,tests/main.nf.test}`; if needed `modules/local/neoedit/pair/Dockerfile`

**Interfaces:**
- Consumes: Task 4 CLI.
- Produces: `NEOEDIT_PAIR(tuple val(meta), path(primary_json), path(later_json))` → `step4: [meta, *.step4.json]`, `step3: [meta, *.step3_clones.tsv]`, `annotated: [meta, *.tilde.json]`; `meta = [id: "<patient>__<later>__<engine>", patient, later, engine]`.

- [ ] **Step 1:** Check `docker run --rm ghcr.io/mskcc-omics-workflows/neoantigen-editing:1.1 python -c "import scipy, pandas, numpy"`. Exit 0 → use it; else write the Dockerfile (`python:3.11-slim`, pinned numpy/scipy/pandas) and use `params.neoedit_pair_container` (default the local tag; publishing waits on John).
- [ ] **Step 2:** nf-test `ref_pair` on Task 4's reference fixture: outputs exist, step4 JSON has the 8 keys.
- [ ] **Step 3:** Run. Expected: FAIL → implement → PASS.
- [ ] **Step 4:** Commit `feat(neoedit): NEOEDIT_PAIR module`.

### Task 6: Wire the multisample workflow

**Files:**
- Create: `subworkflows/local/multisample_neoedit/main.nf`, `tests/multisample.nf.test`, `conf/test_multisample.config`, `tests/fixtures/multisample/samplesheet_stub.csv` (patient A: 2 tumors; patient B: 3 tumors, fixture MAFs)
- Modify: `workflows/neoqual-nf.nf` (branch on `params.multisample`), `subworkflows/msk/phylowgs/main.nf` (accept pre-built joint input: add `take` `ch_joint_input` or a sibling subworkflow `PHYLOWGS_JOINT`, builder's choice; single-sample path unchanged)

**Interfaces:**
- Consumes: Tasks 1, 2, 3, 5; existing `GENERATE_MUTATED_PEPTIDES`, `NETMHCSTABANDPAN`, `NEOANTIGENUTILS_NEOANTIGENINPUT` (args add `--top_n_trees 5`), `NEOANTIGEN_EDITING`.
- Produces: outputs under `outdir/<patient>/neoedit/` and a collected `outdir/neoedit_step4.tsv` (one row per pair × engine).
- Join keys: per-tumor channels by `meta.id`; joint outputs fan out to tumors by `(patient)`, then `meta.engine` added (`python`, `go`); pairs = primary view (`order == 1`) × each later view, same `(patient, engine)`.

- [ ] **Step 1:** nf-test `multisample_stub` (`-stub`, engine `both`): asserts 1 + 2 = 3 pairs × 2 engines = 6 `step4.json`; `neoedit_step4.tsv` has 6 rows; patient B's two pairs share the same primary view file.
- [ ] **Step 2:** nf-test `single_sample_unchanged`: `tests/default.nf.test` snapshot still matches.
- [ ] **Step 3:** Run. Expected: FAIL → implement → PASS.
- [ ] **Step 4:** One real (non-stub) run of patient A from the fixture with `-profile test_multisample,docker --phylowgs_engine both` and short chains (`-B 10 -s 20`, 2 chains) to show end-to-end, including Go write-results with S=2: assert Go `summ.json` populations have `len(cellular_prevalence) == 2`.
- [ ] **Step 5:** Commit `feat(multisample): per-patient joint PhyloWGS to NeoantigenEditing steps 3–4`.

### Task 7: Samplesheet builder (`neoantigen_reporun/make_samplesheet.py --multisample`)

**Files (repo `neoantigen_reporun`):**
- Modify: `make_samplesheet.py`
- Create: `tests/test_make_samplesheet_multisample.py`

**Interfaces:**
- Produces: `assign_order(tumor_names: list[str]) -> dict[str, int] | None` (None = ambiguous); CLI `--multisample` writes the 6-column sheet and logs counts by reason.

- [ ] **Step 1:** Tests with synthetic names (`XXXXXX-P001-a`, `XXXXXX-M001-a`, `XXXXXX-T001-a`, `XXXXXX-T002-a`, …): P then M → {P:1, M:2}; P, M001, M002 → 1,2,3; T001, T002 → 1,2; M and T both without P → None; P + M + T → None; single tumor → None.
- [ ] **Step 2:** Run → FAIL → implement (patient = name part before the first `-`; letter + counter from the second part) → PASS.
- [ ] **Step 3:** Commit `feat(samplesheet): multisample mode with P/M and counter order`.

### Task 8: Pilot on Iris and engine comparison

**Files:**
- Create: `neoantigen_reporun/scripts/select_pilot.py`, `neoantigen_reporun/scripts/select_pilot.sbatch`, `neoantigen_reporun/scripts/engine_compare.py`, `neoantigen_reporun/tests/test_engine_compare.py`

**Interfaces:**
- `select_pilot.py --master-results DIR --out sel.tsv` applies spec §8 (one P + one M, both with annotated JSON and FACETS, 200–1000 SSMs each, union ≤ 1500, FGA lower-middle tercile) and prints only counts per filter. Writes `sel.tsv` on Iris only.
- `engine_compare.py --step4 neoedit_step4.tsv --chains DIR --out engine_compare.tsv`: per patient, Python vs Go vs Python seed 2: median-chain LLH, best LLH, K in top-5, Σ_I, Σ_P, delta_ll.

- [ ] **Step 1:** Test `engine_compare.py` on a 2-patient synthetic table (expected columns and the `py_vs_py` spread column). Run → FAIL → implement → PASS.
- [ ] **Step 2:** `hpcgate submit --local scripts/select_pilot.sbatch -D <iris work dir>`; expect a count per filter and 3–5 selected patients (pick across the size range).
- [ ] **Step 3:** Build the pilot samplesheet on Iris (Task 7 CLI), launch the pipeline via `hpcgate submit` with `--multisample --phylowgs_engine both`, plus a Python-only rerun with a second seed.
- [ ] **Step 4:** On completion: run `engine_compare.py`; check spec §8 pass criteria 1, 2 and 4; record criterion 3's table for John. Write counts and conclusions (no IDs) to the vault session log.

---

## Self-review (2026-12-15)

- **Spec coverage:** §5.1 → T1, T7; §5.2 CREATEINPUT_MULTI → T2, view step → T3 (replaces the spec's `--sample_index` utils change: generate_input reads cellular_prevalence only from summ.json, so a summ rewrite needs no utils release; spec §5.2/§10.1 updated to say so), NEOEDIT_PAIR → T4–T5, engines → T6; §5.3 outputs → T5–T6; §6 → T4; §7 risk 1 → T0, risk 2 → T6 step 4, risk 3 → T2 imputed count, risk 6 → Review Focus 1; §8 → T8. `n_clones_new` and imputed counts are reported. No gaps found.
- **Step scan:** Removed "handle edge cases" style lines; every test step names its assertions. T6's subworkflow split (`take` vs sibling) is explicitly left to the builder.
- **Type consistency:** `meta.idx` (T1) is the `--index` in T3; `meta.engine` set in T6 is used in T5's `meta.id`; `fit_step4` keys match the TSV columns in spec §5.3 and T8.
- **Review Focus:** all five have tests in the owning task (T3/T6, T1, T4, T4, T6).
- **Proportion:** plan ≈ 1.7× spec length, almost no code bodies.
