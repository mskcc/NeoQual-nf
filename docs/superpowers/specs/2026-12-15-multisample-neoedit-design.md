# Multi-sample (per-patient) neoantigen pipeline with NeoantigenEditing steps 3–4

Date: 2026-12-15. Branch: `feat/multisample-neoedit`, off `feat/phylowgs-go-native` (4db5652), which is off
`feature/release_candidate_2.0.0` ("v2").

## 1. Intent

Two goals in one piece of work:

1. **Per-patient NeoantigenEditing steps 3 and 4.** For each patient with a primary tumor and one or more later
   tumors, fit one joint PhyloWGS tree over all of that patient's tumors, then run the Łuksza et al. 2022
   (Nature, "Neoantigen quality predicts immunoediting in survivors of pancreatic cancer";
   code: github.com/LukszaLab/NeoantigenEditing) clone-composition prediction (step 3) and the fitness-vs-neutral
   log-likelihood score (step 4), **per patient**, not as a cohort aggregate.
2. **Test the Go PhyloWGS port (`phylowgs-go`) on multi-sample input**, which it accepts but has never been
   validated on with real data (only an April 2026 S=3 simulation, pre CNV/straggler fixes, where Go was clearly
   worse and ~50x slower per sample). Python PhyloWGS is the reference: it is known to work multi-sample.

The pipeline's normal single-sample behaviour must not change when the new mode is off.

## 2. Goals, non-goals, anti-goals

Goals
- New pipeline mode that takes a patient-level samplesheet, builds one joint PhyloWGS fit per patient, and emits
  per pair (primary, later tumor): step 4 outputs and a step 3 per-clone table.
- PhyloWGS engine selectable as today (`--phylowgs_engine python|go|both`); in this mode `both` runs the whole
  downstream (neoantigen input, fitness, steps 3–4) on each engine's trees so engines can be compared on the final
  numbers, not only on trees.
- A pilot of 3–5 patients (P+M, exactly two tumors) run with `both`, plus a comparison report.

Non-goals
- The paper's cohort-level outputs (LTS/STS aggregation, Fig. 4b correlations, the paper's pancreas
  `fitness_weights.txt`). We have no LTS/STS split.
- `new_x` (see §6). Not used by steps 3 or 4.
- Re-genotyping BAMs at union sites (see §7 risk 3).
- Running the whole cohort. Pilot first; scaling is a later decision.

Anti-goals (would make this a failure even if it runs)
- Primary and recurrent JSONs that do not share the same trees, clone IDs and scores (step 3/4 silently compare
  unrelated clones).
- Any change to single-sample outputs when the mode is off.
- Treating Go as validated for multi-sample because it *ran*: the pilot must compare against Python.

## 3. Decisions already made (by John)

- Approach A: implement inside the pipeline, branched from `feat/phylowgs-go-native` (chosen over a Python-only
  branch off RC 2.0.0, and over standalone scripts first).
- Run step 4 per patient; also produce the step 3 per-clone table ("both are good for now").
- Tumor order: P = primary, M = later. Within a letter, lower counter = earlier (T01 before T02), for now.
  (Tumor names look like `<patient6>-<letter><counter>-x`; the 6-character part is shared per patient.)
- Patient key = the shared patient part of the tumor ID; no ID-key files, no P- to C- mapping.

## 4. Approaches considered

| | Approach | Trade-off | Outcome |
|---|---|---|---|
| A | Pipeline branch off `feat/phylowgs-go-native` | Both goals in one place, Go tested through the real pipeline; inherits the unmerged Go branch and its ALIGNTOIEDB container bug | **Chosen** |
| B | Branch off RC 2.0.0, Python only; Go tested by standalone runs on the same inputs | Cleaner lineage; Go test outside the pipeline; rework to add Go later | Rejected |
| C | Standalone scripts on 3–5 patients first, port later | Fastest Go answer; most work done twice | Rejected |

Within A, **one joint fit per patient over all tumors** (the paper: "joint multisample phylogenies for all tumours
from each patient") rather than one fit per pair. *My call, not John's.* Per-pair fits would give a patient with two
recurrences two different trees. Consequence: patients with 3+ tumors exercise Go at S≥3; the pilot avoids them.

## 5. Design

### 5.1 Input
- New param `--multisample` (bool, default false). Off = today's pipeline unchanged.
- Samplesheet in this mode adds two columns: `patient` (string) and `order` (int, 1 = primary, 2.. = later in
  time). Schema: `assets/schema_input_multisample.json` (or a conditional in the existing schema; builder's call).
  Validation: each patient has exactly one `order == 1`, orders unique per patient, ≥2 tumors per patient; patients
  failing this are **rejected with a logged count**, not silently dropped.
- The naming rule (P/M, counter) lives in the samplesheet builder, not the pipeline: extend
  `neoantigen_reporun/make_samplesheet.py` (separate repo) with a `--multisample` output that applies §3's rule and
  writes `patient` and `order`. Patients with both M and T tumors are ambiguous: exclude and count them.

### 5.2 Flow (multisample mode)

```
per tumor:   PHYLOWGS_PARSECNVS                       (existing, unchanged)
             GENERATE_MUTATED_PEPTIDES, NETMHCSTABANDPAN (existing, unchanged; per tumor)
per patient: PHYLOWGS_CREATEINPUT_MULTI  (new local module)  -> ssm_data.txt, cnv_data.txt (S columns)
             PHYLOWGS_MULTIEVOLVE / MULTIEVOLVEGO + WRITERESULTS(GO)   (existing modules, meta = patient)
fan out:     per (patient, tumor i, engine): PHYLOWGS_SELECTVIEW (index i) -> NEOANTIGENUTILS_NEOANTIGENINPUT
             NEOANTIGEN_EDITING (ALIGNTOIEDB + COMPUTEFITNESS)   (existing, per tumor view)
per pair:    NEOEDIT_PAIR (new local module): (primary view, later view i) -> tilde_x, step 4, step 3
```

- **CREATEINPUT_MULTI**: same container (`phylowgs:v1.5.2-msk`) and script as `PHYLOWGS_CREATEINPUT`
  (`create_phylowgs_inputs.py` already takes repeated `--cnvs Sk=…`, `--vcf-type Sk=maf`, `Sk=<maf>`). Sample k
  follows `order`; record the order→index mapping in a sidecar `sample_order.tsv` and carry it in meta. Same
  `ext.args` (RC 2.0.0 filters) as the single-sample module. Union of variants across tumors; a variant absent from
  one MAF is imputed by the script (alt = 0 at imputed depth); accepted for the pilot, logged per patient
  (count of imputed sites).
- **MULTIEVOLVE(GO)/WRITERESULTS(GO)**: unchanged modules, keyed by patient. Same chain count, seeds per patient
  (go-native branch's per-sample seed rule applied to the patient), no `-chain-timeout` (project rule). Walltime /
  memory from `multievolve_walltime.config`; joint runs are bigger (union SSMs, S× likelihood), so set
  `time = 2 × Python estimate` for the pilot.
- **NEOANTIGENINPUT per tumor view**: `generate_input.py` (neoantigen-utils 1.6.1) reads clone frequencies only
  from `summ.json` (`trees[*].populations[*].cellular_prevalence[0]`, in `compute_purity` and
  `_assign_frequencies`); the tree directory holds only mutation assignments. So a small new step
  `PHYLOWGS_SELECTVIEW` (`bin/select_sample_view.py`) writes one `summ.json` per tumor with every
  `cellular_prevalence` list replaced by `[cp[i]]`; generate_input then runs unchanged. No neoantigen-utils
  release needed (a `--sample_index` flag there is a later cleanup). Purity stays "sum of the root's children's
  cellular_prevalence" (identical to the authors' own `__init_phylowgs`, which John supplied). Use
  `--top_n_trees 5`; tree choice is by joint `llh`, so all views of a patient get the same 5 trees in the same
  order. Inputs per view: that tumor's MAF, HLA, netMHC TSVs; the view's summ; the patient's shared muts/mutass.
- **NEOANTIGEN_EDITING**: unchanged (per view). Produces `Effective_N`, `F_I`, `F_P` per clone.
- **NEOEDIT_PAIR** (new local module, Python, container with numpy/scipy/pandas — the `neoantigen-editing:1.1`
  image if it has scipy; else a small new image): one task per (patient, later tumor i, engine):
  1. Contract checks (raise, not warn): both JSONs have the same number of trees, same `score` per tree, same
     clone_id set per tree; per tree root X = 1 and x = X − Σ child X ≥ −1e-6.
  2. `tilde_x` per §6 on both views.
  3. Step 4: `optimize_weights` (basinhopping, Σ_I, Σ_P ∈ [0, 10], niter 500, as in the authors' code), then
     `KL_prediction`, `KL_null`, BIC-corrected Δ log-likelihood with `N_eff = rec.Effective_N`.
  4. Step 3: predicted x/X on the primary view with the fitted Σ (in-sample), per-clone table for the top tree
     with the authors' filters (X_prim > 0.03; drop X_rec < 0.03 and X_prim < 0.09).
  Functions are taken from the authors' `predictions_aggregated_loglikelihood_scores.py` and
  `predictions_clones.py` (at commit 6877bf2), with the glob/cohort `__main__` removed; cite them in the module.
  Fix a basinhopping seed for reproducibility.

### 5.3 Outputs (per patient, under `outdir/<patient>/neoedit/`)
- `<patient>__<later>__<engine>.step4.json` and a row in `neoedit_step4.tsv`: Sigma_I, Sigma_P, KL_prediction,
  KL_null, N_eff, delta_ll, n_trees, n_clones_new (zeroed by tilde_x), engine, and the per-view dropped-SSM
  metric of the pair's primary and later views as `primary_*` / `later_*` columns: `n_ssm_joint`, `n_ssm_kept`,
  `n_ssm_dropped`, `frac_ssm_dropped`, `n_clones_emptied`, `n_clones_partial`. They come from
  `NEOEDIT_VIEWMETRICS` (`bin/view_ssm_metrics.py`), per view and top tree, comparing the joint fit's per-clone
  `num_ssms` (the view's `summ.json`, untouched by `select_sample_view`) with `len(clone_mutations)` of the view's
  `*_input.json` (from `generate_input.py`, before `compute_fitness` deletes `clone_mutations`); a clone is
  `emptied` when it had joint SSMs and kept none, `partial` when it kept fewer than joint. This replaces the
  `n_empty_clones_*` (`TMB == 0`) columns of 2026-12-15, which were wrong: `generate_input` does not write TMB
  per clone, and TMB-style logic cannot see a clone that lost its own mutations while its parent kept theirs.
  `<view>.ssm_metrics.tsv` is also published under `outdir/<patient>/neoedit/`. `params.multisample_fail_on_drop`
  (default false for now; will default to true once patient-level inputs use the union MAF, because per-tumor MAFs
  still drop by design) adds `--fail-on-drop`, which fails a view with `n_ssm_dropped > 0`.
- `<patient>__<later>__<engine>.step3_clones.tsv`: clone, X_prim, X_rec, X_pred, fitness, obs ratio, model ratio.
- The per-view annotated JSONs (as today, with `tilde_x` added).
- Pilot only: `engine_compare.tsv` (see §8).

## 6. tilde_x (solved 2026-12-14; not in the authors' repo)

Reverse-engineered from the authors' published patient data and reproduced **exactly in all 550 reference trees**
(275 pairs × 2 views, tol 1e-6). Kill checks: zeroing whole subtrees fits 217/275; cutoff 0.0301 fits 273/275.
- A clone is **new** if `X_prim < 0.03` and `X_rec ≥ 0.03` (inclusive frequencies, same clone in the two views).
- `tilde_x = x / Σ x` over clones that are not new and have x > 0; 0 for new clones and x = 0 clones (root).
- Applied to both views. The primary view's `tilde_x` depends on which later tumor it is paired with, so it is
  computed per pair inside NEOEDIT_PAIR, never stored as a property of the primary tumor alone.
- Check script and reference: vault `Work/ClaudeCode/neoantigen_reporun/scripts/tilde_x_rule_check.py`; the
  NEOEDIT_PAIR unit tests must include ≥1 reference pair from the authors' `data/Patient_data` with expected
  `tilde_x` and the published step 4 result for that sample (the authors' fitted weights in `fitness_weights.txt`
  are a regression target for `optimize_weights`).

## 7. Constraints and known risks

1. **ALIGNTOIEDB fails on the Go path** ("align_neoantigens_to_IEDB.py: command not found", 4/4 samples,
   2026-11-10), though both paths use `neoantigen-editing:1.1`. Cause unknown. Must be reproduced and fixed before
   the pilot; first build task.
2. **Go write-results is untested for S>1** (cellular_prevalence length, muts.json layout). Pilot check.
3. **Imputed absent variants** (alt = 0 at imputed depth) bias private clones; accepted for pilot, counted.
4. **CN-heavy samples** show unexplained single-chain LLH jumps; keep them out of the main pilot set.
5. **Order is naming-convention only**; no collection dates. The `order` column makes it explicit and replaceable.
6. **A private mutation's neoantigens** exist only in its own tumor's netMHC output; `generate_input` must tolerate
   tree mutations absent from the view's MAF (verify; add a test).
7. Cluster: Iris `cmobic_cpu`, 7-day limit; reach Iris only via `hpcgate`; no IDs in commits, docs or logs.

## 8. Pilot and success criteria

Selection: 3–5 patients with exactly one P and one M tumor, both with NeoQual annotated JSON and FACETS, each tumor
200–1000 SSMs, union ≤ ~1500, lower-middle FGA; spread across that size range. Selection runs as a submitted
read-only job (login-node query exceeds hpcgate's 55 s cap). Engine `both`, same inputs and seeds per patient.

Pass:
1. Python joint run completes for every pilot patient; NEOEDIT_PAIR contract checks pass; step 4 and step 3
   outputs produced end to end for ≥1 patient (then all).
2. Go completes at the same chain count without OOM/timeout; median-chain LLH and K within the Python seed spread
   (one extra Python seed per patient gives the spread); Go summ.json has cellular_prevalence length S.
3. Δ log-likelihood and fitted Σ: report Go vs Python per patient next to Python-vs-Python-other-seed. No pass
   threshold set yet; John decides after seeing the table.
4. Mode off: single-sample nf-test snapshots unchanged.

## 9. Left to the builder
- Schema mechanics (separate schema file vs conditional), module/test layout, channel plumbing.
- Container for NEOEDIT_PAIR (reuse vs new) after checking for scipy.
- Exact walltime/memory numbers, within §5.2's rule.
- How `both` duplicates the downstream (meta.engine tag is the suggested route).

## 10. Builder-check answers (Claude's calls, 2026-12-15; John to review)

John asked Claude to settle the builder's open questions itself. Each is a call, not a decision of John's.

1. **No neoantigen-utils change.** Superseded by the summ.json view step (§5.2), found while planning:
   avoids publishing a 1.6.4 image and the PATH-shadowing risk of a bin override.
2. **Test data.** No multi-sample fixture exists. Build a synthetic 2-sample fixture from the module's existing
   single-sample test inputs (second sample = same MAF with read counts perturbed and a few variants dropped, plus
   a second CNV file); small enough for nf-test stub and one real run. No real patient data in the repo.
3. **Step 4 regression target.** `optimize_weights` (basinhopping) is stochastic; with a fixed seed, accept the
   authors' published Σ for the reference pair when our Δ log-likelihood is within 1% (or 0.5 nats) of the value
   recomputed with their published Σ; Σ itself may differ where the KL surface is flat.
4. **NEOEDIT_PAIR container.** Use `neoantigen-editing:1.1` if `python -c "import scipy"` succeeds in it; otherwise
   a `python:3.11` + numpy/scipy/pandas image built from a Dockerfile in the module (publishing waits on John;
   pilot uses a local Singularity build on Iris).
5. **ALIGNTOIEDB.** First task: run the module's nf-test and the Go-path 4-sample e2e config; inspect the
   container's PATH and `/usr/bin` for the script. Fix in this branch (module script or container tag), not
   worked around.
6. **`both` engine downstream.** Tag `meta.engine = 'python'|'go'`; key fan-out joins by (patient, tumor, engine).
   Single-sample mode keeps today's `both` behaviour (Python downstream only).
7. **Pilot patient selection** runs as a submitted read-only job on Iris reading NeoQual MASTER_RESULTS and
   per-pair SSM counts; it writes only counts and an ID-bearing selection file on Iris (never copied to Mac/git).
