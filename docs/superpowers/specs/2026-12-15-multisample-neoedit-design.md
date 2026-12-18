# Multi-sample (per-patient) neoantigen pipeline with NeoantigenEditing steps 3–4

> **STATUS (2026-12-17, updated 2026-12-18): PARTLY SUPERSEDED.** Read
> `docs/superpowers/specs/2026-12-17-gbcms-genotyped-maf-amendment.md` first; it is authoritative
> wherever the two disagree, and its §2 lists section by section what still stands. In short:
> **NeoantigenEditing steps 3 and 4 are dropped entirely** (§1 goal 1, §3, §5.2's `NEOEDIT_PAIR`
> bullet, §5.3's step-4/step-3 outputs, §6 `tilde_x`, §7 risk 10 and §8 criteria 1 and 3 are
> superseded), and the **pooled-MAF / imputed-absent-variant approach is replaced** by genotyping
> every union site in every one of a patient's BAMs with GetBaseCountsMultiSample (§5.2's
> `CREATEINPUT_MULTI` bullet and §7 risk 3 are superseded; the patient-level samplesheet gains
> `bam` and `bai` columns, extending §5.1). Everything else — the joint fit, the per-tumor views,
> the union annotation MAF, the peptide/netMHC stage, the per-tumor Option B tables, the presence
> matrix and the HLA gate — stands. Later rulings (2026-12-18): zero-depth cells are floored to
> `a = 1, d = 1` (Ruling 15), a GBCMS or splitter failure fails only that patient (Ruling 16), and
> GBCMS counts bases with quality >= `gbcms_min_base_quality` (default 15; Ruling 17).
> Implementation plan: `docs/superpowers/plans/2026-12-17-gbcms-genotyped-maf.md`. How to run the
> mode as built: `docs/superpowers/README-multisample.md`.

Date: 2026-12-15 (updated 2026-12-16, see "Changes since 2026-12-15" at the end). Branch
`feat/multisample-neoedit`, off `feat/phylowgs-go-native` (4db5652), which is off
`feature/release_candidate_2.0.0` ("v2").

**Dual-mode contract.** The sample-level (single-sample) path is unchanged: `--multisample` is false by default and
that path keeps today's DAG. The patient-level path is opt-in via `--multisample`. Equivalence between old and new
code paths (and between plain, scattered and deduplicated netMHCpan runs) is judged on the computed VALUES
(`*_input.json` / annotated: neoantigen quality, Kd, KdWT, R, fitness) within tolerance, **not on bytes**: many
peptide IDs change by design. Harness: `bin/compare_input_values.py` (N0).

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
- Re-genotyping BAMs at union sites (see §7 risk 3). **SUPERSEDED 2026-12-17:** every union site is now
  genotyped in every BAM of the patient (amendment Ruling 2).
- Running the whole cohort. Pilot first; scaling is a later decision.

Anti-goals (would make this a failure even if it runs)
- Primary and recurrent JSONs that do not share the same trees, clone IDs and scores (step 3/4 silently compare
  unrelated clones).
- Any change to single-sample outputs when the mode is off.
- Treating Go as validated for multi-sample because it *ran*: the pilot must compare against Python.

## 3. Decisions already made (by John)

- Approach A: implement inside the pipeline, branched from `feat/phylowgs-go-native` (chosen over a Python-only
  branch off RC 2.0.0, and over standalone scripts first).
- Run step 4 per patient; also produce the step 3 per-clone table ("both are good for now"). **SUPERSEDED
  2026-12-17:** steps 3 and 4 are dropped (amendment Ruling 1).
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
             MAF_NORMALISE_CHROM                      (bare chromosome names; before PhyloWGS)
per patient: HLA_CHECK (BEFORE netMHC), PATIENT_UNION_MAF, GENERATE_MUTATED_PEPTIDES + PEPTIDE_RENAME_IDS +
             NETMHCSTABANDPAN (or NETMHC_SCATTER) + PEPTIDE_RESTORE_IDS on the UNION MAF
             (as built, N5: subworkflows/local/multisample_peptides; no per-tumor peptide/netMHC task runs)
per patient: PHYLOWGS_CREATEINPUT_MULTI  (new local module)  -> ssm_data.txt, cnv_data.txt (S columns)
             PHYLOWGS_MULTIEVOLVE / MULTIEVOLVEGO + WRITERESULTS(GO)   (existing modules, meta = patient)
fan out:     per (patient, tumor i, engine): PHYLOWGS_SELECTVIEW (index i) -> NEOANTIGENUTILS_NEOANTIGENINPUT
             NEOANTIGEN_EDITING (ALIGNTOIEDB + COMPUTEFITNESS)   (existing, per tumor view)
per pair:    NEOEDIT_PAIR (new local module): (primary view, later view i) -> tilde_x, step 4, step 3
```

**SUPERSEDED 2026-12-17** (diagram): no `NEOEDIT_PAIR`; GBCMS genotyping sits between the union MAF and
`CREATEINPUT_MULTI`. The flow as built is in the amendment's §4 and in `README-multisample.md`.

- **CREATEINPUT_MULTI** — **SUPERSEDED in part 2026-12-17** (amendment Rulings 6-8, 15): its inputs are now
  the per-tumor GBCMS-genotyped MAFs (every variant has a measured count in every tumor), so the script's
  imputation never fires and the imputed-sites counter is removed; zero-depth cells reach it as `a = 1, d = 1`.
  The sentence on imputation below is historical. Original: same container (`phylowgs:v1.5.2-msk`) and script as `PHYLOWGS_CREATEINPUT`
  (`create_phylowgs_inputs.py` already takes repeated `--cnvs Sk=…`, `--vcf-type Sk=maf`, `Sk=<maf>`). Sample k
  follows `order`; record the order→index mapping in a sidecar `sample_order.tsv` and carry it in meta. Same
  `ext.args` (RC 2.0.0 filters) as the single-sample module. Union of variants across tumors; a variant absent from
  one MAF is imputed by the script (alt = 0 at imputed depth); accepted for the pilot, logged per patient
  (count of imputed sites).
- **MULTIEVOLVE(GO)/WRITERESULTS(GO)**: unchanged modules, keyed by patient. Same chain count, seeds per patient
  (go-native branch's per-sample seed rule applied to the patient), no `-chain-timeout` (project rule). walltime /
  memory (as built, `conf/modules.config`): Python joint `time = 168.h` flat at every attempt (2 x 120.h would exceed
  the 7-day limit); Go joint `time = min(144.h * attempt, 168.h)`, `memory = 80.GB * attempt`.
- **NEOANTIGENINPUT per tumor view**: `generate_input.py` (neoantigen-utils 1.6.1) reads clone frequencies only
  from `summ.json` (`trees[*].populations[*].cellular_prevalence[0]`, in `compute_purity` and
  `_assign_frequencies`); the tree directory holds only mutation assignments. So a small new step
  `PHYLOWGS_SELECTVIEW` (`bin/select_sample_view.py`) writes one `summ.json` per tumor with every
  `cellular_prevalence` list replaced by `[cp[i]]`; generate_input then runs unchanged. No neoantigen-utils
  release needed (a `--sample_index` flag there is a later cleanup). Purity stays "sum of the root's children's
  cellular_prevalence" (identical to the authors' own `__init_phylowgs`, which John supplied). Use
  `--top_n_trees 5`; tree choice is by joint `llh`, so all views of a patient get the same 5 trees in the same
  order. Inputs per view (updated 2026-12-16; **supersedes** "that tumor's MAF ... netMHC TSVs"): the patient's UNION MAF
  (bare chromosome names, `PATIENT_UNION_MAF`) and the patient's union netMHC TSVs, not per-tumor ones; the view's
  summ; the patient's shared muts/mutass; and the PRIMARY tumor's HLA file (the alleles netMHC ran with --
  HLA_CHECK has already proved every tumor of the patient carries them). Wired as built (N5). Both the union MAF and
  the view's own summ are checked BY NAME (`MULTISAMPLE_NEOEDIT.checkViewInputs`): a view handed another tumor's MAF
  or another view's summ fails the run there, instead of surfacing later as a dropped-SSM count or a clone mismatch,
  so neither `PATIENT_UNION_MAF` nor `PHYLOWGS_SELECTVIEW` may be given an `ext.prefix`.
  - **Union MAF**: one row per variant key (chr/`chr` prefix and `M`/`MT` unified); annotation conflicts between
    tumors are errors (same VEP run assumed); metrics (`n_variants_union`, private/duplicate/conflict counts) written
    per patient.
  - **HLA check** (`HLA_CHECK`), runs BEFORE netMHC because netMHC runs once per patient on one HLA set: a
    string-set (per-locus multiset) difference between a patient's tumors fails that patient; a difference only in the
    raw POLYSOLVER files warns. A mismatch fails THAT PATIENT ONLY (decided 2026-12-17): `HLA_CHECK` exits 0 and
    emits `failed` (`<patient>.hla_check_FAILED.tsv`, per-locus differences vs the primary, published as
    `<outdir>/<patient>/hla_check_FAILED.tsv`) instead of `ok`; tumors are released only from `ok`, so the patient
    gets no CNVs, union MAF, peptides/netMHC or joint fit, and other patients proceed. Patients are accounted for in
    `<outdir>/multisample_failed_patients.tsv` (`patient`, `check`, `reason`; header-only when none failed); a
    patient with neither outputs nor a failure row fails the run. `MULTISAMPLE_FAILED_PATIENTS`, released after every
    other patient's terminal outputs, fails (run exits non-zero) when that table has a row. Empty/unreadable HLA input
    is still a task (run-level) error. The union-annotation, collision and fail-on-drop gates remain run-level.
  - **Chromosome normalisation**: PhyloWGS's `create_phylowgs_inputs.py` accepts only bare `1`-`22`,`X`,`Y` on the
    MAF path, so a `chr`-prefixed row is silently DROPPED and tree ssm names are bare. Each per-tumor MAF is
    normalised (`MAF_NORMALISE_CHROM`) before `CREATEINPUT_MULTI`, and the union MAF writes bare names, so
    `generate_input`'s chrom/pos keys match the tree. Sample-level path is not changed (pre-existing risk for
    chr-prefixed production MAFs, reported to John).
  - **netMHC stage, patient level** (as built, N5): peptides and netMHCpan run ONCE per patient on the union MAF,
    with collision-safe peptide IDs ALWAYS on in this mode (`V<idx36>_<M|W>` + sidecar, built from the same union
    MAF `generateMutFasta` read; a non-empty collision report FAILS the run) and every formatted TSV restored to the
    legacy IDs before `generate_input`. Per-tumor HLA strings for the check come from a per-tumor
    `NEOANTIGENUTILS_GENERATEHLASTRING` called in `workflows/neoqual-nf.nf` (in single-sample mode that module runs
    inside `GENERATE_MUTATED_PEPTIDES` instead). Chunk scatter / peptide dedupe stay opt-in
    (`params.netmhc_scatter`, `params.netmhc_dedupe`): with either on, netMHCpan is routed through
    `subworkflows/local/netmhc_scatter` and netMHCstabpan is NOT run (nothing downstream reads its TSVs). The neoSV
    FASTA would be concatenated into the same netMHCpan run with IDs that are not in the sidecar, so patient-level
    mode REFUSES a non-empty SV FASTA with an explanatory error (`checkNoSvFasta`); the samplesheet has no SV column
    today, so this is a safety net. Publishing is OFF for the whole peptide subworkflow (keyed on the
    `MULTISAMPLE_PEPTIDES` prefix, so the dedupe route's aliases -- `PEPTIDE_DEDUPE`, `SPLIT_PEPLIST`, `NETMHCPANPEP`,
    `FORMATNETMHCPAN_PEP`, `MERGE_NETMHC_TSV_PEP`, `PEPTIDE_EXPAND` -- are covered too) and re-enabled only for the
    rename sidecar and `PEPTIDE_RESTORE_IDS`' legacy-id TSVs: every other artifact of that stage carries the renamed
    ids. Multi-transcript mode (`*.altMUT.fa`, `transcript_map.tsv`) is in progress and
    not wired: merge refuses when present.
- **NEOANTIGEN_EDITING**: unchanged (per view). Produces `Effective_N`, `F_I`, `F_P` per clone.
- **NEOEDIT_PAIR** — **SUPERSEDED 2026-12-17: removed entirely** (amendment Ruling 1). Historical:
  (new local module, Python, container with numpy/scipy/pandas — the `neoantigen-editing:1.1`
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

**SUPERSEDED in part 2026-12-17** (amendment Rulings 1 and 2): the `*.step4.json`,
`*.step3_clones.tsv`, `*.tilde.json`, `neoedit_step4.tsv` and `neoedit_pairs.tsv` outputs are
removed; the per-view dropped-SSM metric moves to `<outdir>/multisample_view_metrics.tsv`. The
per-tumor Option B outputs, the presence matrix and the union-MAF outputs stand.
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
  (committed default **true** since N5: with the union MAF and union netMHC TSVs behind every view, a dropped joint
  SSM is a real defect, not a by-design consequence of a per-tumor MAF) adds `--fail-on-drop`, which fails a view
  with `n_ssm_dropped > 0`.
  `neoedit_step4.tsv` has 23 columns as built: `patient`, `later`, `engine`, the 8 step-4 columns above, then
  `primary_*` (6) and `later_*` (6) metric columns (checked by `tests/multisample.nf.test`).
- **Per-tumor tables, Option B (John, 2026-12-16; N6 as built, wired by N5).** Published under
  `outdir/<patient>/<tumor>/`, one set per view: `<view>_neoantigens.tsv`, `<view>.annotated.json` and
  `<view>.input.json` (the pair a cBioPortal manifest row must name for that tumor -- never the union files),
  `<view>.per_tumor_counts.tsv` and `<view>.clone_called_counts.tsv` (which REPLACED the planned `_called` columns
  in `tree_nodes`); `<patient>__<engine>.neoantigen_presence.tsv` per patient under `.../neoedit/`; and
  `neoedit_per_tumor_counts.tsv` next to `neoedit_step4.tsv`. The view's union neoantigen table
  (`NEOANTIGENUTILS_CONVERTANNOTJSON`) is an intermediate in this mode and is not published. Clone-level values
  (`CCF_WEIGHTED_*`, `TRUNCAL_*`, `DOMINANT_CLONE_*`, `clone_*` profiles, and so `SUBCLONAL_NEOANTIGEN_LOAD`) remain
  UNION-scoped in the cBioPortal export; changing that needs a neoantigen-utils change (John decides).
  With union inputs `neoantigens[]` and `mutations[]` are patient-union quantities, so a patient-level
  `neoantigens.tsv` would no longer be a per-tumor report. Instead (post-step `called_in_tumor`, computed from the
  union artifacts plus each tumor's own MAF, using the pinned `generate_input`'s own ID rules): a per-tumor
  `neoantigens.tsv` holding only neoantigens CALLED in that tumor; `neoantigen_presence.tsv` (which tumors carry
  each neoantigen); `per_tumor_counts.tsv` (one row per patient, tumor, engine: variants union/called/private,
  neoantigens union/called/eligible, ...); and `_called` columns in `tree_nodes` (descriptive only, never fed back
  into `TMB`/`F_I`/`F_P`; clone fitness stays clone-intrinsic). Column-level detail: the 2026-12-16 dual-mode note.
- `<patient>__<later>__<engine>.step3_clones.tsv`: clone, X_prim, X_rec, X_pred, fitness, obs ratio, model ratio.
- The per-view annotated JSONs (as today, with `tilde_x` added).
- Pilot only: `engine_compare.tsv` (see §8).

## 6. tilde_x (solved 2026-12-14; not in the authors' repo)

**SUPERSEDED 2026-12-17** (amendment Ruling 1): steps 3 and 4 are dropped, so nothing computes
`tilde_x`. Kept as the record of the derivation and its 550-tree reference check.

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
2. ~~**Go write-results is untested for S>1** (cellular_prevalence length, muts.json layout).~~ Verified at S=2 on a synthetic fixture, see risk 11; S>=3 and the pilot check remain.
3. ~~**Imputed absent variants** (alt = 0 at imputed depth) bias private clones; accepted for pilot, counted.~~
   **RETIRED 2026-12-17** (amendment Rulings 2, 6-8): absent variants are genotyped in every BAM, not imputed.
4. **CN-heavy samples** show unexplained single-chain LLH jumps; keep them out of the main pilot set.
5. **Order is naming-convention only**; no collection dates. The `order` column makes it explicit and replaceable.
6. ~~**A private mutation's neoantigens** exist only in its own tumor's netMHC output; `generate_input` must tolerate
   tree mutations absent from the view's MAF.~~ **Retired 2026-12-16 once union inputs land (N5, planned):** with
   the union MAF and union netMHC TSVs every view resolves every tree mutation. Until N5 is committed the risk is
   live: `generate_input` drops unresolvable SSMs (log line `dropped N of M`), and the dropped-SSM metric (§5.3)
   makes it visible per view. Measured cost of dropping (synthetic fixture): an emptied clone keeps its full X,
   inherits its parent's fitness, and `Effective_N` inflated 2.04x.
7. Cluster: Iris `cmobic_cpu`, 7-day limit; reach Iris only via `hpcgate`; no IDs in commits, docs or logs.
8. **Legacy peptide-ID collisions.** The legacy `generateMutFasta` name (`<chr>_<pos>_..._MT_M`) can map two distinct
   variants to one name (e.g. two SNPs ~100 kb apart), and netMHCpan truncates names to 15 characters, so
   `chr`-prefixed names collide/truncate. Decision (option B): pipeline-side rename to `V<idx36>_<M|W>` with a
   sidecar and restore to the legacy identity before `generate_input`; a non-empty collision report FAILS the run.
   N1 is built (module `PEPTIDE_RENAME_IDS`/`RESTORE`); it refuses bare-integer (multi-transcript) headers and mixed
   `_M`/`_W` files, and duplicate-variant rows with different windows FAIL (fail vs warn open for John). The real fix
   (`generateMutFasta` indexed IDs) goes through an upstream release, out of scope. Expected consequence: chr-prefixed
   indels will show extra neoantigens vs the legacy path in the value comparison; intended.
9. **chr-prefixed MAFs are dropped by PhyloWGS** (see §5.2); mitigated in patient-level mode only.
10. **SUPERSEDED 2026-12-17** (amendment Ruling 1: no step 4, so no `N_eff` / `delta_ll`; `Effective_N` is
   still written by NeoantigenEditing but nothing in this pipeline consumes it). Historical: **Effective_N** is raw `neff` in the authors' code and ours (`norm` is dead code), so it is comparable with the
   published values and does not depend on the number of tumors. It needs >= 2 trees (variance across trees): with
   one tree `Effective_N = inf` and `delta_ll = -inf`; `top_n_trees` is hard-coded to 5 in `conf/modules.config`
   (not a param); guard the `inf` case. The in-container normalisation was read from source and its output
   observed on a fixture; a real-data check by John is still open (UNVERIFIED on real data).
11. **Go write-results at S=2: verified** on a synthetic two-tumor fixture (Iris run, image
    `phylowgs-go:go-native-3b381c0`): `cellular_prevalence` has length 2 in every population, summ/muts/mutass
    shape identical to Python's, `select_sample_view` works on it. Not yet verified: S>=3, real data, the full
    `generate_input` on a Go view (netMHC and annotation inputs not run). Replaces the "untested" status of
    risk 2. Go sampler quality at S=2 is the §8 pilot question, not settled by this check.
12. **Joint-fit resources**: Python 168 h flat; Go 144 h * attempt capped at 168 h, 80 GB * attempt (§5.2). Joint
    PhyloWGS dominates patient-level wall time, so the 6 h target (§8) cannot apply to it.
13. **neoSV FASTA** is concatenated into the same netMHCpan run; with renaming on, SV records must be routed or
    renamed in a disjoint namespace (`S<idx36>_...`), otherwise restore fails loudly on SV ids (N5, planned).
14. **Unverified, no real container run yet**: the full pipeline has not run end to end in containers on real data;
    the pipeline-level `tests/default.nf.test` snapshot has not been re-run (and it excludes `*_input.json`,
    `*_annotated.json`, `*_neoantigens.tsv` and netMHC outputs from content comparison, so it is a layout gate only);
    `ALIGNTOIEDB` on the Go path is diagnosed (likely stale local `:1.1` image) but unfixed/unverified.

## 8. Pilot and success criteria

Selection: 3–5 patients with exactly one P and one M tumor, both with NeoQual annotated JSON and FACETS, each tumor
200–1000 SSMs, union ≤ ~1500, lower-middle FGA; spread across that size range. Selection runs as a submitted
read-only job (login-node query exceeds hpcgate's 55 s cap). Engine `both`, same inputs and seeds per patient.

Status (2026-12-16): `select_pilot.py` and `engine_compare.py` (with tests) are built in the `neoantigen_reporun`
repo (commits f5c8269, 0797d29: NaN/blank inputs rejected, chain definitions pinned, >= 3 patients required);
the Iris pilot itself has NOT been run.

Runtime target (John, 2026-12-16): whole pipeline under 6 h, driven by netMHCpan and PhyloWGS. This applies to the
sample-level path; at patient level joint PhyloWGS (up to 168 h) dominates and the target is not expected to hold.
netMHC levers (all default off; `nextflow.config` / `nextflow_schema.json`): `netmhc_scatter` (bool) and
`netmhc_chunk_size` (enumerated peptides per job, default 10000) are **in flight (N3, uncommitted)**;
`netmhc_dedupe` (`off`|`wt`|`all`, WT first) is **planned (N4)**. Dedupe and scatter must reproduce the plain run's
values (N0 comparison), not its bytes.

Pass:
1. **SUPERSEDED 2026-12-17** (amendment Ruling 1; no pair step). Historical: Python joint run completes for every
   pilot patient; NEOEDIT_PAIR contract checks pass; step 4 and step 3 outputs produced end to end for ≥1 patient
   (then all).
2. Go completes at the same chain count without OOM/timeout; median-chain LLH and K within the Python seed spread
   (one extra Python seed per patient gives the spread); Go summ.json has cellular_prevalence length S.
3. **SUPERSEDED 2026-12-17** (amendment Ruling 1; no Σ, no `delta_ll`): the engine comparison is tree-level only
   (LLH, K, clone structure, per-tumor counts). Historical: Δ log-likelihood and fitted Σ: report Go vs Python per patient next to Python-vs-Python-other-seed. No pass
   threshold set yet; John decides after seeing the table.
4. Mode off: single-sample nf-test snapshots unchanged.

## 9. Left to the builder

(The NEOEDIT_PAIR items below and in §10 are historical: the pair step was removed 2026-12-17.)
- Schema mechanics (separate schema file vs conditional), module/test layout, channel plumbing.
- Container for NEOEDIT_PAIR (reuse vs new) after checking for scipy.
- Exact walltime/memory numbers, within §5.2's rule.
- How `both` duplicates the downstream (meta.engine tag is the suggested route).

## 10. Builder-check answers (Claude's calls, 2026-12-15; John to review)

Status 2026-12-16: 1 stands. 2 done (synthetic fixtures in `tests/fixtures/multisample`). 3 done (NEOEDIT_PAIR
tests). 4 closed: `neoantigen-editing:1.1` has scipy 1.11.4 / pandas 2.1.4 / numpy 1.26.4. 5 changed: diagnosed only
(config identical under both engines; likely a stale local image; John to re-pull, see the aligntoiedb note), no
code fix. 6 done (`meta.engine`). 7 pending (pilot not run).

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

## 11. Changes since 2026-12-15

- 2026-12-15 (final review): joint walltime/memory set inside the 7-day limit; `n_empty_clones_*` (TMB-based) found
  wrong and replaced by the artifact-based dropped-SSM metric (§5.3); Effective_N confirmed raw `neff`;
  Go write-results S=2 verified (risk 11).
- 2026-12-16 (John): union-MAF design: patient-level views get the union MAF and union netMHC TSVs (§5.2); same VEP
  run assumed, conflicts are errors; HLA mismatch FAILS (check before netMHC).
- 2026-12-17 (John): an HLA mismatch fails only that patient (per-patient report, run-level failure summary,
  non-zero exit after the other patients finish); the other hard gates stay run-level (final review I4).
- 2026-12-16 (John): byte-identity is NOT required, value equivalence is; sample-level path stays unchanged.
- 2026-12-16 (John): peptide dedupe matters for runtime (target < 6 h); chunk size is a param, default 10000;
  scatter/dedupe are opt-in params; option B for peptide IDs (sidecar), `chr` prefixes accommodated, collisions
  fail the run; multi-transcript mode not wired.
- 2026-12-16 (John): per-tumor tables Option B (§5.3).
- 2026-12-16: bare chromosome names end to end in patient-level mode (N2b).
- Committed since: N3 scatter (`netmhc_scatter`, `netmhc_chunk_size`), N4 dedupe (`netmhc_dedupe`), N6 per-tumor
  tables, and N5 (patient-level wiring: union inputs per view, HLA check before netMHC, per-patient peptides and
  netMHC, per-tumor outputs, `multisample_fail_on_drop` default true). In flight: N4b (peptide-list dedupe route
  inside the scatter subworkflow). Not run in a real container end to end (see the README's limits).
- 2026-12-17 / 2026-12-18 (John): steps 3-4 dropped and pooled-MAF imputation replaced by GBCMS genotyping of every
  union site in every BAM; zero-depth floor, per-patient genotyping failure, base-quality parity. All in
  `specs/2026-12-17-gbcms-genotyped-maf-amendment.md` (Rulings 1-17), which supersedes this spec where they differ.
