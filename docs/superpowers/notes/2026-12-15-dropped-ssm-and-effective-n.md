# Evidence note: dropped SSMs and Effective_N (2026-12-15)

> **Status (2026-12-18):** historical evidence. NeoantigenEditing steps 3-4 (`NEOEDIT_PAIR`, `bin/neoedit_pair.py`, `*.step4.json`, `neoedit_step4.tsv`, `neoedit_pairs.tsv`, `*.step3_clones.tsv`, `tilde_x`) and the imputed-sites counter were removed by `docs/superpowers/specs/2026-12-17-gbcms-genotyped-maf-amendment.md` (Rulings 1, 2, 7); references to them below describe the code as it was when this note was written. The dropped-SSM metric now lives in `multisample_view_metrics.tsv`.

Execution-based evaluation of spec §7 risk 6 (silently dropped SSMs) and the
`Effective_N` normalisation question. No production code changed by this note.

Versions actually inspected/run:
- `generate_input.py` from tag `1.6.1` of the dev checkout (md5 `b7f397c6…`), run
  locally: the amd64 `neoantigen-utils-base:1.6.1` image **segfaults under qemu on
  aarch64** (`import pandas` → SIGSEGV), so it could not be run in-container here.
- `compute_fitness.py` run inside `ghcr.io/mskcc-omics-workflows/neoantigen-editing:1.1`
  (works under qemu). Its `compute_fitness.py` is byte-identical (md5 `764377a7…`) to
  `LukszaLab/NeoantigenEditing@neoQual` HEAD (`cd97838`).
- Container python check: `import scipy, pandas, numpy` → **1.11.4 / 2.1.4 / 1.26.4**, OK.

## Fixture

27 joint SSMs, clones 0(germline)→1→{2,3}; clone1 10, clone2 14, clone3 3 SSMs; 3 trees;
2 tumors. View MAFs mimic the joint design (each tumor's MAF lacks the other's private
sites, which `create_phylowgs_inputs.py` imputes into the joint ssm_data.txt):
`v1`/`v2u` = all 27; `v2` lacks clone 3's whole 3-SSM set; `v1d` lacks 3 of clone 2's.

## A. What is dropped, and what it does downstream

Observed `generate_input.py` output for `v2`: `Clone 3: dropped 3 of 3 mutations that
could not be resolved.` (once per tree). After the real `compute_fitness.py`:

| view | clone | `len(clone_mutations)` | TMB | F_P | X |
|------|-------|-----|-----|-----|---|
| v1 (all 27)  | 3 | 3 | 13 | 7 | 0.2750 |
| v2 (dropped) | 3 | **0** | **10** | **6** | **0.6571** |
| v2u (union)  | 3 | 3 | 13 | 7 | 0.6571 |

Consequences, all observed:
1. An emptied clone keeps its **full real frequency** (X = 0.657 — the dominant clone of
   the later tumor) and still enters `tilde_x`, KL and the step-4 prediction.
2. Its fitness does not go to zero: `F_I` and `F_P` are computed over `all_mutations`
   (clone + ancestors), so an emptied clone's components **collapse exactly onto its
   parent's** (F_P 6 = clone 1's F_P, vs 7 when nothing is dropped). With a neoantigen
   present it likewise inherits only the parent's `max(quality)`.
3. The same clone of the same joint tree therefore gets **different fitness in different
   views** (clone 3: F_P 7 in the primary view, 6 in the later view). In the authors'
   model fitness is a property of the clone's mutation content; in a joint fit the clone
   is shared across views, so this is an incoherence introduced by our design, not theirs.
4. `Effective_N` is computed over `sample_json["mutations"]` = that view's MAF, so the
   drop also moves N: **2701.83 (dropped) vs 1321.45 (union)** — a 2.04× inflation, which
   moved `delta_ll` from −7.186 to −7.902 (10%) with every fitted parameter unchanged.
5. `clean_data` **deletes `clone_mutations`** from `*_annotated.json`, so any correct
   metric must be computed on the `*_input.json` from `generate_input.py`.

## A2. `count_empty_clones` is confirmed wrong

`bin/neoedit_pair.py:254-273` counts non-root clones with `TMB == 0`. TMB is written by
`compute_fitness.fill_up_clone_mutations` (`compute_fitness.py:40`), cumulative over
ancestors and missense-only. Measured on the fixture: the `v2` run reported
`n_empty_clones_later = 0` although clone 3 had `clone_mutations == []`. It is wrong in
both directions (misses emptied clones with mutated ancestors; counts clones whose own
mutations are all non-missense). The docstring at `bin/neoedit_pair.py:260`
("TMB is written by generate_input for every clone") is also factually wrong —
`generate_input.py` never writes TMB.

## A3. Correct metric

Computed per view from two artifacts the pipeline already produces — the view
`summ.json` (`populations[c].num_ssms`, untouched by `bin/select_sample_view.py`) and
the `*_input.json` (`clone_mutations`, before `compute_fitness` deletes it):

`n_ssm_joint`, `n_ssm_kept`, `n_ssm_dropped`, `frac_ssm_dropped`,
`n_clones_emptied` (num_ssms > 0 and `clone_mutations` == []), `n_clones_partial`.

Verified: v1 0/0.0/0/0, v1d 3/0.1111/0/1, v2 3/0.1111/**1**/0, v2u 0/0.0/0/0.
`PHYLOWGS_CREATEINPUTMULTI.out.imputed` already logs a per-patient upper bound.

## B. Effective_N

`compute_fitness.py` sets `sjson["Effective_N"] = neff / norm` (neoQual line 383), but
`norm = 1` is assigned **inside the per-sample loop** (line 347), unconditionally
overwriting the `norm = len(sample_files2) / 2` computed earlier in the `--patient_folder`
loop (line 336). That dead assignment is present identically in the authors' published
commit `6877bf2` (lines 308/319/355) and in the container. So:

- `Effective_N` is **raw `neff`** in every version, including the authors' published runs;
  it does **not** depend on the number of samples/files in the run.
- Our per-sample `--sample_file` invocation
  (`modules/msk/neoantigenediting/computefitness/main.nf`) yields the same raw `neff`.
- **Our N is comparable to the authors' published values and nothing needs changing**
  for the 1-recurrence vs several-recurrences case. The authors' own published
  `*_annotated.json` carry `Effective_N` 168–1190 at `n_trees = 5`, the same tree count
  our `conf/modules.config:108` sets (`--top_n_trees 5`).

What `neff` *does* depend on: the number of trees (variance of X across trees) and the
view's mutation set. Edge case found by running it: with **one** tree every variance is 0,
`compute_fitness.py:167` warns `divide by zero` and `Effective_N = inf`; `fit_step4`'s
guard (`bin/neoedit_pair.py:279-281`) accepts `inf` and `delta_ll` becomes `-inf`.
