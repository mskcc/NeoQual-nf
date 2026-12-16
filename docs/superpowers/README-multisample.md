# Patient-level (multisample) mode: how to use it

Design and decisions: `specs/2026-12-15-multisample-neoedit-design.md` (single current description).
Default behaviour is unchanged: with `--multisample` off the pipeline is the sample-level pipeline.

## What it does

For each patient with a primary tumor and one or more later tumors: one joint PhyloWGS fit over all tumors, then
per-tumor views, neoantigen input and fitness, then NeoantigenEditing step 4 (fitness-vs-neutral log-likelihood) and
step 3 (clone-composition table) per (primary, later tumor) pair.

## Samplesheet

Per-tumor rows (schema `assets/schema_input_multisample.json`): `sample`, `maf`, `facets_hisens_cncf`, `hla_file`
plus two new columns:

| Column | Meaning |
|---|---|
| `patient` | patient key shared by all of the patient's tumors |
| `order` | integer; 1 = primary, 2.. = later in time; unique per patient |

Each patient needs exactly one `order == 1` and at least 2 tumors; others are rejected with a logged count.

## Parameters

Verified against `nextflow.config` / `nextflow_schema.json` at HEAD (1e689b2) unless marked.

| Param | Default | Status |
|---|---|---|
| `multisample` | `false` | committed |
| `multisample_fail_on_drop` | `false` | committed; planned to default to `true` when N5 (union inputs) lands |
| `phylowgs_engine` | `python` | committed; `python`, `go` or `both` (`both` runs the downstream per engine) |
| `netmhc_scatter` | `false` | planned (N3 in flight, uncommitted) |
| `netmhc_chunk_size` | `10000` (enumerated peptides per job) | planned (N3 in flight, uncommitted) |
| `netmhc_dedupe` | `off` (`off`, `wt`, `all`) | planned (N4, not yet written) |

`top_n_trees` is not a pipeline param: it is fixed at 5 in `conf/modules.config` (`--top_n_trees 5`). Step 4 needs
at least 2 trees (see limits).

## Outputs

Under `<outdir>/<patient>/neoedit/`:
- `<patient>__<later>__<engine>.step4.json` (Sigma_I, Sigma_P, KL, N_eff, delta_ll, n_trees, n_clones_new)
- `<patient>__<later>__<engine>.step3_clones.tsv`
- `<view>.ssm_metrics.tsv` (SSMs dropped per view) and the per-view annotated JSONs (with `tilde_x`)

Under `<outdir>`: `neoedit_step4.tsv` (one row per pair, 23 columns: keys, step-4 values, then `primary_*` and
`later_*` dropped-SSM metrics) and `neoedit_pairs.tsv`.

Planned (N6, per-tumor tables, Option B; not committed yet): per-tumor `neoantigens.tsv` with only the neoantigens
called in that tumor, `neoantigen_presence.tsv`, `per_tumor_counts.tsv`, and `_called` columns in `tree_nodes`.

## Known limits and unverified items

- No real full-pipeline container run has happened. Pieces were run with stubs, synthetic fixtures and individual
  containers; `tests/default.nf.test` snapshot has not been re-run, and it ignores `*_input.json`, `*_annotated.json`
  and netMHC contents (layout gate only).
- Until N5 is committed, patient-level views still use per-tumor MAFs and drop SSMs (see the dropped-SSM columns).
- `Effective_N` is raw `neff` (comparable to the authors'); needs >= 2 trees, else `inf` and `delta_ll = -inf`.
  Real-data check by John pending.
- Go engine: write-results verified at S=2 on a synthetic fixture only; sampler quality is the pilot question.
- Joint PhyloWGS can need up to 168 h (Python flat 168 h; Go 144 h x attempt capped 168 h, 80 GB x attempt); the 6 h
  runtime target applies to the sample-level path.
- `chr`-prefixed MAFs are dropped by PhyloWGS; normalised only in patient-level mode.
- ALIGNTOIEDB on the Go path: diagnosed, not fixed or confirmed.
- Pilot: `select_pilot.py` and `engine_compare.py` exist in the `neoantigen_reporun` repo; the pilot has not run.
- HLA mismatch between a patient's tumors aborts the whole run.

## Notes (evidence and design)

`notes/2026-12-15-dropped-ssm-and-effective-n.md`, `notes/2026-12-15-go-write-results-s2.md`,
`notes/2026-12-15-generate-input-multisample-design.md`, `notes/2026-12-16-dual-mode-counts-and-netmhc-reuse.md`,
`notes/2026-12-16-netmhc-id-encoding.md`, `notes/2026-12-15-aligntoiedb-go-path.md`. Plans: `plans/`.
