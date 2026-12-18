# Patient-level (multisample) mode: how to use it

Design and decisions: `specs/2026-12-15-multisample-neoedit-design.md`, amended by
`specs/2026-12-17-gbcms-genotyped-maf-amendment.md` (authoritative where they differ).
Default behaviour is unchanged: with `--multisample` off the pipeline is the sample-level pipeline.

## What it does

For each patient with a primary tumor and one or more later tumors: an HLA equality check over the patient's tumors,
a per-patient **union MAF**, **one** peptide (`generateMutFasta`) and netMHCpan run per patient on that union MAF,
one joint PhyloWGS fit over all tumors, then per-tumor views, neoantigen input and fitness on the union inputs,
plus per-tumor (Option B) neoantigen tables. NeoantigenEditing steps 3 and 4 (the primary/later pair step) are
**not** run (amendment 2026-12-17, Ruling 1).

Patient-level mode runs **no** per-tumor `GENERATE_MUTATED_PEPTIDES` / `NETMHCSTABANDPAN`: peptides and netMHCpan run
once per patient, on the union MAF, so every view of a patient sees the same neoantigens (the joint trees carry the
union of the tumors' SSMs) and the netMHC cost is one run per patient instead of one per tumor. Peptide FASTA headers
are renamed to collision-safe ids (`V<idx36>_<M|W>`) with a sidecar before netMHC and restored to the legacy ids
afterwards; a non-empty collision report fails the run.

### Failed patients (HLA mismatch)

An HLA mismatch between a patient's tumors fails **that patient only**; every other patient runs unchanged.
`HLA_CHECK` compares the tumors' `GENERATEHLASTRING` strings as per-locus allele multisets before any other
patient-level work, so a failed patient gets **no** CNVs, union MAF, peptides/netMHC, joint PhyloWGS fit or
downstream outputs. What it does get, and how the run reports it:

- `<outdir>/<patient>/hla_check_FAILED.tsv`: one row per differing locus per later tumor, against the primary
  (`tumor_index`, `sample_id`, `primary_sample_id`, `locus`, `only_in_primary`, `only_in_tumor`). The locus is the
  allele text before `*`.
- `<outdir>/multisample_failed_patients.tsv` (`patient`, `check`, `reason`): always written, header-only when no
  patient failed. Every input patient must end either with outputs (a presence matrix) or in this table; a patient in
  neither (a silent drop) fails the run.
  This table is **authoritative** for the run that wrote it: publishing never deletes, so a stale
  `<patient>/hla_check_FAILED.tsv` from an earlier run survives a fixed re-run into the same `<outdir>`.
- A `WARN` when the check fails, and `ERROR` lines at the end of the run listing each failed patient.
- **The run exits non-zero** (`MULTISAMPLE_FAILED_PATIENTS` fails) when the table has any row. That task is released
  only after every other patient's terminal outputs (view metrics, per-tumor counts, presence matrices and every
  restored netMHCpan/netMHCstabpan TSV) are written,
  so it stops nothing; the other patients' results are complete in `<outdir>`. With `-resume` the same failure
  repeats until the patient's samplesheet rows are fixed or removed.

### Failed patients (genotyping)

A patient whose `GBCMS_MULTI` task still fails after its retries (non-zero exit, or the output gate: no data rows /
a barcode count other than the number of tumors), or whose `MAF_SPLITGENOTYPED` task fails (one-sided variants,
unexpected barcode, zero-depth fraction gate), also fails **that patient only** (amendment Ruling 16). Both processes
use `errorStrategy` 'ignore' after the base config's retries (multisample-only selector); everything after the split
(joint fit, peptides/netMHC, views, per-tumor outputs) runs only for patients whose split produced output. The patient
is listed in `multisample_failed_patients.tsv` (`check` = `GBCMS_MULTI` or `MAF_SPLITGENOTYPED`) and gets
`<outdir>/<patient>/genotyping_FAILED.tsv` with the same row; the run exits non-zero exactly as for an HLA failure,
also when it is the only patient or every patient fails. The reason column cannot carry the task's exit status or work
dir (an ignored task emits nothing): look for the `Error is ignored` line for `<process> (<patient>)` in
`.nextflow.log`, or the error block on the console. The failed patient's union MAF, union metrics and GBCMS site list
(and, for a splitter failure, its GBCMS table) are still published. GBCMS_MULTI's Groovy input checks (index pairing,
repeated or malformed sample ids) stay run-level configuration errors.
After a fixed re-run (or `-resume`) into the same `<outdir>`, a `<patient>/genotyping_FAILED.tsv` or
`hla_check_FAILED.tsv` from the earlier run is not deleted (publishing never deletes): the run's
`multisample_failed_patients.tsv` wins. If one run lists every patient that entered GBCMS as failed there, an
`ERROR` line points at a likely run-wide cause (reference build/contig style, BAM access, container).

The other hard gates are still **run-level**: a union-MAF annotation conflict, a peptide-id collision and
`multisample_fail_on_drop` fail the task and so stop new submissions for every patient (`errorStrategy finish`).
An empty or unreadable HLA input is also still a run-level error, not a patient failure.

## Samplesheet

Per-tumor rows (schema `assets/schema_input_multisample.json`): `sample`, `maf`, `facets_hisens_cncf`, `hla_file`
plus two new columns:

| Column | Meaning |
|---|---|
| `patient` | patient key shared by all of the patient's tumors |
| `order` | integer; 1 = primary, 2.. = later in time; unique per patient |

Each patient needs exactly one `order == 1` and at least 2 tumors; others are rejected with a logged count.

## Parameters

Verified against `nextflow.config` / `nextflow_schema.json` at HEAD unless marked.

| Param | Default | Status |
|---|---|---|
| `multisample` | `false` | committed |
| `multisample_fail_on_drop` | `true` | committed; every view gets the union MAF and union netMHC TSVs, so a dropped joint SSM is a real defect and fails the run |
| `phylowgs_engine` | `python` | committed; `python`, `go` or `both` (`both` runs the downstream per engine) |
| `netmhc_scatter` | `false` | committed; patient-level only (sample-level runs with it set fail at startup); routes netMHCpan through `subworkflows/local/netmhc_scatter` (chunk scatter + merge); always netMHCpan 4, so `netmhc3` is ignored (warned) |
| `netmhc_chunk_size` | `10000` (enumerated peptides per job) | committed; sizes the scatter FASTA chunks (`netmhc_scatter`) and, with `netmhc_dedupe` wt/all, the peptide-list chunks (lines) of the deduplicated side |
| `netmhc_dedupe` | `off` (`off`, `wt`, `all`) | committed; patient-level only; a non-`off` value also takes the scatter route (peptide-list mode) |

`top_n_trees` is not a pipeline param: it is fixed at 5 in `conf/modules.config` (`--top_n_trees 5`).

## Outputs

Under `<outdir>/<patient>/neoedit/`:
- `<view>.ssm_metrics.tsv` (SSMs dropped per view) and the per-view annotated JSONs (NeoantigenEditing's output)
- `<patient>.union.maf` and `<patient>.union_metrics.tsv` (the per-patient union inputs)
- `<patient>__<engine>.neoantigen_presence.tsv` (which tumor called each neoantigen)

Under `<outdir>/<patient>/<tumor>/` (per-tumor, Option B -- only what that tumor itself called):
- `<view>_neoantigens.tsv` (the `convertannotjson` columns, this tumor's rows only)
- `<view>.annotated.json` and `<view>.input.json` -- **these** are what a cBioPortal export manifest must name for
  that tumor (`<tumor>,<patient>,<view>.annotated.json,<view>.input.json`), **never** the union
  `*_annotated.json` / `*_input.json`: the union files would give the tumor values for neoantigens and mutations it
  never called (verified against neoantigen-utils' `cbioportal_export`).
- `<view>.per_tumor_counts.tsv`, `<view>.clone_called_counts.tsv`

Under `<outdir>`: `multisample_view_metrics.tsv` (one row per view: `patient`, `tumor`, `engine`, then the six
dropped-SSM metric columns of `<view>.ssm_metrics.tsv`) and `neoedit_per_tumor_counts.tsv` (one row per view).

Under `<outdir>/<patient>/peptide_ids/`: the rename sidecar and collision report of the patient's peptide run.

Under `<outdir>/<patient>/neoantigenutils/`: the formatted netMHCpan (and netMHCstabpan) TSVs, with the LEGACY ids
restored -- the files `generate_input.py` consumed, readable against the union MAF.

Nothing else from the peptide stage is published, deliberately: netMHC runs on the renamed FASTAs, so the raw
`*.netmhcpan.output` / `*.xls` (and the netMHCstabpan equivalents), the per-chunk and merged TSVs of the
scatter/dedupe routes, and the chunk/peptide-list intermediates all carry `V<idx36>` identities that cannot be read
against the MAF. Publishing is switched off for the whole patient-level peptide subworkflow and re-enabled only for
the sidecar and the restored TSVs; the sidecar maps every `V<idx36>` back if a renamed artifact is ever needed from
the work directory.

### cBioPortal caveat (union-scoped clone metrics)

The per-tumor `.annotated.json` / `.input.json` make the exporter's per-tumor entities (NEOANTIGEN, MUTATION,
`TOTAL_NEOANTIGEN_LOAD`) correct. The **clone-level** values it reads from the annotated JSON are still
**union-scoped**: `CCF_WEIGHTED_NEOANTIGEN_LOAD`, `CCF_WEIGHTED_TMB`, `TRUNCAL_NEOANTIGEN_LOAD`,
`DOMINANT_CLONE_NEOANTIGEN_LOAD` and the `clone_neoantigen_load_t*` / `clone_tmb_t*` profiles use each clone's
intrinsic `neoantigen_load` / `TMB`, which count every neoantigen on that clone in the patient's union (only `x`
differs per tumor). `SUBCLONAL_NEOANTIGEN_LOAD = TOTAL (per-tumor) - TRUNCAL (clone-intrinsic) - UNASSIGNED` mixes
the two scopes, so a tumor that did not call a truncal-clone variant gets a subclonal count that is too low and can
go negative. Fixing that needs a change in neoantigen-utils (`cbioportal_summarize.py`, use
`neoantigen_load_called`): **John decides**; the pipeline does not work around it.

## Known limits and unverified items

- No real full-pipeline container run has happened. Pieces were run with stubs, synthetic fixtures and individual
  containers; `tests/default.nf.test` snapshot has not been re-run, and it ignores `*_input.json`, `*_annotated.json`
  and netMHC contents (layout gate only).
- Patient-level views use the per-patient union MAF and union netMHC TSVs (N5). The peptide/netMHC stage has been
  exercised end to end with stubs and with the real scripts of the union/rename/restore chain, **not** in a real
  container run (`generateMutFasta` and netMHCpan were not re-run for the patient-level wiring).
- Structural variants (neoSV) are refused in patient-level mode: the collision-safe ids cover the union MAF only, so
  an SV FASTA would reach netMHCpan with ids that cannot be mapped back. The samplesheet has no SV column today, so
  the guard is a safety net, not a restriction in practice.
- With `netmhc_scatter` / `netmhc_dedupe` on, patient-level mode runs netMHCpan only; netMHCstabpan is skipped
  (nothing downstream reads its TSVs).
- Go engine: write-results verified at S=2 on a synthetic fixture only; sampler quality is the pilot question.
- Joint PhyloWGS can need up to 168 h (Python flat 168 h; Go 144 h x attempt capped 168 h, 80 GB x attempt); the 6 h
  runtime target applies to the sample-level path.
- `chr`-prefixed MAFs are dropped by PhyloWGS; normalised only in patient-level mode.
- ALIGNTOIEDB on the Go path: diagnosed, not fixed or confirmed.
- Pilot: `select_pilot.py` and `engine_compare.py` exist in the `neoantigen_reporun` repo; the pilot has not run.
- HLA mismatch and a GBCMS/splitter failure fail only that patient (see "Failed patients"); the union-annotation, collision and fail-on-drop
  gates still abort the whole run.

## Notes (evidence and design)

`notes/2026-12-15-dropped-ssm-and-effective-n.md`, `notes/2026-12-15-go-write-results-s2.md`,
`notes/2026-12-15-generate-input-multisample-design.md`, `notes/2026-12-16-dual-mode-counts-and-netmhc-reuse.md`,
`notes/2026-12-16-netmhc-id-encoding.md`, `notes/2026-12-15-aligntoiedb-go-path.md`. Plans: `plans/`.
