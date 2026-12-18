# Patient-level (multisample) mode: how to use it

Design and decisions: `specs/2026-12-15-multisample-neoedit-design.md`, amended by
`specs/2026-12-17-gbcms-genotyped-maf-amendment.md` (authoritative where they differ; Rulings 1-21).
Default behaviour is unchanged: with `--multisample` off the pipeline is the sample-level pipeline.

## What it does

For each patient with a primary tumor and one or more later tumors:

1. an HLA equality check over the patient's tumors (`HLA_CHECK`, gates everything else);
2. a per-patient **union MAF** (one row per variant called in any tumor) and, in the same pass, a
   **GBCMS site list** in the reference FASTA's contig style;
3. **genotyping**: GetBaseCountsMultiSample (`GBCMS_MULTI`) counts every union site in **every** one
   of the patient's BAMs, and `MAF_SPLITGENOTYPED` splits the result into one genotyped MAF per tumor
   (S rows per variant, measured ref/alt counts, a `called` column);
4. **one** peptide (`generateMutFasta`) and netMHCpan run per patient, on the union MAF;
5. one joint PhyloWGS fit over all tumors, built from the genotyped per-tumor MAFs;
6. per-tumor views, neoantigen input and fitness on the union inputs, plus per-tumor (Option B) neoantigen tables
   and a presence matrix.

NeoantigenEditing steps 3 and 4 (the primary/later pair step) are **not** run (amendment Ruling 1). There is no
pooled-MAF imputation either: a variant a tumor did not call gets that tumor's own measured counts ("0 alt in N
reads"), not an imputed zero (amendment Rulings 2 and 6-8).

```
per tumor:   MAF_NORMALISE_CHROM (bare chrom)            -> "called sites" source
per patient: HLA_CHECK (gates everything)
             PATIENT_UNION_MAF  -> <patient>.union.maf      (annotation, 1 row/variant)
                                -> <patient>.gbcms_sites.maf (FASTA-style contigs)
             GBCMS_MULTI (S BAMs, one site list)          -> <patient>.genotyped.maf (S rows/variant)
             MAF_SPLITGENOTYPED                           -> <tumor>.genotyped.maf x S, genotype_metrics
             MULTISAMPLE_PEPTIDES on the union MAF        (after a successful split, Ruling 16)
             PHYLOWGS_CREATEINPUTMULTI (genotyped MAFs x S, CNVs x S) -> joint fit (python | go | both)
fan out:     PHYLOWGS_SELECTVIEW -> NEOANTIGENINPUT (union MAF + union netMHC) -> NEOANTIGEN_EDITING
             NEOEDIT_VIEWMETRICS (fail-on-drop)
per tumor:   CONVERTANNOTJSON -> NEOEDIT_PERTUMORCOUNTS (called = the tumor's own MAF)
per patient: NEOEDIT_PRESENCEMATRIX ; MULTISAMPLE_FAILED_PATIENTS
```

Genotyping details worth knowing:

- **Counts.** GBCMS runs with `--maq 20 --baq <gbcms_min_base_quality> --filter_duplicate 1` (default `--baq 15`,
  the same minimum base quality as the sample-level bam-readcount `-b 15`; Ruling 17). PhyloWGS reads
  `a = t_ref_count`, `d = t_ref_count + t_alt_count`.
- **Zero-depth cells** (no reads at a site in one tumor) are written as `t_ref_count = 1`, `t_alt_count = 0`
  (`a = 1, d = 1`) in the per-tumor genotyped MAFs only: `create_phylowgs_inputs.py` rejects any `d = 0` cell
  (Ruling 15). The metrics count them before the floor (`n_zero_depth_cells`) and per tumor after it
  (`n_zero_depth_floored`). A patient whose zero-depth fraction exceeds `gbcms_max_zero_depth_frac` fails
  (wrong BAM, capture kit or contig set, not biology). The failed task publishes no metrics: its error message
  (in the task work dir's `.command.err`, and on the console) lists the fraction, the threshold and, per tumor, the
  zero-depth cell count and median depth. **The 0.05 default is not validated on real WES** (the synthetic fixture
  alone sits at 1/18): check `frac_zero_depth_cells` in the pilot's `genotype_metrics.tsv` before relying on it.
- **`called` stays "this tumor's caller called it".** Per-tumor counts and the presence matrix are still computed
  from each tumor's own (pre-genotyping) MAF; genotype support is only reported alongside, in
  `n_variants_genotyped_support` (Ruling 5).
- **Contig names.** The site list is written in the reference's style (`chr1` or `1`, read from the `.fai`); the
  split converts back to bare names for PhyloWGS. The BAMs must use the reference's contig names.

Patient-level mode runs **no** per-tumor `GENERATE_MUTATED_PEPTIDES` / `NETMHCSTABANDPAN`: peptides and netMHCpan run
once per patient, on the union MAF, so every view of a patient sees the same neoantigens (the joint trees carry the
union of the tumors' SSMs) and the netMHC cost is one run per patient instead of one per tumor. Peptide FASTA headers
are renamed to collision-safe ids (`V<idx36>_<M|W>`) with a sidecar before netMHC and restored to the legacy ids
afterwards; a non-empty collision report fails the run.

### Failed patients (HLA mismatch)

An HLA mismatch between a patient's tumors fails **that patient only**; every other patient runs unchanged.
`HLA_CHECK` compares the tumors' `GENERATEHLASTRING` strings as per-locus allele multisets before any other
patient-level work, so a failed patient gets **no** CNVs, union MAF, genotyping, peptides/netMHC, joint PhyloWGS fit
or downstream outputs. What it does get, and how the run reports it:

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

#### How a failed patient looks

Synthetic example: patient `patA` failed at GBCMS (say one of its BAMs lacks a contig of the site list), patient
`patB` completed.

`<outdir>/multisample_failed_patients.tsv` (tab-separated; the reason text is the pipeline's own):

```
patient  check        reason
patA     GBCMS_MULTI  GBCMS_MULTI failed after its retries (non-zero exit, or output gate: no rows / barcode count != samples); task ignored, patient dropped. Exit status and work dir: the 'Error is ignored' line for GBCMS_MULTI (patA) in .nextflow.log; the script's own message (for the zero-depth gate: per-sample zero-depth counts and median depth) is in that work dir's .command.err
```

A splitter failure reads the same with `check` = `MAF_SPLITGENOTYPED` and the gates `one-sided variants, unexpected
barcode or zero-depth gate`. `<outdir>/patA/genotyping_FAILED.tsv` holds the same row. What is (and is not) under
`<outdir>/patA/`:

| Path | GBCMS failure | Splitter failure |
|---|---|---|
| `genotyping_FAILED.tsv` | yes | yes |
| `neoedit/patA.union.maf`, `neoedit/patA.union_metrics.tsv`, `neoedit/patA.gbcms_sites.maf` | yes | yes |
| `genotyped/patA.genotyped.maf` (the GBCMS table) | no | yes |
| `genotyped/patA.genotype_metrics.tsv` | no | no (a failed task publishes nothing; the zero-depth gate's numbers are in the work dir's `.command.err` and the metrics file there) |
| anything else (`peptide_ids/`, `neoantigenutils/`, views, per-tumor directories, presence matrix) | no | no |

On the console and in `.nextflow.log`: Nextflow's own error block and `Error is ignored` line for
`GBCMS_MULTI (patA)` (or `MAF_SPLITGENOTYPED (patA)`), which name the exit status and work dir; a `WARN` naming the
patient and stage; `ERROR` lines at the end listing each failed patient; then `MULTISAMPLE_FAILED_PATIENTS` fails and
the run exits non-zero, after `patB`'s outputs are complete. To recover: read the work dir's `.command.err`, fix the
cause (BAM/index, reference, or a patient whose zero-depth fraction is genuine), and re-run; the stale
`genotyping_FAILED.tsv` stays on disk, so trust the new run's `multisample_failed_patients.tsv`.

### Failed patients (dropped SSM in a view)

With `multisample_fail_on_drop` true (the default), a view in which `generate_input` dropped a joint SSM fails
**that patient only** (amendment Ruling 18), like an HLA or genotyping failure. `NEOEDIT_VIEWMETRICS` is ignored at
once on a data failure (no retry: the check is deterministic; only a cluster kill, exit 130-145/104/175-177, is retried
first); a patient goes on to NeoantigenEditing only when every one of its views
has metrics, so a failed patient gets no NeoantigenEditing outputs, per-tumor tables/JSONs or presence matrix. It is
listed in `multisample_failed_patients.tsv` with `check` = `view_metrics` and a reason such as
`NEOEDIT_VIEWMETRICS failed for 1 of 4 view(s) (patA__tA2__python): ...`, and gets `<outdir>/<patient>/ssm_drop_FAILED.tsv`.
The dropped-SSM counts are in the failed view task's `.command.err` (`n_ssm_joint=... n_ssm_dropped=...`). Still
published for that patient: its union MAF, genotyping, joint PhyloWGS fit, restored netMHC TSVs and the passed views'
`ssm_metrics.tsv` (and their rows in `multisample_view_metrics.tsv`). The run exits non-zero at the end, as above.

### Failed patients (union MAF or per-tumor counts)

A `PATIENT_UNION_MAF` failure (annotation conflict across tumors, duplicate variant key, a site on a contig missing from
`gbcms_fasta_fai` or past its length, reference-allele mismatch above `multisample_max_ref_mismatch_frac`) or a
`NEOEDIT_PERTUMORCOUNTS` failure also fails **that patient only** (amendment Ruling 19). A data failure is ignored at
once (deterministic checks); a cluster kill (exit 130-145, e.g. 137 OOM, 140 SLURM time limit, 143 SIGTERM; 104;
175-177) is retried once first, as in the base config.

| | union failure | per-tumor-count failure |
|---|---|---|
| `check` in `multisample_failed_patients.tsv` | `union_maf` | `per_tumor_counts` (reason names the failed views) |
| report | `<patient>/union_FAILED.tsv` | `<patient>/per_tumor_counts_FAILED.tsv` |
| what still ran for the patient | HLA check, chrom normalisation, CNVs | everything up to NeoantigenEditing and every view's per-tumor task |
| published for the patient | `hla/` marker and metrics, the report | everything up to NeoantigenEditing, the passed views' `<patient>/<tumor>/` files, the report |
| not produced | union MAF/site list, genotyping, peptides, fit, views, presence matrix | presence matrix; no rows in `neoedit_per_tumor_counts.tsv` |

The script's own message (counts and first examples) is in the failed task's `.command.err`; the `Error is ignored`
line in `.nextflow.log` names the work dir. The run exits non-zero at the end, as above.

### Run-level gates

The other hard gates are still **run-level**: a peptide-id collision fails the task and so stops new submissions for
every patient (`errorStrategy finish`). At startup (Ruling 21): a `gbcms_fasta` named `.gz`/`.bgz`, a malformed
`.fai` or one that does not fit the FASTA. An empty or unreadable HLA input, a missing
`gbcms_fasta` / `gbcms_fasta_fai`, a BAI not named for its BAM, and GBCMS_MULTI's / the splitter's Groovy input
checks are also run-level errors, not patient failures. Only the index's *name* is checked: an index of another BAM
with the same file name (for example from another run directory) is not detected, since that would mean reading the
index; GBCMS would then count from the wrong index, and only the zero-depth gate might notice.

## Samplesheet

Per-tumor rows (schema `assets/schema_input_multisample.json`): the sample-level columns `sample`, `maf`,
`facets_hisens_cncf`, `hla_file`, plus four patient-level columns:

| Column | Meaning |
|---|---|
| `patient` | patient key shared by all of the patient's tumors. Like `sample`, it must match `^[A-Za-z0-9][A-Za-z0-9._-]*$` (letters, digits, `.`, `_`, `-`; not starting with `.`, `_` or `-`): ids reach file names and command lines |
| `order` | integer; 1 = primary, 2.. = later in time; unique per patient |
| `bam` | the tumor's BAM (`*.bam`, must exist); GBCMS genotypes the patient's union sites in it |
| `bai` | its index (`*.bai` or `*.bam.bai`, must exist), **named for its own BAM**: `<bam>.bai` or `<bam stem>.bai` (GBCMS looks for `X.bai`, then `X.bam.bai`) |

Each patient needs exactly one `order == 1` and at least 2 tumors; others are rejected with a logged count. CSV column
order does not matter. The sample-level schema (`assets/schema_input.json`) is unchanged: a sample-level run never
asks for BAMs.

Worked example (synthetic names and paths only):

```csv
sample,maf,facets_hisens_cncf,hla_file,patient,order,bam,bai
tumorA1,/path/to/mafs/tumorA1.maf,/path/to/facets/tumorA1_hisens.cncf.txt,/path/to/hla/tumorA1_hla.txt,patA,1,/path/to/bams/tumorA1/tumorA1.bam,/path/to/bams/tumorA1/tumorA1.bam.bai
tumorA2,/path/to/mafs/tumorA2.maf,/path/to/facets/tumorA2_hisens.cncf.txt,/path/to/hla/tumorA2_hla.txt,patA,2,/path/to/bams/tumorA2/tumorA2.bam,/path/to/bams/tumorA2/tumorA2.bam.bai
tumorB1,/path/to/mafs/tumorB1.maf,/path/to/facets/tumorB1_hisens.cncf.txt,/path/to/hla/tumorB1_hla.txt,patB,1,/path/to/bams/tumorB1/tumorB1.bam,/path/to/bams/tumorB1/tumorB1.bai
tumorB2,/path/to/mafs/tumorB2.maf,/path/to/facets/tumorB2_hisens.cncf.txt,/path/to/hla/tumorB2_hla.txt,patB,2,/path/to/bams/tumorB2/tumorB2.bam,/path/to/bams/tumorB2/tumorB2.bam.bai
tumorB3,/path/to/mafs/tumorB3.maf,/path/to/facets/tumorB3_hisens.cncf.txt,/path/to/hla/tumorB3_hla.txt,patB,3,/path/to/bams/tumorB3/tumorB3.bam,/path/to/bams/tumorB3/tumorB3.bam.bai
```

`tumorB1` shows the other accepted index spelling. The BAMs follow the TEMPO cohort layout
`{bams_dir}/{sample}/{sample}.bam` + `{sample}.bam.bai`.

**Building the sheet.** `make_samplesheet.py --multisample --bams-dir <bams_dir>` (repo `neoantigen_reporun`, branch
`feat/multisample-samplesheet`) writes the `patient`, `order`, `bam` and `bai` columns from that layout. If any tumor
lacks a BAM or a usable index it logs counts only (`no_bam`, `no_bai`, `whitespace`) and exits 1 without writing a
sheet; `--no-check-bams` builds a sheet off-cluster without touching the filesystem (the pipeline's `exists: true`
schema check is then the only gate). It has not yet been run against the real BAM directory.

## Parameters

Defaults verified against `nextflow.config` / `nextflow_schema.json` at HEAD.

| Param | Default | Notes |
|---|---|---|
| `multisample` | `false` | enables patient-level mode |
| `gbcms_fasta` | `null` (**required** with `--multisample`) | uncompressed reference FASTA whose contig names match the BAMs (`params.reference_fasta` is bgzipped and cannot be used); the site list takes its contig style from the `.fai` |
| `gbcms_fasta_fai` | `null` (**required** with `--multisample`) | the `.fai` of `gbcms_fasta` |
| `gbcms_min_base_quality` | `15` | GBCMS `--baq`: minimum Phred base quality at the site for a read to be counted (bam-readcount `-b 15` parity; Ruling 17). Integer >= 0 |
| `multisample_max_ref_mismatch_frac` | `0.02` | a patient whose union fails the reference-allele spot check (up to 200 SNP sites' `Reference_Allele` vs the `gbcms_fasta` base) above this mismatch fraction fails at `PATIENT_UNION_MAF` (wrong genome build; Ruling 21). Number in [0, 1] |
| `gbcms_max_zero_depth_frac` | `0.05` | a patient whose fraction of zero-depth (variant, tumor) cells exceeds this fails at `MAF_SPLITGENOTYPED`. Number in [0, 1] |
| `multisample_min_genotyped_alt` | `0` | `n_variants_genotyped_support` threshold (union variants not called in a tumor with genotyped alt >= N); `0` writes `NA` (not computed). Descriptive only, feeds nothing. Integer >= 0 |
| `multisample_fail_on_drop` | `true` | every view gets the union MAF and union netMHC TSVs, so a dropped joint SSM is a real defect and fails that patient (Ruling 18) |
| `phylowgs_engine` | `python` | `python`, `go` or `both` (`both` runs the downstream per engine) |
| `netmhc_scatter` | `false` | patient-level only (sample-level runs with it set fail at startup); routes netMHCpan through `subworkflows/local/netmhc_scatter` (chunk scatter + merge); always netMHCpan 4, so `netmhc3` is ignored (warned) |
| `netmhc_chunk_size` | `10000` (enumerated peptides per job) | sizes the scatter FASTA chunks (`netmhc_scatter`) and, with `netmhc_dedupe` wt/all, the peptide-list chunks (lines) of the deduplicated side |
| `netmhc_dedupe` | `off` (`off`, `wt`, `all`) | patient-level only; a non-`off` value also takes the scatter route (peptide-list mode) |

Fixed in `conf/modules.config`, not params: GBCMS `--maq 20 --filter_duplicate 1` and its resources (4 cpus,
12 GB x attempt, 4 h x attempt; an estimate, see below); `top_n_trees` 5 (`--top_n_trees 5`).

**Reference.** No default is set for `gbcms_fasta`. It must be the build the MAFs were called against, uncompressed,
with contigs named exactly as in the BAM headers. Checked (Ruling 21): at startup, a `.gz`/`.bgz` name, a malformed
`.fai` or a `.fai` that does not fit the FASTA stops the run; per patient, a site past its contig's `.fai` length or a
reference-allele mismatch fraction above `multisample_max_ref_mismatch_frac` fails `PATIENT_UNION_MAF`.
The test is `mismatches / checked > threshold`, so with the default 0.02 a patient with **fewer than 50 checked SNP
sites fails on a single mismatch** (for example an IUPAC or `N` base in the reference at a called site). Look at
`n_ref_checked` / `n_ref_mismatch` and the examples in that patient's `.command.err`; if the mismatch is genuine and
the build is right, re-run with a higher threshold (`--multisample_max_ref_mismatch_frac 0.1`, or `1` to disable
the check). A wrong build gives about 75% mismatches and still fails at any of these thresholds below that. Example only (Iris, bare contig names, GRCh37 plus viral contigs):

```
--gbcms_fasta     /data1/core006/ccs_pipelines/pipeline_resources/mskcc-igenomes/grch37/viral_reference/human_g1k_v37_plus_all_viruses.fa
--gbcms_fasta_fai /data1/core006/ccs_pipelines/pipeline_resources/mskcc-igenomes/grch37/viral_reference/human_g1k_v37_plus_all_viruses.fa.fai
```

GBCMS holds the whole FASTA in memory (~3.1 GB for GRCh37; more with extra contigs).

## Outputs

Under `<outdir>/<patient>/neoedit/`:
- `<patient>.union.maf` and `<patient>.union_metrics.tsv` (the per-patient union inputs; the metrics also carry
  `n_sites_gbcms`, `n_sites_noncanonical`, `n_multiallelic_positions`, `n_empty_hugo`, and the reference-allele spot
  check's `n_ref_checked`, `n_ref_mismatch`, `frac_ref_mismatch`, `ref_check`; Ruling 21)
- `<patient>.gbcms_sites.maf`: the GBCMS site list (union rows on canonical contigs, reference-style contig names,
  `Tumor_Seq_Allele1` = reference allele, empty count cells written as `0`, an empty `Hugo_Symbol` written as
  `Unknown` (Ruling 20; the union MAF keeps the empty value, `n_empty_hugo` counts them), a trailing `gbcms_pad`
  column of `.`). An input to GBCMS, not an analysis file. An empty `Variant_Classification` still fails.
- `<view>.ssm_metrics.tsv` (SSMs dropped per view) and the per-view annotated JSONs (NeoantigenEditing's output)
- `<patient>__<engine>.neoantigen_presence.tsv` (which tumor called each neoantigen)

Under `<outdir>/<patient>/phylowgs/`: the joint fit (`<patient>.summ.json.gz`, `.muts.json.gz`, `.mutass.zip`;
`<patient>-go.*` for the Go engine), its `ssm_data.txt` / `cnv_data.txt`, `sample_order.tsv` and the chain files.

Under `<outdir>/<patient>/` for a failed patient: one of `hla_check_FAILED.tsv`, `union_FAILED.tsv`,
`genotyping_FAILED.tsv`, `ssm_drop_FAILED.tsv`, `per_tumor_counts_FAILED.tsv` (same row as in
`multisample_failed_patients.tsv`). `docs/output.md` carries the user-facing version of this layout.

Under `<outdir>/<patient>/genotyped/`:
- `<patient>.genotyped.maf`: GBCMS's `--omaf` table (42 columns, S rows per variant, `Tumor_Sample_Barcode` = tumor)
- `<patient>.genotype_metrics.tsv` (`metric<TAB>value`; per-tumor values comma-joined in `sample_ids` order):
  `n_variants`, `n_variants_noncanonical`, `n_samples`, `n_cells`, `n_zero_depth_cells`, `frac_zero_depth_cells`,
  `n_called_cells`, `n_genotyped_only_cells`, `n_multiallelic_positions`, and per tumor `n_called`, `median_depth`,
  `n_alt_support_ge1`, `n_zero_depth_floored`.
- The per-tumor `<tumor>.genotyped.maf` files are intermediates (work dir only).

Under `<outdir>/<patient>/<tumor>/` (per-tumor, Option B -- only what that tumor itself called):
- `<view>_neoantigens.tsv` (the `convertannotjson` columns, this tumor's rows only)
- `<view>.annotated.json` and `<view>.input.json` -- **these** are what a cBioPortal export manifest must name for
  that tumor (`<tumor>,<patient>,<view>.annotated.json,<view>.input.json`), **never** the union
  `*_annotated.json` / `*_input.json`: the union files would give the tumor values for neoantigens and mutations it
  never called (verified against neoantigen-utils' `cbioportal_export`).
- `<view>.per_tumor_counts.tsv` (last column `n_variants_genotyped_support`, `NA` unless
  `multisample_min_genotyped_alt` >= 1), `<view>.clone_called_counts.tsv`

Under `<outdir>`: `multisample_view_metrics.tsv` (one row per view: `patient`, `tumor`, `engine`, then the six
dropped-SSM metric columns of `<view>.ssm_metrics.tsv`), `neoedit_per_tumor_counts.tsv` (one row per view) and
`multisample_failed_patients.tsv` (always; header-only when no patient failed).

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

## What is verified vs unverified

| Item | Status | Evidence |
|---|---|---|
| Patient-level graph wiring, GBCMS/splitter per-patient failure, failed-patient table, param plumbing | verified **locally with stubs only** (containerless nf-test, fake GBCMS) | task reports G0-G6, GP |
| `union_maf.py`, `split_genotyped_maf.py`, `per_tumor_counts.py` gates | verified by pytest, each gate with a recorded kill | same |
| Real GBCMS container (`ghcr.io/msk-access/gbcms:1.2.5`) on the synthetic 3-BAM fixture, Iris | **41 PASS / 2 FAIL**, run **before** the segfault fix: `--omaf` layout, counts, splitter, zero-depth floor, `create_phylowgs_inputs.py` and a short multievolve all passed | `notes/2026-12-17-gbcms-container-evidence.md` |
| ... failure 1: binary reports **1.2.4**, not 1.2.5 | open: **John decides** (accept 1.2.4 behaviour, or build and pin an image from tag `v1.2.5`) | same note, section 1 |
| ... failure 2: SIGSEGV on a site list whose rows end in an empty field | fixed (`gbcms_pad` column, empty counts as `0`); fix confirmed by a local controlled run of the binary; the Iris job has **not** been re-run on the fixed site list | same note, section 2 |
| GBCMS runtime and memory on real WES BAMs | **unmeasured** (12 GB / 4 h is an estimate; the fixture run measured container start-up only) | Ruling 12 |
| GBCMS on BAMs whose contigs differ from the FASTA, and its other real error exits | not run | same note, section 6 |
| `tests/default.nf.test` (sample-level snapshot) and `modules/local/phylowgs/createinputmulti` `two_samples` | **not run** since these changes: they need the real containers (Iris or CI); docker here cannot read staged symlinks | G0/G4 reports |
| `make_samplesheet.py --multisample --bams-dir` against the real BAM directory | not run (tested on synthetic layouts) | G8 report |
| Multi-allelic positions: two alleles at one site are two ssm rows | verified on the fixture (real GBCMS + parser); whether `generate_input` / NeoantigenEditing match ssms on `chrom_pos` only is **unchecked** | amendment, correction to Rulings 7 and 14 |
| Go-vs-Python engine comparison | simulation **running**, no result yet; the Iris pilot has not run | -- |
| Full pipeline end to end on real data in containers | **not run** | -- |

## Known limits

- No real full-pipeline container run has happened. Pieces were run with stubs, synthetic fixtures and individual
  containers; `tests/default.nf.test` ignores `*_input.json`, `*_annotated.json` and netMHC contents (layout gate
  only) even when it runs.
- Patient-level views use the per-patient union MAF and union netMHC TSVs (N5). The peptide/netMHC stage has been
  exercised end to end with stubs and with the real scripts of the union/rename/restore chain, **not** in a real
  container run (`generateMutFasta` and netMHCpan were not re-run for the patient-level wiring).
- Genotyping adds one sequential pass over a patient's S BAMs before PhyloWGS can start; `-resume` reruns it
  whenever the site list changes.
- Structural variants (neoSV) are refused in patient-level mode: the collision-safe ids cover the union MAF only, so
  an SV FASTA would reach netMHCpan with ids that cannot be mapped back. The samplesheet has no SV column today, so
  the guard is a safety net, not a restriction in practice.
- With `netmhc_scatter` / `netmhc_dedupe` on, patient-level mode runs netMHCpan only; netMHCstabpan is skipped
  (nothing downstream reads its TSVs).
- Go engine: write-results verified at S=2 on a synthetic fixture only; sampler quality is the pilot question. With
  steps 3-4 gone the engine comparison is tree-level only (LLH, K, clone structure, per-tumor counts).
- Joint PhyloWGS can need up to 168 h (Python flat 168 h; Go 144 h x attempt capped 168 h, 80 GB x attempt); the 6 h
  runtime target applies to the sample-level path.
- `chr`-prefixed MAFs are dropped by PhyloWGS; normalised only in patient-level mode.
- ALIGNTOIEDB on the Go path: diagnosed, not fixed or confirmed.
- Pilot: `select_pilot.py` and `engine_compare.py` exist in the `neoantigen_reporun` repo; the pilot has not run.
- HLA mismatch and union, GBCMS/splitter, view-check and per-tumor-count failures fail only that patient (see "Failed
  patients"); the gates under "Run-level gates" still abort the whole run.

## Notes (evidence and design)

`notes/2026-12-17-gbcms-container-evidence.md`, `notes/2026-12-15-dropped-ssm-and-effective-n.md`,
`notes/2026-12-15-go-write-results-s2.md`, `notes/2026-12-15-generate-input-multisample-design.md`,
`notes/2026-12-16-dual-mode-counts-and-netmhc-reuse.md`, `notes/2026-12-16-netmhc-id-encoding.md`,
`notes/2026-12-16-netmhc-scatter-evidence.md`, `notes/2026-12-15-aligntoiedb-go-path.md`. Plans: `plans/` (current:
`plans/2026-12-17-gbcms-genotyped-maf.md`).
