# mskcc/neoqual-nf: Output

## Introduction

This document describes the output produced by the NeoQual pipeline.

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.

## Pipeline overview

The sections below describe the default (sample-level) layout; patient-level mode (`--multisample true`) is described under [Multisample (patient-level) outputs](#multisample-patient-level-outputs).

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps:

1. Create phylogenetic trees using [PhyloWGS](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-015-0602-8)
2. Use [netMHCpan-4](https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/) to calculate binding affinities
3. Use [netMHCpanStab](https://services.healthtech.dtu.dk/services/NetMHCstabpan-1.0/) to calculate stability scores
4. Use Luksza et al.'s neoantigen quality and fitness computations tool ([NeoantigenEditing](https://github.com/LukszaLab/NeoantigenEditing)) to evaluate peptides

Additionally, we provide pipeline information with report metrics generated during the workflow execution

### PhyloWGS

<details markdown="1">
<summary>Output files</summary>

- `phylowgs/`
  - `*.summ.json.gz`: JSON-formatted tree summaries
  - `*.muts.json.gz`: JSON-formatted list of mutations
  - `*.mutass.zip`: Zipped folder of JSON-formatted SSM and CNV assignments

</details>

### netMHCpan

<details markdown="1">
<summary>Output files</summary>

- `netmhcpan/`
  - `*.xls`: TSV/XLS file of netMHCpan. This contains the MUT or WT antigens
  - `*.WT.netmhcpan.output,*.MUT.netmhcpan.output`: STDOUT file of netMHCpan. A uniquely formated file of neoantigens. This contains either the MUT or WT neoantigens. Neoantigenutils contains a parser for this file.

</details>

### netMHCstabpan

<details markdown="1">
<summary>Output files</summary>

- `netmhcstabpan/`
  - `*.xls`: TSV/XLS file of netMHCstabpan stability predictions. This contains MUT or WT peptide stability scores.
  - `*.WT.netmhcstabpan.output,*.MUT.netmhcstabpan.output`: STDOUT file of netMHCstabpan. Contains either the MUT or WT stability predictions.

</details>

### Neoantigen Editing Final Output

<details markdown="1">
<summary>Output files</summary>

- `neoantigenediting/`
  - `*._annotated.json`: The final output of the pipeline. This file is an annotated version of the tree output from phyloWGS with an extra property titled 'neoantigens'. Each entry in 'neoantigens' is a property with properties describing the neoantigen. These neoantigen properities are described below

    "id": "XSYI_MG_M_9_C1203_11",

    "mutation_id": "X_72667534_C_G",

    "HLA_gene_id": "HLA-C\*12:03",

    "sequence": "ASRSRHSPY",

    "WT_sequence": "PSRSRHSPY",

    "mutated_position": 1,

    "Kd": 192.03,

    "KdWT": 4582.17,

    "R": 0.8911371281207195,

    "logC": 2.263955023939215,

    "logA": 3.1722763542054815,

    "quality": 2.645601185190205

  The above is an example output from a run. Each neoantigenic mutation will have an output like this.
  - id: This is a unique id that combines an id created from the mutation, HLA allele, and window.
  - mutation_id : ID containing the chromosome, position, ref and alt allele. I and D denote insertions and deletions respectively.
  - HLA_gene_id : The HLA gene this neoantigen binds to
  - sequence : Mutated sequence
  - WT_sequence : The wild type sequence
  - mutated_position : The position of the first difference
  - Kd: Binding affinity in nM from netMHCpan for the mutated peptide
  - kdWT : Binding affinity in nM from netMHCpan for the wild type peptide
  - R : Similarity of mutated peptide to IEDB peptides
  - logC : the log of the cross-reactivity
  - logA : Log of the amplitude. This is a function of kd/kdWT and a constant
  - quality: The final output of the pipeline and neoantigen editing. A higher quality is a better neoantigen. This is decribed in the Luksza et al. paper and is visualized below

</details>

### Multisample (patient-level) outputs

With `--multisample true` the per-sample layout above is not used. Outputs are grouped per patient (`<patient>` = the
samplesheet's `patient` column, `<tumor>` = its `sample` column, `<engine>` = `python` or `go`, and
`<view>` = `<patient>__<tumor>__<engine>`). The authoritative description, with every metric, is
[docs/superpowers/README-multisample.md](superpowers/README-multisample.md).

<details markdown="1">
<summary>Output files</summary>

- `<outdir>/` (run level)
  - `multisample_failed_patients.tsv`: `patient`, `check`, `reason`; always written, header-only when no patient
    failed. Authoritative for the run that wrote it (see "Failed patients" below).
  - `multisample_view_metrics.tsv`: one row per view, the dropped-SSM counts.
  - `neoedit_per_tumor_counts.tsv`: one row per view of every patient that completed.
- `<patient>/hla/`: `<patient>.hla_check.txt` and `<patient>.hla_check_metrics.tsv` (HLA equality check).
- `<patient>/neoedit/`
  - `<patient>.union.maf`: one row per variant called in any tumor (the annotation MAF peptides, netMHC and
    `generate_input` read).
  - `<patient>.union_metrics.tsv`: `metric<TAB>value`: union counts, then the GBCMS site-list counts
    (`n_sites_gbcms`, `n_sites_noncanonical`, `n_multiallelic_positions`, `n_empty_hugo`) and the reference-allele
    spot check (`n_ref_checked`, `n_ref_mismatch`, `frac_ref_mismatch`, `ref_check`).
  - `<patient>.gbcms_sites.maf`: the GBCMS input site list (not an analysis file).
  - per view: `<view>.summ.json.gz` (the tumor's view of the joint tree), `<view>.ssm_metrics.tsv` (dropped SSMs),
    `<view>_patient_<view>_input.json` and `<view>_annotated.json` (`generate_input` / NeoantigenEditing on the
    patient's union inputs, so union-scoped).
  - `<patient>__<engine>.neoantigen_presence.tsv`: which tumor called each neoantigen.
- `<patient>/phylowgs/`: the joint fit over all of the patient's tumors: `<patient>.summ.json.gz`,
  `<patient>.muts.json.gz`, `<patient>.mutass.zip` (Python engine; `<patient>-go.*` for the Go engine), the joint
  `ssm_data.txt` / `cnv_data.txt`, `sample_order.tsv` and the chain files.
- `<patient>/genotyped/`: `<patient>.genotyped.maf` (GBCMS table, one row per variant and tumor) and
  `<patient>.genotype_metrics.tsv`.
- `<patient>/<tumor>/` (only what that tumor itself called): `<view>_neoantigens.tsv`, `<view>.annotated.json`,
  `<view>.input.json`, `<view>.per_tumor_counts.tsv`, `<view>.clone_called_counts.tsv`. A cBioPortal manifest must
  name these per-tumor JSONs, never the union `*_annotated.json` / `*_input.json`; the clone-level loads in them are
  still union-scoped (see the cBioPortal caveat in README-multisample).
- `<patient>/neoantigenutils/`: the patient's formatted netMHCpan / netMHCstabpan TSVs with the legacy peptide ids
  restored; `<patient>/peptide_ids/`: the peptide-id rename sidecar and collision report.

</details>

#### Failed patients

A data problem in one patient fails only that patient; the others complete, then the run exits non-zero. The patient
is listed in `multisample_failed_patients.tsv` with the failing `check` and gets one report at
`<outdir>/<patient>/`:

| `check` | Report | Typical cause | What the patient still has |
|---|---|---|---|
| `HLA_CHECK` | `hla_check_FAILED.tsv` | tumors carry different HLA alleles | the report only |
| `union_maf` | `union_FAILED.tsv` | annotation conflict between tumors, duplicate key, site past its contig, reference-allele mismatch (wrong build) | `hla/` |
| `GBCMS_MULTI` / `MAF_SPLITGENOTYPED` | `genotyping_FAILED.tsv` | BAM/contig problem, zero-depth fraction above `gbcms_max_zero_depth_frac` | `hla/`, union MAF, metrics, site list (and the GBCMS table for a splitter failure) |
| `view_metrics` | `ssm_drop_FAILED.tsv` | a joint SSM dropped by `generate_input` | everything up to the views; no NeoantigenEditing, per-tumor or presence outputs |
| `per_tumor_counts` | `per_tumor_counts_FAILED.tsv` | a per-tumor count check | everything up to NeoantigenEditing and the passed views' `<patient>/<tumor>/` files; no presence matrix and no rows in `neoedit_per_tumor_counts.tsv` |

The script's own message is in the failed task's `.command.err` (work dir in the `Error is ignored` line of
`.nextflow.log`). Publishing never deletes: a `*_FAILED.tsv` from an earlier run survives a fixed re-run into the same
`<outdir>`, so trust the new `multisample_failed_patients.tsv`. Exit status 1 with a non-empty table means a partial
success: the other patients' outputs are complete, and re-running unchanged repeats the same failure.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `software_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameter's are used when running the pipeline.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
