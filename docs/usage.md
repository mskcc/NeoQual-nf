# mskcc/NeoQual-nf: Usage

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Samplesheet input

You will need to create a samplesheet with information about the samples you would like to analyse before running the pipeline. Use this parameter to specify its location. It has to be a csv file with 4 columns, and a header row as shown in the examples below.

```bash
--input '[path to samplesheet file]'
```

```csv title="samplesheet.csv"
sample,maf,facets_hisens_cncf,hla_file
tumor_normal,temp_test_somatic_unfiltered.maf,facets_hisens.cncf.txt,winners.hla.txt
```

| Column               | Description                                        |
| -------------------- | -------------------------------------------------- |
| `sample`             | Custom sample name.                                |
| `maf`                | The path to a maf output by the TEMPO pipeline.    |
| `facets_hisens_cncf` | The path to the hisens cncf file output by facets. |
| `hla_file`           | A hla file from polysolver                         |

An [example samplesheet](../assets/samplesheet.csv) has been provided with the pipeline.

## Multisample (patient-level) mode

With `--multisample true` each patient is analysed jointly: a union MAF of the variants called in any of the patient's tumors, every union site genotyped in every one of the patient's BAMs with GetBaseCountsMultiSample, one joint PhyloWGS fit over all tumors, and per-tumor neoantigen tables. `sample` ids must be unique across the whole sheet. In this mode `sample` and `patient` may hold only letters, digits, `.`, `_` and `-`, and must start with a letter or digit. The samplesheet gains four columns:

| Column    | Description                                                                                   |
| --------- | --------------------------------------------------------------------------------------------- |
| `patient` | Patient key shared by all of the patient's tumors.                                            |
| `order`   | Integer; 1 = primary tumor, 2.. = later in time; unique per patient.                          |
| `bam`     | The tumor's BAM (`*.bam`).                                                                    |
| `bai`     | Its index, named for that BAM: `<name>.bam.bai` or `<name>.bai` for `<name>.bam`.             |

Patient-level mode also requires `--gbcms_fasta` and `--gbcms_fasta_fai`: an uncompressed reference FASTA (and its `.fai`) whose contig names match the BAMs and whose build is the one the MAFs were called on. The run stops at startup when `gbcms_fasta` is named `.gz`/`.bgz` or the `.fai` is malformed or does not fit the FASTA. Optional: `--gbcms_min_base_quality` (default 15), `--gbcms_max_zero_depth_frac` (default 0.05), `--multisample_max_ref_mismatch_frac` (default 0.02: a patient whose sampled SNP reference alleles disagree with `gbcms_fasta` above this fraction fails), `--multisample_min_genotyped_alt` (default 0 = not computed).

A data problem in one patient (HLA mismatch, union-MAF conflict or build mismatch, genotyping, a dropped SSM, a per-tumor count check) fails only that patient: the others complete, the patient is listed in `<outdir>/multisample_failed_patients.tsv`, and the run then exits with status 1. Treat exit 1 with a non-empty table as a partial success, not as something to retry unchanged: see [docs/output.md](output.md#failed-patients).

```bash
nextflow run mskcc/neoqual-nf \
   -profile prod,<docker/singularity> \
   --input patient_samplesheet.csv \
   --multisample true \
   --gbcms_fasta /path/to/reference.fa \
   --gbcms_fasta_fai /path/to/reference.fa.fai \
   --outdir <OUTDIR>
```

See [docs/superpowers/README-multisample.md](superpowers/README-multisample.md) for a worked samplesheet, every parameter (including the patient-level-only `--netmhc_scatter` / `--netmhc_dedupe`), the outputs, how a failed patient is reported, and what is verified so far.

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run mskcc/neoqual-nf \
   -profile prod,<docker/singularity> \
   --input samplesheet.csv \
   --outdir <OUTDIR>
```

This will launch the pipeline with the prod profile and either docker or singularity.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

## Pipeline-specific parameters

### PhyloWGS options

| Parameter                | Default | Description                                 |
| ------------------------ | ------- | ------------------------------------------- |
| `--phylo_burnin_samples` | `1000`  | Number of burn-in samples for PhyloWGS MCMC |
| `--phylo_mcmc_samples`   | `2500`  | Number of MCMC samples for PhyloWGS         |
| `--phylo_num_chains`     | `15`    | Number of MCMC chains for PhyloWGS          |

### Neoantigen filtering

| Parameter     | Default | Description                                                              |
| ------------- | ------- | ------------------------------------------------------------------------ |
| `--kd_cutoff` | `500`   | Binding affinity cutoff in nM. Peptides with Kd above this are excluded. |
| `--netmhc3`   | `true`  | Use netMHC 3-column output format                                        |

### Fitness model parameters

| Parameter             | Default   | Description                                  |
| --------------------- | --------- | -------------------------------------------- |
| `--compute_fitness_a` | `22.8976` | Sigmoid shift parameter (a) for R component  |
| `--compute_fitness_k` | `1`       | Sigmoid slope parameter (k) for R component  |
| `--compute_fitness_w` | `0.2240`  | Weight parameter (w) balancing logC and logA |

### Reference files

| Parameter     | Default | Description                        |
| ------------- | ------- | ---------------------------------- |
| `--iedbfasta` | —       | Path or URL to IEDB FASTA file     |
| `--cds`       | —       | Path or URL to CDS FASTA file      |
| `--cdna`      | —       | Path or URL to cDNA FASTA file     |
| `--gtf`       | —       | Path or URL to GTF annotation file |

> [!NOTE]
> These reference files are set in the `test` and `prod` profiles. Override them only if using custom references.

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run mskcc/neoqual-nf -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull mskcc/neoqual-nf
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [mskcc/neoqual-nf releases page](https://github.com/mskcc/neoqual-nf/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `prod`
  - A profile with a complete configuration for running on production
  - Includes links to pipeline resources
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow `24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
