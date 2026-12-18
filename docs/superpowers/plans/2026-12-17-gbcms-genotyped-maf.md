# Genotyped patient MAF (GBCMS) + removal of NeoantigenEditing steps 3–4 — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development
> (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use
> checkbox (`- [ ]`) syntax for tracking.

**Goal:** In `--multisample` mode, genotype every union site in every one of a patient's BAMs with
GetBaseCountsMultiSample so PhyloWGS's S-column `ssm_data.txt` carries measured counts in every
cell, and remove NeoantigenEditing steps 3 and 4 entirely. Sample-level behaviour stays unchanged.

**Architecture:** `PATIENT_UNION_MAF` gains a GBCMS-shaped site list; a new local `GBCMS_MULTI`
(repeated `--bam`) genotypes it against the patient's S BAMs; a new `MAF_SPLITGENOTYPED` re-attaches
annotation and writes one per-sample MAF; those replace the per-tumor MAFs as
`PHYLOWGS_CREATEINPUTMULTI`'s input. Peptides, netMHC and `generate_input` keep the union
annotation MAF. The pair step (`NEOEDIT_PAIR`, `bin/neoedit_pair.py`) and everything it produced is
deleted; the dropped-SSM metric moves to a new collected table.

**Tech Stack:** Nextflow DSL2 (nf-core template), nf-test, Python 3.11 stdlib `csv` (no pandas) for
the new scripts, pytest; containers `ghcr.io/msk-access/gbcms:1.2.5`,
`neoantigen-utils-base:1.6.1`, `phylowgs:v1.5.2-msk`. Local tooling: `samtools`, `pysam 0.23.3`.

**Spec:** `docs/superpowers/specs/2026-12-17-gbcms-genotyped-maf-amendment.md` (Rulings 1–14),
amending `docs/superpowers/specs/2026-12-15-multisample-neoedit-design.md`.

## Global Constraints

- `--multisample` default `false`; with it off every existing nf-test snapshot is unchanged, and
  `assets/schema_input.json` is not edited.
- Patient-level samplesheet: `sample,maf,facets_hisens_cncf,hla_file,patient,order,bam,bai`.
- One rank-sorted stream: `sample_ids`, `mafs`, `cnvs`, `bams`, `bais` are parallel lists built
  from ONE sorted stream (the contract in `modules/local/phylowgs/createinputmulti/main.nf`),
  never from separately sorted or separately joined channels. Element k is tumor `idx` k.
- `called` = membership of that tumor's own (pre-genotyping) MAF. Never a count threshold
  (Ruling 5).
- Nothing under `modules/msk/**` is edited. No `ext.prefix` on `PATIENT_UNION_MAF` or
  `PHYLOWGS_SELECTVIEW` (name-based guards depend on it).
- Every new filter, drop or sentinel is counted and written to a metrics TSV; a script that can
  no-op raises or logs a count, never returns a plausible empty result.
- No patient/sample IDs anywhere (synthetic names only: `patA`, `tA1`, `s1`…). Iris only through
  `hpcgate`. Pushing, tagging and merging wait on John. Commits name files explicitly and carry no
  session trailer.
- Local docker runs of amd64 images are not attempted (qemu segfaults); the real GBCMS container
  runs on Iris under singularity only.

## Review Focus

1. **A view fed a genotyped MAF instead of the union MAF** (Ruling 5/9): `called` must not inflate
   to "every variant in every tumor". Test in G6 step 1 (`called` column honoured) and by the
   name-based `checkViewInputs` guard, which stays.
2. **A (variant, sample) cell missing from the GBCMS output** — a silently short table would give
   PhyloWGS fewer than S counts: `split_genotyped_maf.py` raises with counts. Test in G3.
3. **Zero-coverage cells** (`d == 0`): counted, not imputed, and over 5% fails the task. Test in
   G3 and verify against the real sampler in G7.
4. **Chromosome style** (Ruling 4): the site MAF must match the FASTA/BAM contigs and the split
   output must be bare; neither style matching the `.fai` fails naming both. Test in G1.
5. **Annotation loss through GBCMS** (`--omaf` keeps only Hugo_Symbol / Variant_Classification /
   Caller): the splitter must restore the union row's full annotation, and disagreement on the two
   surviving columns is an error. Test in G3.
6. **The test suite stays green after every task**: G0 removes the step-4 table *and* adds its
   replacement in the same task; G4 threads `bam`/`bai` through unused channels before G5 consumes
   them.

---

### Task G0: Remove NeoantigenEditing steps 3 and 4

**Files:**
- Delete: `modules/local/neoedit/pair/{main.nf,meta.yml,environment.yml,tests/main.nf.test}` (whole
  directory), `bin/neoedit_pair.py`, `tests/python/test_neoedit_pair.py`,
  `tests/python/fixtures/ref_pair/` (whole directory)
- Modify: `subworkflows/local/multisample_neoedit/main.nf` (drop the `NEOEDIT_PAIR` include,
  `step4Columns`, `step4MetricColumns`, `ch_primary`, `ch_pairs`, `ch_pairs_tsv`, `ch_step4_tsv`
  and the `step4`/`step3`/`tilde`/`step4_tsv`/`pairs_tsv` emissions; add `ch_view_metrics_tsv`),
  `conf/modules.config` (remove the `NEOEDIT_PAIR` selector; reword the `NEOEDIT_VIEWMETRICS`
  comment), `workflows/neoqual-nf.nf` (`ch_tsv_out = MULTISAMPLE_NEOEDIT.out.step4_tsv` →
  `.out.view_metrics_tsv`), `nextflow_schema.json` (`multisample_fail_on_drop` help text),
  `tests/multisample.nf.test`, `subworkflows/local/multisample_neoedit/tests/main.nf.test`,
  `bin/per_tumor_counts.py` + `modules/local/neoedit/pertumorcounts/meta.yml` (docstring
  references to step 3/4 only), `docs/superpowers/README-multisample.md`,
  `docs/superpowers/specs/2026-12-15-multisample-neoedit-design.md` (status header → see G9)

**Interfaces:**
- Produces: `MULTISAMPLE_NEOEDIT.out.view_metrics_tsv` = `<outdir>/multisample_view_metrics.tsv`,
  header `patient\ttumor\tengine\t` + `viewMetricColumns()` (`n_ssm_joint`, `n_ssm_kept`,
  `n_ssm_dropped`, `frac_ssm_dropped`, `n_clones_emptied`, `n_clones_partial`), one row per view,
  `sort: true`.
- `ch_terminal_done` (the failed-patient gate's release) becomes
  `ch_view_metrics_tsv.mix(ch_per_tumor_counts_tsv, MULTISAMPLE_PEPTIDES.out.restored…)` plus the
  presence matrices already counted via `ch_failed_tsv`.

**Removal checklist** (tick each; `grep -rn 'NEOEDIT_PAIR\|neoedit_pair\|tilde_x\|step4\|step3_clones\|Effective_N\|neoedit_pairs' --include='*' . | grep -v '^./.git/\|^./docs/superpowers/notes/'` must come back empty except the amendment, this plan and the base spec's superseded markers):

- [ ] `modules/local/neoedit/pair/**` deleted
- [ ] `bin/neoedit_pair.py` deleted
- [ ] `tests/python/test_neoedit_pair.py` deleted
- [ ] `tests/python/fixtures/ref_pair/**` deleted
- [ ] `conf/modules.config`: `.*MULTISAMPLE_NEOEDIT:NEOEDIT_PAIR` selector removed
- [ ] `subworkflows/local/multisample_neoedit/main.nf`: include, pair channels, both column
      helpers, both collected tables, five emissions removed; `view_metrics_tsv` added
- [ ] `workflows/neoqual-nf.nf`: `ch_tsv_out` repointed
- [ ] `nextflow_schema.json`: `multisample_fail_on_drop` help text no longer names
      `neoedit_step4.tsv`
- [ ] `tests/multisample.nf.test`: `step4` / `step3` collections and the `neoedit_step4.tsv`
      assertions replaced by `multisample_view_metrics.tsv` ones; the "mode off" assertion keeps
      `MULTISAMPLE|SELECTVIEW|CREATEINPUTMULTI` and drops `NEOEDIT_PAIR`
- [ ] `subworkflows/local/multisample_neoedit/tests/main.nf.test`: `count('NEOEDIT_PAIR')`,
      `*.step4.json` and `neoedit_step4.tsv` assertions replaced
- [ ] `bin/per_tumor_counts.py`, `modules/local/neoedit/pertumorcounts/meta.yml`: step-3/4 wording
- [ ] `docs/superpowers/README-multisample.md`: outputs, limits and parameter table (G9 finishes
      the docs; this step only removes claims that are now false)
- [ ] `bin/compare_input_values.py`: check whether its `Effective_N` reference is about
      `*_input.json` values (keep) or about step 4 (remove) — it compares `*_input.json`, so expect
      keep; record which

- [ ] **Step 1:** Update `subworkflows/local/multisample_neoedit/tests/main.nf.test` and
      `tests/multisample.nf.test` first: replace every step-3/4 assertion with
      `multisample_view_metrics.tsv` assertions (`patientA` + `patientB` × 2 engines × their tumors
      = 5 views × 2 engines = 10 rows for the stub fixture; header row makes 11 lines) and assert
      no `*.step4.json` / `*.step3_clones.tsv` is published anywhere. Run
      `nf-test test tests/multisample.nf.test --profile docker` — expect FAIL (the table does not
      exist yet).
- [ ] **Step 2:** Work the checklist above.
- [ ] **Step 3:** Run `nf-test test tests/multisample.nf.test subworkflows/local/multisample_neoedit/tests/main.nf.test --profile docker`
      and `uv run --with pytest pytest tests/python -q`. Expect PASS.
- [ ] **Step 4:** Run `nf-test test tests/default.nf.test --profile docker`. Expect PASS,
      snapshot unchanged (mode-off guarantee).
- [ ] **Step 5:** Kill check for Ruling 2: in a scratch copy of the stub fixture, make one view's
      `*_input.json` drop a clone's mutations and confirm `NEOEDIT_VIEWMETRICS --fail-on-drop`
      fails that view (the gate must still have a kill after the table moved). Record the command
      and its exit code in the commit message body.
- [ ] **Step 6:** Commit (explicit paths):
      `refactor(multisample): drop NeoantigenEditing steps 3 and 4`.

### Task G1: GBCMS site list from the union MAF (+ the two reference params)

**Files:**
- Modify: `bin/union_maf.py`, `tests/python/test_union_maf.py`,
  `modules/local/maf/union/{main.nf,meta.yml,tests/main.nf.test}`, `nextflow.config`,
  `nextflow_schema.json`, `conf/test_multisample.config`
- Create: `tests/fixtures/multisample/ref.fa.fai` (bare contigs `1`,`2`) and
  `tests/fixtures/multisample/ref_chr.fa.fai` (`chr1`,`chr2`) — two-line text fixtures

**Interfaces:**
- `union_maf.py` gains: `--fai PATH` and `--gbcms-sites OUT.maf` (both required together; giving
  one without the other is an error).
- `contig_style(fai_path: str) -> str` → `'chr'` | `'bare'`; raises `ValueError` naming both styles
  and the first five `.fai` names when neither covers `1`–`22`,`X`,`Y`.
- `write_gbcms_sites(rows, fai_path, out_path) -> dict` → counts
  `{n_sites_gbcms, n_sites_noncanonical, n_multiallelic_positions}`, merged into
  `union_metrics.tsv`. Per Ruling 3: canonical contigs only, contig names in the `.fai`'s style,
  `Tumor_Seq_Allele1 = Reference_Allele`, `Tumor_Sample_Barcode = <patient>`, the 14 required
  columns present and `Hugo_Symbol` / `Variant_Classification` non-empty on every row (else raise
  naming the column and the row count), no `#` lines after the header, `\n` endings only.
- Module: `PATIENT_UNION_MAF(tuple val(pmeta), val(sample_ids), path(mafs, stageAs: 'maf?/*'), path(fai))`
  → existing `maf`, `metrics`, `versions` plus
  `sites: [pmeta, "${pmeta.id}.gbcms_sites.maf"]`. Still no `ext.prefix`.
- Params: `gbcms_fasta` (string, null), `gbcms_fasta_fai` (string, null), both documented in
  `nextflow_schema.json` as "uncompressed reference FASTA matching the BAMs' contig names
  (`params.reference_fasta` is bgzipped and cannot be used)". `validateInputParameters()` errors
  when `params.multisample` and either is null.

- [ ] **Step 1:** Tests in `tests/python/test_union_maf.py` (names verbatim):
      `test_contig_style_bare`, `test_contig_style_chr`, `test_contig_style_unrecognised_raises`,
      `test_sites_maf_has_one_row_per_variant`,
      `test_sites_allele1_is_reference_allele`,
      `test_sites_barcode_is_patient`,
      `test_sites_drops_noncanonical_and_counts_them` (an `MT` and a `GL000…` row → both counted,
      neither written),
      `test_sites_renames_contigs_to_fai_style` (bare union MAF + `ref_chr.fa.fai` → `chr1`),
      `test_sites_requires_14_gbcms_columns` (drop `End_Position` from the input → raise naming it),
      `test_sites_empty_variant_classification_raises`,
      `test_sites_metrics_counts_multiallelic_positions`,
      `test_gbcms_sites_without_fai_raises`.
- [ ] **Step 2:** Run `uv run --with pytest pytest tests/python/test_union_maf.py -v`. Expect FAIL.
- [ ] **Step 3:** Implement (stdlib `csv` only, same style as the existing script).
- [ ] **Step 4:** Run. Expect PASS. Kill check: remove the `Tumor_Seq_Allele1` rewrite and show
      `test_sites_allele1_is_reference_allele` fails.
- [ ] **Step 5:** Extend `modules/local/maf/union/tests/main.nf.test` with
      `emits_gbcms_sites` (the fixture MAFs + `ref.fa.fai`: `sites` exists, row count equals the
      union row count minus non-canonical, header has the 14 columns) and update the stub block to
      touch the sites file. Run `nf-test test modules/local/maf/union/tests/main.nf.test`.
- [ ] **Step 6:** Commit `feat(multisample): GBCMS site list from the patient union MAF`.

### Task G2: `GBCMS_MULTI` local module, BAM fixtures and a fake GBCMS

**Files:**
- Create: `modules/local/gbcms/multibam/{main.nf,meta.yml,tests/main.nf.test}`,
  `tests/fixtures/multisample/make_bam_fixture.py`,
  `tests/fixtures/multisample/bams/{s1,s2,s3}.bam{,.bai}`,
  `tests/fixtures/multisample/ref.fa` (+ `.fai` from G1),
  `tests/fixtures/multisample/fake_gbcms.py`
- Modify: `conf/modules.config` (the `GBCMS_MULTI` selector of Ruling 12)

**Interfaces:** exactly Ruling 10's signature. Script:
`GetBaseCountsMultiSample --fasta ${fasta} --maf ${sites_maf} --omaf --output ${pmeta.id}.genotyped.maf ${bam_args} ${args}`,
`bam_args` = `--bam <id>:<bam>` per rank-sorted element. Groovy-level `error` before the script
runs when: the id/bam/bai list lengths differ; an id repeats; an id contains `:` or whitespace.
Stub writes a header-only `--omaf` table.
`make_bam_fixture.py` (pysam, seed 0) writes `ref.fa`/`.fai` (contigs `1`,`2`, ~2 kb each) and
`s1/s2/s3.bam` + indexes covering the fixture MAFs' positions, deliberately including: a variant
called only in `s1` with alt reads in `s1` and ref-only reads in `s2`; a variant with **zero**
reads in `s2`; one deletion; one multi-allelic position. Total fixture size target < 100 kB.
`fake_gbcms.py` parses `--maf/--output/--bam` and emits the 39 fixed `--omaf` columns plus the
three `_forward` columns, S rows per variant, `Tumor_Sample_Barcode` = the `--bam` sample name,
counts taken from a tiny `--counts` TSV so tests choose them.

- [ ] **Step 1:** Write `make_bam_fixture.py`, generate the fixtures, and assert with
      `samtools view -H` / `samtools idxstats` that each BAM has contigs `1`,`2` and the expected
      read counts. Commit the generated files (synthetic).
- [ ] **Step 2:** nf-test cases: `three_bams_fake` (PATH-injected `fake_gbcms.py`, no container:
      output has `3 × n_variants` rows and the three sample names),
      `duplicate_sample_id_fails`, `colon_in_sample_id_fails`, `list_length_mismatch_fails`, `stub`.
- [ ] **Step 3:** Run `nf-test test modules/local/gbcms/multibam/tests/main.nf.test`. Expect FAIL
      → implement → PASS.
- [ ] **Step 4:** Commit
      `feat(multisample): multi-BAM GetBaseCountsMultiSample module and BAM fixtures`.

### Task G3: `split_genotyped_maf.py` and `MAF_SPLITGENOTYPED`

**Files:**
- Create: `bin/split_genotyped_maf.py`, `tests/python/test_split_genotyped_maf.py`,
  `modules/local/maf/splitgenotyped/{main.nf,meta.yml,tests/main.nf.test}`
- Modify: `conf/modules.config` (publish `genotype_metrics.tsv` under
  `<outdir>/<patient>/genotyped`; the per-sample MAFs are intermediates and are not published)

**Interfaces:** the CLI of Ruling 6. Functions:
- `read_genotyped(path) -> dict[(chrom,pos,ref,alt)][sample] = {t_ref_count, t_alt_count, t_total_count, Hugo_Symbol, Variant_Classification}`
- `split(union_rows, genotyped, samples, called_by_sample) -> (dict[sample] -> rows, metrics)`;
  raises `ValueError` naming counts for: a variant with ≠ S rows, an unexpected or missing sample
  id, a variant in the union but not in the genotyped table (and vice versa), a non-integer or
  negative count, a `Hugo_Symbol`/`Variant_Classification` disagreement with the union row.
- Output rows per Ruling 6's table (bare contigs, `FILTER` empty, `called` TRUE/FALSE,
  `t_depth = t_total_count`).
- Module: `MAF_SPLITGENOTYPED(tuple val(pmeta), val(sample_ids), path(genotyped), path(union_maf), path(called_mafs, stageAs: 'called?/*'))`
  → `mafs: [pmeta, [<id>.genotyped.maf …]]` (emitted in rank order; the module errors if the
  written file list does not match `sample_ids` in order), `metrics`, `versions`.

- [ ] **Step 1:** Tests (names verbatim): `test_every_variant_gets_s_rows`,
      `test_annotation_restored_from_union` (an `HGVSp_Short`/`Feature` present only in the union
      row survives), `test_counts_copied_per_sample`,
      `test_called_column_matches_union_membership`,
      `test_missing_cell_raises_with_counts`, `test_extra_sample_raises`,
      `test_variant_only_in_genotyped_raises`, `test_variant_only_in_union_raises`,
      `test_fractional_count_raises`, `test_hugo_symbol_disagreement_raises`,
      `test_zero_depth_cells_counted_not_imputed` (a zero-coverage cell stays `0`/`0` and is
      counted), `test_zero_depth_over_threshold_fails` (exit non-zero at
      `--max-zero-depth-frac 0.05`), `test_contigs_written_bare`,
      `test_metrics_has_every_documented_column`.
- [ ] **Step 2:** Run `uv run --with pytest pytest tests/python/test_split_genotyped_maf.py -v`.
      Expect FAIL.
- [ ] **Step 3:** Implement (stdlib `csv`).
- [ ] **Step 4:** Run. Expect PASS. Kill check: make the S-rows check compare `>= 1` instead of
      `== S` and show `test_missing_cell_raises_with_counts` fails.
- [ ] **Step 5:** nf-test `split_three_samples` (G2's `fake_gbcms` output + the fixture union MAF:
      three MAFs named for the three ids, each with the union's row count, and a metrics file with
      the documented columns) and `stub`. Run.
- [ ] **Step 6:** Commit `feat(multisample): split the genotyped MAF into per-sample MAFs`.

### Task G4: `bam` / `bai` samplesheet columns

**Files:**
- Modify: `assets/schema_input_multisample.json`,
  `subworkflows/local/utils_nfcore_neoqual-nf_pipeline/main.nf` (mode-aware channel map),
  `subworkflows/local/multisample_input/main.nf` (+ its tests),
  `subworkflows/local/multisample_neoedit/main.nf` (accept the 6-element tumor tuple; `bam`/`bai`
  are carried but unused until G5), `workflows/neoqual-nf.nf` (the `GENERATEHLASTRING` map),
  `tests/fixtures/multisample/samplesheet_{ok,bad,stub,schema,dup_sample}.csv`,
  `tests/multisample.nf.test`, `conf/test_multisample.config` (comment)
- Create: nothing (BAM fixtures come from G2)

**Interfaces:** Ruling 11's schema. `MULTISAMPLE_INPUT.out.tumors` becomes
`[meta, maf, facets, hla, bam, bai]`; `patients` is unchanged. The sample-level branch of the
channel map still emits 4 elements.

- [ ] **Step 1:** Update the fixture samplesheets to 8 columns (pointing at G2's BAMs), then run
      `nf-test test subworkflows/local/multisample_input/tests/main.nf.test tests/multisample.nf.test --profile docker`.
      Expect FAIL (schema rejects the new columns).
- [ ] **Step 2:** Add a test `rejects_missing_bam_column` (a 6-column sheet in multisample mode
      fails validation naming `bam`) and `single_sample_sheet_unchanged` (the 4-column sheet still
      validates with `--multisample false`).
- [ ] **Step 3:** Implement the schema, the mode-aware map and the tuple widening.
- [ ] **Step 4:** Run the three nf-tests above plus `tests/default.nf.test`. Expect PASS,
      default snapshot unchanged.
- [ ] **Step 5:** Commit `feat(multisample): bam and bai samplesheet columns`.

### Task G5: Wire GBCMS into the patient-level graph

**Files:**
- Modify: `subworkflows/local/multisample_neoedit/main.nf`,
  `subworkflows/local/phylowgs_joint/main.nf` (drop the `imputed` emission),
  `modules/local/phylowgs/createinputmulti/main.nf` (remove the imputed block; add the S-column
  check), `modules/local/phylowgs/createinputmulti/tests/main.nf.test`, `conf/modules.config`,
  `tests/multisample.nf.test`, `subworkflows/local/multisample_neoedit/tests/main.nf.test`

**Interfaces:**
- One rank-sorted stream now carries five columns: `[idx, id, maf, cnv, bam, bai]`. From it:
  `ch_patient_mafs` (union + per-tumor counts, unchanged), `ch_gbcms_in`
  (`[pmeta, ids, bams, bais, sites]`), and `ch_joint_in` (`[pmeta, ids, genotyped_mafs, cnvs]`).
- `PATIENT_UNION_MAF` gains the `.fai` input (`Channel.value(file(params.gbcms_fasta_fai))`);
  `GBCMS_MULTI` takes `Channel.value(file(params.gbcms_fasta))` and the same `.fai`.
- `PHYLOWGS_CREATEINPUTMULTI` now receives `MAF_SPLITGENOTYPED.out.mafs` in place of the
  normalised per-tumor MAFs; its `imputed` output and `PHYLOWGS_JOINT.out.imputed` are removed
  (Ruling 7), and the script instead fails when any `ssm_data.txt` row's `a`/`d` does not have
  exactly S comma-separated values.
- `NEOEDIT_PERTUMORCOUNTS` / `NEOEDIT_PRESENCEMATRIX` keep receiving `ch_patient_mafs`
  (pre-genotyping MAFs) — assert this in the subworkflow test by file name
  (`*.bare_chrom.maf`, never `*.genotyped.maf`).

- [ ] **Step 1:** Extend `subworkflows/local/multisample_neoedit/tests/main.nf.test` (stub):
      `GBCMS_MULTI` and `MAF_SPLITGENOTYPED` each run once per passing patient and never for an
      HLA-failed patient; `PHYLOWGS_CREATEINPUTMULTI` is staged with `*.genotyped.maf` inputs;
      `NEOEDIT_PERTUMORCOUNTS` is staged with `*.bare_chrom.maf` inputs. Run — expect FAIL.
- [ ] **Step 2:** Update `modules/local/phylowgs/createinputmulti/tests/main.nf.test`: drop the
      `imputed` assertions, add `fails_when_a_sample_column_is_missing` (hand it a MAF lacking a
      variant → the S-column check fails). Run — expect FAIL.
- [ ] **Step 3:** Implement the wiring and the module changes.
- [ ] **Step 4:** Run `nf-test test subworkflows/local/multisample_neoedit/tests/main.nf.test modules/local/phylowgs/createinputmulti/tests/main.nf.test tests/multisample.nf.test --profile docker`
      and `tests/default.nf.test`. Expect PASS.
- [ ] **Step 5:** Record the Ruling 7 evidence in the commit body: `ssm_data.txt`'s `gene` column is
      `chrom_pos` (`VariantFormatter.format_variants`), so the removed `comm -12` against
      `chrom_pos_ref_alt` keys could never match.
- [ ] **Step 6:** Commit `feat(multisample): genotyped per-sample MAFs feed the joint PhyloWGS input`.

### Task G6: `called` column guard and the genotype-support column

**Files:**
- Modify: `bin/per_tumor_counts.py` (`called_ids`, `COUNT_COLUMNS`, docstring),
  `tests/python/test_per_tumor_counts.py`, `modules/local/neoedit/pertumorcounts/{main.nf,meta.yml}`,
  `conf/modules.config` (pass `--min-genotyped-alt` from `params.multisample_min_genotyped_alt`),
  `nextflow.config`, `nextflow_schema.json`

**Interfaces:**
- `called_ids(maf_path)` honours a `called` column when the MAF header has one: a row with
  `called == 'FALSE'` is not called, `TRUE` is, and anything else (blank, `NA`, `0`) raises naming
  the value and the row count. A MAF without the column behaves exactly as today.
- `per_tumor_counts.tsv` gains `n_variants_genotyped_support`: with
  `--min-genotyped-alt 0` (default) the cell is `NA`; with `n >= 1` it counts union variants not
  called in this tumor whose genotyped `t_alt_count >= n`, read from that tumor's
  `<id>.genotyped.maf` (new optional `--genotyped-maf` argument; absent ⇒ `NA`).
  *(Deviation, accepted in the G6 review: `--min-genotyped-alt >= 1` without `--genotyped-maf` is a
  parser error, not `NA`; an NA there would read as "computed, none". The module always passes the
  file. `NA` remains only for `--min-genotyped-alt 0`.)*
- Param `multisample_min_genotyped_alt` (integer, default 0).

- [ ] **Step 1:** Tests: `test_called_column_honoured`, `test_called_column_false_excludes_variant`,
      `test_called_column_unknown_value_raises`, `test_maf_without_called_column_unchanged`,
      `test_genotyped_support_na_when_threshold_zero`,
      `test_genotyped_support_counts_uncalled_with_alt_support`.
- [ ] **Step 2:** Run `uv run --with pytest pytest tests/python/test_per_tumor_counts.py -v`.
      Expect FAIL.
- [ ] **Step 3:** Implement.
- [ ] **Step 4:** Run. Expect PASS. Kill check (Review Focus 1): hand `per_tumor_counts.py` a
      genotyped MAF as `--all-tumors-mafs` and confirm `n_variants_called_in_tumor` is unchanged
      from the original-MAF run; then delete the `called`-column branch and show the same command
      inflates the count to the union size.
- [ ] **Step 5:** Commit `feat(multisample): called-column guard and genotype-support column`.

### Task G7: Real GBCMS container run (Iris)

**Files:**
- Create: `docs/superpowers/notes/2026-12-17-gbcms-container-evidence.md` (counts and conclusions
  only — no IDs, no paths into patient data)
- Modify: whichever of `bin/split_genotyped_maf.py`, `modules/local/gbcms/multibam/main.nf`,
  `conf/modules.config` the run shows to be wrong

**Interfaces:** no new ones. This task converts four UNVERIFIED items into evidence: the image's
version string, the `--omaf` column layout, zero-depth behaviour and the resource numbers.

- [ ] **Step 1:** `hpcgate` into Iris and pull the image into the pilot sif cache
      (`singularity pull <cache>/gbcms-1.2.5.sif docker://ghcr.io/msk-access/gbcms:1.2.5`); record
      `GetBaseCountsMultiSample --help | head -1`'s version string. Expected: `1.2.5`. If it is
      not, stop and tell John (Ruling 13's provenance risk).
- [ ] **Step 2:** Run `GBCMS_MULTI` on the committed synthetic fixture (BAMs, `ref.fa`, the
      fixture site MAF) as a submitted job. Assert: S rows per variant, the 39 + 3 columns in the
      documented order, `Tumor_Sample_Barcode` = the `--bam` names, `t_total_count` present and
      `t_depth` absent. Any difference is a fix in `split_genotyped_maf.py`, not a test tweak.
- [ ] **Step 3:** Zero-depth check (Ruling 8): with the fixture's zero-coverage cell, run
      `MAF_SPLITGENOTYPED` and then `create_phylowgs_inputs.py` in `phylowgs:v1.5.2-msk`, and a
      short `PHYLOWGS_MULTIEVOLVE` (2 chains, `-B 10 -s 20`) on the result. Expected: it completes
      and `ssm_data.txt` carries a `0`-valued `d` entry. **If PhyloWGS errors or produces NaN
      likelihoods**, add `--min-depth 1` to `split_genotyped_maf.py` (raising such a cell to
      `a = 1, d = 1`, i.e. a single uninformative read) with a `n_depth_floored_cells` metric and a
      WARN, and re-run; record which branch was taken.
- [ ] **Step 4:** Record wall time, peak RSS (`sacct`) and thread scaling for the fixture, and note
      that real-WES numbers are still unmeasured until the pilot.
- [ ] **Step 5:** Commit `docs(multisample): GBCMS container evidence` plus any code fix the run
      forced.

### Task G8: `make_samplesheet.py --multisample` writes `bam` and `bai`

**Files (repo `/Users/orgeraj/CCS_projects/neoantigen_reporun`, branch `feat/multisample-samplesheet`):**
- Modify: `make_samplesheet.py`
- Create/modify: `tests/test_make_samplesheet_multisample.py`

**Interfaces:**
- `find_bam(bam_root: str, pair_dir: str, sample: str) -> tuple[str, str] | None` → `(bam, bai)`,
  `None` when either is missing. Index lookup order: `<stem>.bai`, then `<bam>.bai`.
- CLI: `--bam-root` (default: derived from `--somatic-root`, see open question 1) and `--bam-glob`
  (default the TEMPO layout John confirms). `write_samplesheet(..., multisample=True)` appends
  `bam,bai`. New skip reasons `no_bam`, `no_bai`, counted in the existing `skipped` dict and
  logged. With `--multisample` and zero rows surviving BAM resolution, exit non-zero.

- [ ] **Step 1:** Tests with synthetic trees under `tmp_path` (names like `XXXXXX-P001-a`): both
      index spellings resolve; a missing index counts `no_bai` and drops the row; a patient losing
      one tumor to `no_bam` is then dropped as `single_tumor`; the written header is the 8-column
      one; a sample-level sheet is still 4 columns.
- [ ] **Step 2:** Run `uv run --with pytest,pandas pytest tests/test_make_samplesheet_multisample.py -v`.
      Expect FAIL → implement → PASS.
- [ ] **Step 3:** Commit in that repo: `feat(samplesheet): bam and bai columns for multisample mode`.

### Task G9: Docs and README pass

**Files:**
- Modify: `docs/superpowers/specs/2026-12-15-multisample-neoedit-design.md` (status header at the
  top pointing at the amendment, plus a superseded marker at the head of §5.2's CREATEINPUT_MULTI
  and NEOEDIT_PAIR bullets, §5.3, §6, §7 risks 3 and 10, §8 criteria 1 and 3),
  `docs/superpowers/README-multisample.md` (flow, samplesheet table, parameter table, outputs,
  limits), `docs/superpowers/plans/2026-12-15-multisample-neoedit.md` and
  `docs/superpowers/plans/2026-12-16-union-maf-followup.md` (one status line each pointing at this
  plan; their task bodies stay as the historical record),
  `docs/superpowers/specs/2026-12-17-gbcms-genotyped-maf-amendment.md` (tick the UNVERIFIED items
  G7 settled), `nextflow_schema.json` descriptions

- [ ] **Step 1:** Rewrite the README's "What it does", samplesheet, parameters (adding
      `gbcms_fasta`, `gbcms_fasta_fai`, `gbcms_max_zero_depth_frac`,
      `multisample_min_genotyped_alt`) and outputs sections against the code at HEAD; verify every
      param default by grepping `nextflow.config` rather than from memory.
- [ ] **Step 2:** Add the base spec's status header and the per-section superseded markers.
- [ ] **Step 3:** Re-run the full local suite (`nf-test test tests/ --profile docker`,
      `uv run --with pytest pytest tests/python -q`) and record the result in the commit body.
- [ ] **Step 4:** Commit `docs(multisample): genotyped-MAF mode, steps 3-4 removed`.

---

## Self-review (2026-12-17)

- **Amendment coverage:** Ruling 1 → G0; 2 → G0; 3 → G1; 4 → G1 (+G3 for the reverse rename);
  5 → G6; 6 → G3; 7 → G5; 8 → G3 + G7 step 3; 9 → no task needed (it is a decision *not* to
  change `generate_input`'s inputs; the existing `checkViewInputs` guard already enforces it, and
  G5 step 1 asserts the staging); 10 → G2; 11 → G4 + G8; 12 → G2/G5 config + G7 step 4;
  13 → G2 fixtures + G7; 14 → counted in G1 and G3, reported in G9.
- **Order keeps the suite green:** G0 swaps the step-4 table for the view-metrics table inside one
  task. G1–G3 add new scripts/modules nobody calls yet. G4 widens the tumor tuple and threads
  `bam`/`bai` unused. G5 is the only task that changes the live graph, and it has the stub-graph
  assertions written first. G6–G8 are leaf changes. G9 is docs only.
- **Type consistency:** `sample_ids` are the same strings in `PATIENT_UNION_MAF`, `GBCMS_MULTI`,
  `MAF_SPLITGENOTYPED` and `PHYLOWGS_CREATEINPUTMULTI`, all from the one rank-sorted stream;
  `<id>.genotyped.maf` is the only name the splitter writes and the only one the joint input
  accepts; `called` is TRUE/FALSE text in every artifact that carries it.
- **Gates with kills:** G0 step 5 (fail-on-drop), G1 step 4 (Allele1 rewrite), G3 step 4 (S-row
  check), G6 step 4 (`called` column). Each names a deliberately corrupted input, not a happy path.
- **Proportion:** ten tasks, each one implementer; mostly test lists and interfaces, no code
  bodies.

## Open questions only John can answer

1. **TEMPO BAM layout.** Where does the tumor BAM (and index) live relative to the pair dir
   `<somatic_root>/<patient>-*__<patient>-*`? G8 needs the default `--bam-glob`; it currently has
   none.
2. **Reference FASTA for GBCMS on Iris.** `params.reference_fasta` is a bgzipped Ensembl GRCh37
   FASTA, which GBCMS cannot read. Which uncompressed, `.fai`-indexed FASTA matches the BAMs'
   contig names (and is it the same build the MAFs were called against)?
3. **Failure granularity.** A GBCMS exit (missing contig, unreadable BAM) currently fails the whole
   run, unlike an HLA mismatch which fails one patient. Should GBCMS failures be routed through
   `multisample_failed_patients.tsv` instead? That is a small `errorStrategy` + accounting change,
   but it trades a loud stop for a per-patient drop.
4. **Genotype-support reporting.** Is the per-tumor `n_variants_genotyped_support` column enough,
   or do you also want a second presence matrix keyed on genotype support (alt ≥ N) alongside the
   called one?
5. **Multi-allelic collapse.** `create_phylowgs_inputs.py` keys SSMs on `(chrom, pos)` only, so two
   alternate alleles at one position become one SSM in **both** modes (pre-existing). Leave it
   counted, or fix it (which means patching the vendored parser and a container rebuild)?
6. **Pilot criteria.** With steps 3–4 gone, the Go-vs-Python comparison loses Σ and `delta_ll`. Is
   tree-level comparison (LLH spread, K, clone structure, per-tumor counts) enough to decide the
   engine question, or should the pilot wait?
