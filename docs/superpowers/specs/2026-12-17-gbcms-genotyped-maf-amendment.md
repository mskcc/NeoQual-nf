# Amendment: genotyped patient MAF (GBCMS), no NeoantigenEditing steps 3–4

Date: 2026-12-17. Branch `feat/multisample-neoedit` (worktree `wt-multisample-neoedit`).
**Amends** `docs/superpowers/specs/2026-12-15-multisample-neoedit-design.md` ("the base spec").
Implementation plan: `docs/superpowers/plans/2026-12-17-gbcms-genotyped-maf.md`.

This amendment is authoritative where it contradicts the base spec. Nothing here changes the
sample-level (single-sample) path: `--multisample` stays false by default and that graph is
untouched.

## 1. What John decided (2026-12-17)

1. **Drop NeoantigenEditing steps 3 and 4 entirely.** No pair outputs, no `tilde_x`, no
   `Effective_N` guard, no step-3 clone table. Kept: the joint PhyloWGS tree per patient,
   the per-tumor views, the per-tumor neoantigen tables (Option B), the presence matrix, the
   cBioPortal-compatible per-tumor `annotated`/`input` JSONs, the per-patient HLA gate.
2. **Every mutation in the patient MAF must have S rows** (S = number of that patient's tumors).
   Every position called in ANY tumor is genotyped in ALL of that patient's BAMs with
   GetBaseCountsMultiSample (GBCMS). The pooled-MAF / imputation approach is **replaced**, with
   no fallback.
3. **Patient-level samplesheets carry a BAM per tumor**: new `bam` and `bai` columns.

Consequence stated plainly: PhyloWGS's S-column `ssm_data.txt` now carries **measured** reference
and alternate counts for every (variant, tumor) cell. Absence in a tumor becomes an observation
("0 alt in N reads"), not an imputed assertion, which is the whole point of the change.

## 2. Status of the base spec

| Base-spec section | Status |
|---|---|
| §1 goal 1 (steps 3–4 per patient) | **SUPERSEDED**: dropped (Ruling 1) |
| §1 goal 2 (test the Go port on multi-sample input) | stands |
| §3 "run step 4 per patient; also the step 3 table" | **SUPERSEDED** |
| §5.2 `CREATEINPUT_MULTI` "a variant absent from one MAF is imputed by the script (alt = 0 at imputed depth); accepted for the pilot, logged per patient" | **SUPERSEDED** by Rulings 6–8: real counts, imputation becomes a no-op, the (broken) imputed counter is removed |
| §5.2 `NEOEDIT_PAIR` bullet | **SUPERSEDED**: module and script removed |
| §5.3 `*.step4.json`, `neoedit_step4.tsv`, `*.step3_clones.tsv`, the `tilde.json` annotated JSONs | **SUPERSEDED**: removed; the dropped-SSM metric moves to `multisample_view_metrics.tsv` (Ruling 2) |
| §5.3 per-tumor Option B outputs, presence matrix, union MAF, HLA gate, failed-patient table | stand |
| §6 `tilde_x` | **SUPERSEDED** (historical record only; the rule and its check script stay in the vault) |
| §7 risk 3 "imputed absent variants bias private clones" | **RETIRED** by this amendment (that is what GBCMS removes) |
| §7 risk 9 / §5.2 chromosome normalisation | **EXTENDED** by Ruling 4 (a third naming domain, the BAM/FASTA contigs, now exists) |
| §7 risk 10 (`Effective_N`), §8 pass criteria 1 and 3 (Δ log-likelihood, Σ) | **SUPERSEDED**: no step 4, so no Σ, no `delta_ll`, no `N_eff` |
| §8 pass criteria 2 and 4 (Go completes, S-length `cellular_prevalence`; mode-off snapshots) | stand; the pilot's engine comparison is now tree-level only (LLH, K, clone structure, per-tumor counts) |
| everything else | stands |

## 3. Rulings

Each ruling is a decision with its evidence. "Verified" means read in the source named; anything
not verified is marked UNVERIFIED and carries a verification step in the plan.

### Ruling 1 — Steps 3 and 4 are removed, not disabled

No param, no dead code path. Removed: `modules/local/neoedit/pair/**`, `bin/neoedit_pair.py`,
`tests/python/test_neoedit_pair.py`, `tests/python/fixtures/ref_pair/**`, the `NEOEDIT_PAIR`
selector in `conf/modules.config`, the pair channel/`step4Columns`/`step4MetricColumns` code and
the `step4`/`step3`/`tilde`/`step4_tsv`/`pairs_tsv` emissions of `MULTISAMPLE_NEOEDIT`, the
`neoedit_step4.tsv` / `neoedit_pairs.tsv` collected tables, and every doc/test reference. Full
checklist: plan task G0.

Rationale: a disabled-by-default pair step would still have to be kept correct (contract checks,
basinhopping, the reference fixture) for an output nobody reads. The `tilde_x` derivation and its
550-tree reference check are recorded in the base spec §6 and in the vault, so the knowledge is
not lost if the pair step ever returns.

Consequence: the published per-view annotated JSON is now `NEOANTIGEN_EDITING`'s output directly
(it previously also appeared with `tilde_x` added). `NEOANTIGEN_EDITING` itself stays: the
per-tumor Option B tables and the cBioPortal export read `F_I`, `F_P`, `neoantigen_load`, `TMB`
and clone frequencies from the annotated JSON.

### Ruling 2 — Keep `view_ssm_metrics` and `multisample_fail_on_drop` (run-level, default true)

> **SUPERSEDED in part (2026-12-18) by Ruling 18:** a failed view now fails only its patient, not
> the run.

Keep, as validation. With the union annotation MAF behind every view and, now, a genotyped row
for every (variant, tumor), *every* joint SSM must resolve in *every* view. `n_ssm_dropped > 0`
can then only mean a real defect — chromosome spelling, an id-scheme change (the 1.6.1 vs 1.6.2
`DEL` spelling), or a mis-wired join — so the gate has a real kill, not a by-design one.

Because `neoedit_step4.tsv` is removed, the metric needs a new home:

- `<outdir>/<patient>/neoedit/<view>.ssm_metrics.tsv` — unchanged, still published per view.
- `<outdir>/multisample_view_metrics.tsv` — **new** collected table, one row per view:
  `patient`, `tumor`, `engine`, then the six `viewMetricColumns()` in the script's order
  (`n_ssm_joint`, `n_ssm_kept`, `n_ssm_dropped`, `frac_ssm_dropped`, `n_clones_emptied`,
  `n_clones_partial`). `readViewMetrics` / `viewMetricColumns` are kept for it; the
  `primary_*` / `later_*` prefixing (which existed only because a step-4 row was a *pair*) goes.

`bin/view_ssm_metrics.py`, `modules/local/neoedit/viewmetrics/**` and the param are otherwise
unchanged. The param's `help_text` in `nextflow_schema.json` is reworded (it currently points at
`neoedit_step4.tsv`).

### Ruling 3 — The GBCMS site list is derived from the existing union MAF, in the same pass

The "union of called sites" is not a new artifact: `PATIENT_UNION_MAF` (`bin/union_maf.py`)
already emits exactly one row per variant key
(`Chromosome, Start_Position, Reference_Allele, Tumor_Seq_Allele2, Variant_Type`) over all of a
patient's tumors, with the **lowest-`order` tumor that called the variant** as the representative
row and every must-agree annotation column compared across tumors (**annotation conflicts stay
hard errors with a count** — unchanged; the same VEP/Genome Nexus run assumption holds).

So `bin/union_maf.py` gains a second output rather than a second module: `<patient>.gbcms_sites.maf`,
written in the same pass from the same representative rows. One pass means the site list and the
annotation MAF can never drift.

The site MAF is the union MAF's rows, with these differences, each forced by GBCMS's own parser
(verified in `GetBaseCountsMultiSample.cpp` v1.2.5, `loadVariantFileMAF`):

| Rule | Why |
|---|---|
| Require, and fail naming the missing one: `Hugo_Symbol, Chromosome, Start_Position, End_Position, Reference_Allele, Tumor_Seq_Allele1, Tumor_Seq_Allele2, Tumor_Sample_Barcode, Matched_Norm_Sample_Barcode, t_ref_count, t_alt_count, n_ref_count, n_alt_count, Variant_Classification` | GBCMS exits if any is absent. All 14 are present in the TEMPO MAF and in the repo's fixtures (checked against `tests/fixtures/multisample/s1.maf`) |
| `Variant_Classification` and `Hugo_Symbol` must be non-empty on every row *(amended 2026-12-18 by Ruling 20: an empty `Hugo_Symbol` is written as `Unknown` in the site list only and counted; an empty `Variant_Classification` stays a hard error)* | GBCMS falls back to `ONCOTATOR_VARIANT_CLASSIFICATION` and then exits |
| Write `Tumor_Seq_Allele1 = Reference_Allele` | GBCMS picks Allele1 as the ALT unless it is empty or equals the ref; forcing it to the ref makes `Tumor_Seq_Allele2` the counted allele, deterministically. A multi-allelic row whose Allele1 is a *different* alt would otherwise be genotyped for the wrong allele |
| `Tumor_Sample_Barcode = <patient key>` | free on this path; GBCMS overwrites it per output row with the `--bam` sample name anyway |
| No `#` lines after the header; no CRLF; no blank or short rows | GBCMS skips `#` only *before* the header and has no field-count check: a malformed row is undefined behaviour |
| Keep only canonical contigs (`1`–`22`, `X`, `Y` after Ruling 4's renaming), count the rest as `n_sites_noncanonical` | `create_phylowgs_inputs.py:is_good_chrom` drops everything else anyway, and a short contig name (`MT`) hits an unguarded `substr(3)` in GBCMS's sort |
| Emit `n_sites_gbcms`, `n_sites_noncanonical`, `n_multiallelic_positions` into the existing `union_metrics.tsv` | never a silent filter |
| *(added 2026-12-18, G7)* Write empty `t_ref_count … n_alt_count` cells as `0` and append a last column `gbcms_pad` = `.` | GBCMS's `getline(ss, item, '\t')` drops an EMPTY last field, so a row ending in an empty cell is one field short and the real binary segfaults (verified: `notes/2026-12-17-gbcms-container-evidence.md` §2) |

GBCMS's own `--omaf` de-duplication (key = anchor-padded chrom/pos/ref/alt) is then a no-op,
because the input already holds one row per variant. That matters: on a *pooled* MAF it would
have silently collapsed rows and kept an arbitrary one's `Hugo_Symbol` (unstable `std::sort`).

### Ruling 4 — Chromosome naming: three domains, one explicit conversion

There are now three naming domains:

- **(a) BAM / reference FASTA contigs.** GBCMS does no `chr` stripping or adding: the MAF
  `Chromosome` must match the BAM header exactly (it exits otherwise) and, for indels and complex
  variants, the FASTA/`.fai` names too.
- **(b) PhyloWGS**: bare `1`–`22`, `X`, `Y` only (`is_good_chrom`); anything else is dropped
  silently.
- **(c) peptides / `generate_input`**: the union MAF, bare today (`MAF_NORMALISE_CHROM` per tumor,
  base spec §5.2).

Rule: the GBCMS site MAF is written in **(a)**'s style, detected from the reference `.fai` — if
every canonical contig appears as `chr1…` use the `chr` prefix, if as `1…` use bare names, and if
neither matches, **fail naming both styles and the first few `.fai` names** (never guess). The
splitter (Ruling 6) converts back to **(b)** when it writes the per-sample MAFs, reusing
`bin/normalise_maf_chrom.py`'s rules. `MAF_NORMALISE_CHROM` keeps running per tumor: its output
is the "called sites" source (Ruling 5) and the union MAF's base, so (b) and (c) are unchanged.

`M`/`MT` are unified as today and then excluded as non-canonical (Ruling 3).

A BAM whose contigs disagree with the FASTA is a GBCMS exit with its own message; we do
not pre-flight the BAM header (that would need samtools in the container). Documented, not
worked around. *(Since Ruling 16 that exit fails only the patient, not the run. Not yet observed
with the real binary.)*

### Ruling 5 — `called` stays MAF membership, and the genotyped MAF says so in a column

After genotyping, a per-tumor MAF contains every variant of the patient, so "is this variant a row
in that tumor's MAF" — the definition `bin/per_tumor_counts.py` and `bin/presence_matrix.py` use
for `called` — would become trivially TRUE everywhere and would silently collapse every per-tumor
Option B output to the patient union. Two things prevent that:

1. `NEOEDIT_PERTUMORCOUNTS` / `NEOEDIT_PRESENCEMATRIX` keep being handed the **pre-genotyping**
   normalised per-tumor MAFs (`MAF_NORMALISE_CHROM.out.maf`), i.e. today's wiring, unchanged.
2. Positively, not just by convention: every genotyped per-sample MAF carries an explicit
   **`called`** column (`TRUE`/`FALSE`, from that tumor's membership in the union), and
   `per_tumor_counts.called_ids()` **honours a `called` column when the MAF has one**, raising on
   a value that is neither `TRUE` nor `FALSE` (never defaulting). Handing a genotyped MAF to
   either consumer by mistake then yields the same answer as the original MAF instead of an
   inflated one. This is the mis-wiring guard; the gate has a kill (plan G6 step 1).

No minimum alt-count threshold is applied to `called`: `called` means "this tumor's variant
caller called it", and nothing else. Genotype support is reported **alongside**, never folded in:

- `per_tumor_counts.tsv` gains `n_variants_genotyped_support` — union variants not called in this
  tumor whose genotyped alt count is ≥ `--min-genotyped-alt` (default **0 = column written as
  `NA`, not 0**, so "not computed" can never read as "none found"). Descriptive only; it never
  feeds `TMB`, `F_I`, `F_P`, `neoantigen_load_called` or the cBioPortal export.
- The presence matrix keeps TRUE/FALSE = called. A genotype-support matrix is **not** added now
  (open question 4).

### Ruling 6 — Splitting the genotyped multi-sample MAF back into per-sample MAFs

New `bin/split_genotyped_maf.py` + `modules/local/maf/splitgenotyped` (`MAF_SPLITGENOTYPED`), one
task per patient:

```
split_genotyped_maf.py --genotyped G.maf --union <patient>.union.maf \
    --samples <id0> <id1> ... --called <id0>=<maf0> <id1>=<maf1> ... \
    --out-dir . --metrics <patient>.genotype_metrics.tsv [--max-zero-depth-frac 0.05]
```

Outputs `<sample_id>.genotyped.maf` per tumor, in the sample order given (= rank order), plus the
metrics TSV. Each output row is the **union MAF's full annotation row** for that variant, with:

| Column | Value |
|---|---|
| `t_ref_count` | GBCMS `t_ref_count` (RD) for that sample; a 0/0 cell is written as 1 (see Ruling 15) |
| `t_alt_count` | GBCMS `t_alt_count` (AD) |
| `t_depth` | GBCMS `t_total_count` (DP). Not read by anything on this path; carried for format sanity |
| `Tumor_Sample_Barcode` | that tumor's sample id |
| `FILTER` | empty (never `TRUE`; see Ruling 8) |
| `called` | `TRUE`/`FALSE` from the union's per-tumor membership (Ruling 5) |
| `Chromosome` | renamed to bare (Ruling 4) |
| everything else | the union row, unchanged |

**Verified (G7, real `gbcms` image on the synthetic fixture):** 42 columns (39 fixed + 3 `_forward`),
S rows per variant, `Tumor_Sample_Barcode` = the `--bam` name, plain integer counts, output keys equal
to the site list's, row order irrelevant to the splitter.

Annotation must be re-attached from the union MAF because GBCMS's `--omaf` output keeps only
`Hugo_Symbol`, `Variant_Classification` and `Caller` per row (plus `Center`/`NCBI_Build` globally)
and **drops every other annotation column** — `HGVSc`, `HGVSp_Short`, `Feature`,
`Protein_position`, `Amino_acids`, `Additional_Transcripts` would all be lost.

Hard checks (raise with counts, never a plausible partial output):

1. Exactly S rows per variant key and exactly the expected sample-id set per variant; a missing or
   extra (variant, sample) cell is an error naming the counts.
2. Every union variant appears in the genotyped output and vice versa (GBCMS writes zero-coverage
   rows rather than omitting them, so a missing variant means something else went wrong).
3. Counts parse as non-negative integers; a fractional count is an error (we do not pass
   `--fragment_count`, so none should appear).
4. `Hugo_Symbol` / `Variant_Classification` of the GBCMS row agree with the union row (catches a
   silent de-duplication or a row-order assumption breaking).
5. Zero-depth cells (`t_ref_count + t_alt_count == 0`) are counted
   (`n_zero_depth_cells`, `frac_zero_depth_cells`) and **not** imputed (Ruling 8). *(Superseded in
   part by Ruling 15: such a cell is now floored to `a = 1, d = 1` in the per-sample MAFs; the
   counts and the gate below use the pre-floor values.)* The task fails
   when `frac_zero_depth_cells > --max-zero-depth-frac` (default 0.05), which is a wrong
   BAM / wrong capture kit / wrong contig set, not biology.

Metrics: `n_variants`, `n_samples`, `n_cells`, `n_zero_depth_cells`, `frac_zero_depth_cells`,
`n_called_cells`, `n_genotyped_only_cells`, `n_multiallelic_positions`, and per sample
`n_called`, `median_depth`, `n_alt_support_ge1`.

### Ruling 7 — What goes away in `CREATEINPUTMULTI`, and why the old counter had to go anyway

> **CORRECTED (2026-12-18):** reason 2 below is wrong: on the MAF path the vendored parser's
> `MafVariant` IDs are `chrom_pos_ref_alt`, so the `gene` column is not `chrom_pos` and the old
> counter did match. See "Correction to Rulings 7 and 14" after Ruling 15. The removal stands on
> reason 1.

`PHYLOWGS_CREATEINPUTMULTI` keeps its interface (`[pmeta, sample_ids, mafs, cnvs]` → `cnv_data.txt`,
`ssm_data.txt`, `sample_order.tsv`) and its container, script and (absent) `ext.args`. Removed:
the whole awk/`sort`/`comm` imputed-sites block, the `imputed` output, `PHYLOWGS_JOINT.out.imputed`
and its `log.info` line in `MULTISAMPLE_NEOEDIT`.

Two reasons, and the second matters more:

1. With genotyped inputs no sample has a missing cell, so the quantity is identically zero.
2. **The counter was already always zero.** It compares keys of the form `chr_pos_ref_alt` against
   `cut -f2` of `ssm_data.txt` — but `VariantFormatter.format_variants` writes that column
   (`gene`/`variant_name`) as `"%s_%s" % (CHROM, POS)`, i.e. `chrom_pos` only (the `ID` branch is
   dead: `parse_variants` builds `VariantId(CHROM, POS, None)`). `comm -12` therefore never
   matched a single key. A metric that cannot be non-zero is worse than none; it is removed rather
   than fixed, since Ruling 6's `genotype_metrics.tsv` reports the same thing from real counts.

The script-internal `impute_missing_total_reads` / `impute_missing_ref_reads` live in the
`phylowgs:v1.5.2-msk` container and are **not** touched; they simply stop firing (no NaN cells).
In their place the module gains a positive check on its own output: every `ssm_data.txt` row's `a`
and `d` must have exactly S comma-separated values, and the task fails otherwise.

### Ruling 8 — What the counts must look like for `create_phylowgs_inputs.py`

Verified by reading the vendored script (`MafParser._parse_maf` / `_filter`, `parse_variants`,
`VariantFormatter.format_variants`, `main`):

- The MAF path reads **only** `Chromosome`, `Variant_Type`, `Start_Position`, `FILTER`,
  `t_ref_count`, `t_alt_count`, `Reference_Allele`, `Tumor_Seq_Allele2`.
- **There is no depth filter and no VAF filter.** `a = t_ref_count`, `d = t_ref_count + t_alt_count`
  (not `t_depth`, and not GBCMS's DP). `mu_r = 1 − error_rate`, `mu_v = 0.5 − error_rate` (or
  `error_rate` on Y/M and on X when sex is male); nothing else looks at the counts.
- Rows are dropped only for `FILTER == "TRUE"`, a non-canonical contig, or (with the default
  `--regions normal_and_abnormal_cn`) lying in multiple abnormal or unlisted CN regions.
- `DEL` rows are keyed at `Start_Position − 1`; insertions use `I`/`D` allele placeholders. The
  splitter changes neither, so the key arithmetic is unchanged.

So the requirements on GBCMS counts are exactly: non-negative integers, `FILTER` not `TRUE`, a bare
canonical contig, and a sensible `d`.

> **SUPERSEDED (2026-12-18) by Ruling 15:** the next paragraph is wrong. A single `d = 0` cell makes
> `create_phylowgs_inputs.py` exit (an assert in `impute_missing_total_reads`), so zero-depth cells
> are floored to `a = 1, d = 1` by the splitter.

**Zero-depth cells are kept as `a = 0, d = 0`, not imputed.** A site with no coverage in one tumor
is genuinely uninformative there, and `d = 0` is the honest encoding of that; the old imputation
instead asserted "absent at imputed depth", which is the bias this change removes. The 5% guard of
Ruling 6 catches the pathological case. **UNVERIFIED**: that PhyloWGS's sampler tolerates a `d = 0`
cell (the binomial term is degenerate but should contribute nothing; no division by `d` was found
in the parser, the sampler was not read). Plan task G7 step 3 verifies it on a real container run
with a deliberately zero-coverage cell, and the fallback if it does not — a `--min-depth` floor
that raises `d` to 1 with `a = 1` and counts the affected cells — is specified there.

### Ruling 9 — Peptides and `generate_input` keep the union annotation MAF (one row per variant)

John's question was whether `generate_input` should be fed the per-sample genotyped MAF. **No.**

- `generate_input.py` never reads `t_ref_count`, `t_alt_count`, `t_depth` or
  `Tumor_Sample_Barcode` (grepped, recorded in `notes/2026-12-15-generate-input-multisample-design.md`
  §1.1): the only MAF columns it touches are `Variant_Type`, `Variant_Classification`,
  `Chromosome`, `Start_Position`, `Reference_Allele`, `Tumor_Seq_Allele2`, `Hugo_Symbol`,
  `Feature`. A genotyped MAF would therefore be *annotation-identical* to the union MAF by
  construction — the swap buys nothing.
- It would cost the two name-based guards: `MULTISAMPLE_NEOEDIT.checkViewInputs` asserts each
  view's MAF is `<patient>.union.maf`, which is what makes "every view sees the same clone
  content" checkable by name rather than by a later metric.
- One row per variant is also what `GENERATE_MUTATED_PEPTIDES` needs; since the union MAF is
  already one row per variant, **no dedupe step is needed anywhere** (the S-row form exists only
  between GBCMS and the splitter).

So: union annotation MAF → peptides, netMHC, `generate_input` (all per patient, unchanged);
per-sample genotyped MAFs → `create_phylowgs_inputs.py` only.

### Ruling 10 — A local multi-BAM GBCMS module; upstream PR later

`modules/msk/gbcms` takes **one** BAM (`--bam ${meta.sample}:${bam}`), and `modules/msk/**` is not
edited in this repo (project rule). `modules/msk/genotypevariants/all` wraps GBCMS through
`genotype_variants small_variants all`, which is built around DMP duplex/simplex BAM layouts and
per-sample invocation — the wrong shape for "S BAMs, one variant list, one output".

New `modules/local/gbcms/multibam` (process `GBCMS_MULTI`), container
`ghcr.io/msk-access/gbcms:1.2.5` (the same tag as the msk module):

```groovy
input:
tuple val(pmeta), val(sample_ids), path(bams, stageAs: 'bam?/*'), path(bais, stageAs: 'bam?/*'), path(sites_maf)
path fasta
path fai
output:
tuple val(pmeta), path("${pmeta.id}.genotyped.maf"), emit: maf
path "versions.yml", emit: versions
```

Script: `GetBaseCountsMultiSample --fasta ${fasta} --maf ${sites_maf} --omaf --output ${pmeta.id}.genotyped.maf ${bam_args} ${args}`
where `bam_args` is one `--bam <id>:<path>` per element of the **same rank-sorted stream** the
union MAF and the joint input use (the interface contract of `PHYLOWGS_CREATEINPUTMULTI`, copied
verbatim into this module's header). The module errors before running when the three lists differ
in length, when a sample id is repeated (GBCMS exits on a duplicate sample name), or when an id
contains `:` or whitespace (GBCMS splits `--bam` on `:` and requires exactly two pieces).
`--omaf` is in the script, not `ext.args`: the output format is a contract with the splitter, not
a tunable. Quality knobs stay in `ext.args` so they are part of the task hash.

An upstream PR adding a repeated-`--bam` variant to `mskcc-omics-workflows/modules` is the right
end state (route: the `contributing-msk-workflows` skill) but is **out of scope for this branch**;
the local module is written so it can be moved with only its include path changing.

### Ruling 11 — Samplesheet: `bam` and `bai`, patient-level only

`assets/schema_input_multisample.json` gains two required columns; `assets/schema_input.json`
(sample-level) is untouched, so a sample-level run cannot be asked for BAMs it does not need.

| Column | Schema |
|---|---|
| `bam` | `format: file-path`, `exists: true`, `pattern: ^\S+\.bam$` |
| `bai` | `format: file-path`, `exists: true`, `pattern: ^\S+\.(bai\|bam\.bai)$` |

GBCMS looks for `X.bai` first, then `X.bam.bai`, so both spellings are accepted and the file is
staged next to the BAM. The pipeline-level channel map in
`subworkflows/local/utils_nfcore_neoqual-nf_pipeline/main.nf` becomes mode-aware (6 elements with
`--multisample`, 4 without), and `MULTISAMPLE_INPUT` emits
`tumors: [meta, maf, facets, hla, bam, bai]`.

`make_samplesheet.py --multisample` (repo `neoantigen_reporun`, branch
`feat/multisample-samplesheet`) gains `--bam-root` / `--bam-glob`, writes the two columns, and
**skips and counts** rows with no BAM or no index (`no_bam`, `no_bai`) in the existing
skip-counter style; with `--multisample` and no BAM resolvable for any row it exits non-zero
rather than writing a sheet the pipeline will reject. The exact TEMPO BAM layout is open
question 1.

*As built (G4, G8; supersedes the two paragraphs above where they differ):* the pipeline also
requires the index to be named for its own BAM (`<bam>.bai` or `<bam stem>.bai`; run-level error
otherwise). `make_samplesheet.py` takes `--bams-dir` with the fixed TEMPO cohort layout
`{bams_dir}/{sample}/{sample}.bam` + `{sample}.bam.bai` (not `--bam-root` / `--bam-glob`), and a
tumor with no BAM or no usable index **fails the sheet build** with counts (`no_bam`, `no_bai`,
`whitespace`) instead of dropping rows; `--no-check-bams` skips the filesystem checks off-cluster.
Not yet run against the real BAM directory.

*(Fix wave 4, re-review m1: in `assets/schema_input_multisample.json` both `sample` and `patient` must
match `^[A-Za-z0-9][A-Za-z0-9._-]*$` (was `^\S+$`). Ids reach file names and command lines; an id
starting with `-` would reach argparse as an option. Every committed fixture sheet conforms. The
sample-level `assets/schema_input.json` is unchanged. Command lines still single-quote ids as
defence in depth, now also in `NEOEDIT_PRESENCEMATRIX`, `NEOEDIT_VIEWMETRICS` and
`NEOEDIT_PERTUMORCOUNTS --genotyped-maf`. Tests: `sample_id_starting_with_dash_rejected`,
`patient_id_with_space_rejected`.)*

### Ruling 12 — Resources: one GBCMS job per patient

`label 'process_medium'` plus, in `conf/modules.config`:

```groovy
withName: '.*MULTISAMPLE_NEOEDIT:GBCMS_MULTI' {
    cpus   = 4
    memory = { 12.GB * task.attempt }
    time   = { 4.h * task.attempt }
    ext.args = { "--thread ${task.cpus} --maq 20 --baq 0 --filter_duplicate 1" }
    publishDir = [ path: { "${params.outdir}/${pmeta.id}/genotyped" }, ... ]
}
```

*(As built since Ruling 17: `--baq ${params.gbcms_min_base_quality}`, default 15, not `--baq 0`.)*

Sizing rationale (from the source; runtime is **UNVERIFIED**): GBCMS loads the entire reference
FASTA into a `std::map<string,string>` (~3.1 GB for GRCh37 plus any decoys), and each thread holds
the alignments of its current ≤10 kb / ≤10 000-variant block, so 12 GB is the reference plus
headroom. `--thread` parallelises blocks **within** one BAM; BAMs are processed sequentially, so
wall time scales with S, not with threads, and more than ~4–8 threads gains little. WES with
S ≤ 4 and ≤ ~5 000 sites is expected to be minutes per BAM plus a ~1-minute FASTA load; 4 h at
attempt 1 is ~10x headroom. Defaults kept deliberately: MAPQ ≥ 20, BAQ 0 *(superseded by Ruling 17:
`--baq ${params.gbcms_min_base_quality}`, default 15)*, duplicates filtered,
improper pairs **not** filtered, positive-strand counts on (free), fragment counts **off** (they
can be fractional, and nothing reads them).

New params (`nextflow.config` + `nextflow_schema.json`): `gbcms_fasta` (uncompressed, indexed
reference FASTA matching the BAMs) and `gbcms_fasta_fai`. `params.reference_fasta` cannot be
reused: it is a **bgzipped** Ensembl FASTA (`conf/prod.config`, `conf/juno.config`) and GBCMS reads
plain text. Also `gbcms_max_zero_depth_frac` (default 0.05) and `multisample_min_genotyped_alt`
(default 0 = off), and `gbcms_min_base_quality` (default 15, Ruling 17).

### Ruling 13 — Tests: tiny synthetic BAMs, a fake GBCMS, and one real container run on Iris

- **Tiny BAMs.** `samtools 1.x` and `pysam 0.23.3` are both available locally, so
  `tests/fixtures/multisample/make_bam_fixture.py` (deterministic, seed 0) writes a ~2 kb synthetic
  reference (`ref.fa` + `.fai`, contigs `1` and `2`) and one small coordinate-sorted BAM + index per
  fixture tumor, covering the fixture MAFs' positions with hand-set ref/alt reads, including: a
  variant called in `s1` only, one with **zero coverage** in `s2`, one indel, and one
  multi-allelic position. All synthetic; no patient data, no ID-shaped names.
- **Fake GBCMS.** `tests/fixtures/multisample/fake_gbcms.py` (same pattern as
  `tests/fixtures/netmhc/fake_netmhcpan.py`) emits a valid `--omaf` table (39 fixed columns +
  the three `_forward` columns, S rows per variant, `Tumor_Sample_Barcode` = the `--bam` sample
  name) so the module, the splitter and the wiring are testable without the amd64 container.
- **Real container.** `ghcr.io/msk-access/gbcms:1.2.5` is amd64-only; amd64 images segfault under
  qemu on this Mac (recorded for `neoantigen-utils-base:1.6.1`), so **no local docker run is
  attempted**. Iris has singularity; the image is **not** in
  `<sif_cache>` (the pilot's singularity image cache) (only other images are) and must be pulled
  there first. One real run on the synthetic fixture (plan G7) is the gate for the zero-depth
  question of Ruling 8 *(resolved since by Ruling 15)* and for the `--omaf` column assumptions of
  Ruling 6.
- ~~**UNVERIFIED**: that `ghcr.io/msk-access/gbcms:1.2.5` was built from tag `v1.2.5` (the repo has
  no Dockerfile). G7 step 1 records `GetBaseCountsMultiSample --help`'s version string from the
  pulled image.~~ **SETTLED (G7, 2026-12-18): it was not.** The binary reports
  `GetBaseCountsMultiSample 1.2.4`; the image (created 2021-05-26) predates the 1.2.5 source. The
  v1.2.4 → v1.2.5 diff is judged harmless here (`notes/2026-12-17-gbcms-container-evidence.md` §1).
  **Open, John decides:** accept the image as "1.2.4 behaviour" (record 1.2.4 in the module and
  `versions.yml` expectations) or build and pin an image from tag `v1.2.5`.

### Ruling 14 — Multi-allelic positions stay a counted, known defect

> **CORRECTED (2026-12-18):** on the MAF path the vendored parser's `MafVariant` IDs are
> `chrom_pos_ref_alt`, not `(CHROM, POS)`, so the multi-allelic `(chrom, pos)` collapse described
> below does not occur for MAF input at the `create_phylowgs_inputs.py` layer. See "Correction to
> Rulings 7 and 14" after Ruling 15 for the two points that remain unchecked.

`create_phylowgs_inputs.py` keys variants on `(CHROM, POS)` only (`VariantId(..., ID=None)`), so two
union rows at one position with different alternate alleles collapse into **one** ssm, with the
later row's counts winning per sample. This is pre-existing and also affects the single-sample
path. It is not fixed here, but it gets better and visible: because every per-sample genotyped MAF
now holds the same rows in the same order, the collapse is at least identical across samples
(previously each tumor's own MAF could resolve it differently). `n_multiallelic_positions` is
counted in both `union_metrics.tsv` and `genotype_metrics.tsv` and logged per patient. Reported to
John as a separate pre-existing defect (open question 5).

### Ruling 15 — Zero-depth cells are floored to `a = 1, d = 1` (2026-12-18, supersedes Ruling 8's zero-cell clause)

Verified (task G5) by running `create_phylowgs_inputs.py` from `phylowgs:v1.5.2-msk` (docker,
amd64 emulation) on fixture `s1.maf` plus a copy of it with one row's counts set to `0/0`: exit 1,
`AssertionError` at line 1379, `impute_missing_total_reads`:
`assert np.sum(total_reads <= 0) == np.sum(np.isnan(total_reads)) == 0`. The function runs on
every call, so the parser rejects any `d = 0` cell before the sampler is reached. The same input
with that cell set to `1/0` exits 0, and the ssm row carries `a = 1`, `d = 1` for that sample.

Therefore `split_genotyped_maf.py` writes a cell with `t_ref + t_alt == 0` as `t_ref_count = 1`,
`t_alt_count = 0` in the per-sample (PhyloWGS-bound) MAFs only. The rest of the cell is handled
as follows:
- `t_depth` keeps GBCMS's DP.
- The union annotation MAF is untouched.
- Every metric uses the pre-floor counts, including `n_zero_depth_cells`,
  `frac_zero_depth_cells`, the `--max-zero-depth-frac` gate and `median_depth`.
- The floored cells are counted per sample as `n_zero_depth_floored`, the last row of
  `genotype_metrics.tsv`.

The bias is tiny: one reference read against the tens to hundreds at an informative site, and it
points toward "absent", which is what a site with no coverage reads as anyway. `called` still
records whether the tumor itself called the variant.

### Ruling 16 — A genotyping failure fails only that patient (2026-12-18, John; resolves open question 3)

Supersedes §5 risk 1's run-level GBCMS failure. A patient whose `GBCMS_MULTI` task still fails after
its retries (non-zero exit, including GBCMS's own exits on a missing contig or unreadable BAM, and
the module's output gate: no data rows, or a `Tumor_Sample_Barcode` count other than S), or whose
`MAF_SPLITGENOTYPED` task fails (one-sided variants, unexpected barcode, the zero-depth fraction
gate, any other script check), is **excluded** from the joint fit, peptides/netMHC, the views and
every per-tumor/per-patient output. Every other patient completes. The failed patient is listed in
`multisample_failed_patients.tsv` (`check` = the stage, `reason` = a short reason) and gets
`<outdir>/<patient>/genotyping_FAILED.tsv` with the same row. The run then exits non-zero through
`MULTISAMPLE_FAILED_PATIENTS`, after every other patient's outputs exist, including when the
failing patient is the only one or when every patient fails.

Mechanism (least invasive in Nextflow ≥ 25.10): in `conf/modules.config`, the multisample-only
selector `.*MULTISAMPLE_NEOEDIT:(GBCMS_MULTI|MAF_SPLITGENOTYPED)` sets
`errorStrategy = { exit status retried by the base config && task.attempt <= task.maxRetries ? 'retry' : 'ignore' }`.
An ignored task emits nothing, so `MULTISAMPLE_NEOEDIT` gates everything after the split on the
patients whose split produced output (`ch_split_ok`; peptides/netMHC now start after the split, in
parallel with the joint fit) and `genotypingFailures()` names the failed patients by the stage that
left no output, once both processes are done. The task's exit status and work dir are not
available to the workflow, so the reason points at Nextflow's own `Error is ignored` line for
`<process> (<patient>)` in `.nextflow.log` (the console error block also names the work dir).

Still run-level (hard configuration errors, not patient failures): the Groovy input checks in the
modules' script blocks (GBCMS index pairing, list lengths, repeated or malformed sample ids; the
splitter's id checks). Nextflow terminates the run on these whatever the errorStrategy says;
nf-test `gbcms_index_pairing_error_stays_run_level` pins it. Sample-level mode is untouched (the
selector names `MULTISAMPLE_NEOEDIT`).

On a failed patient's directory: the union MAF, its metrics and the GBCMS site list (made before
GBCMS) are published, and for a splitter failure also the GBCMS table; nothing downstream is.
`multisample_failed_patients.tsv` is authoritative; a stale `genotyping_FAILED.tsv` survives a
fixed re-run into the same outdir.

### Ruling 17 — Base-quality parity with the sample-level counts (2026-12-18)

The sample-level pipeline's per-tumor counts come from bam-readcount with `-b 15` (minimum base
quality 15); GBCMS_MULTI ran with `--baq 0`, so the two count sources used different read sets.

Semantics, read from GetBaseCountsMultiSample v1.2.4's source (`GetBaseCountsMultiSample.cpp`, tag
`v1.2.4` on GitHub msk-access; the pilot image's binary reports 1.2.4) and its `--help` in the pilot
image (`--baq <int> Base quality threshold, Default 0`):
- `--baq` is the minimum Phred base quality at the variant position: after parsing,
  `base_quality_threshold += 33`, and a read is counted at a site only when
  `Qualities[pos] >= base_quality_threshold` (the SNV, DNP and indel counting paths). A read whose
  alignment has a deletion over the site is counted without the base-quality check.
- `--maq` drops the whole read when `MapQuality < maq` (default 20), next to the duplicate /
  improper-pair / QC / non-primary filters.

So `--baq 15` matches bam-readcount `-b 15` (count bases with quality ≥ 15). New param
`gbcms_min_base_quality` (integer ≥ 0, default 15; `nextflow_schema.json` and
`validateInputParameters`), passed as `--baq` in `conf/modules.config`. `--maq 20` and
`--filter_duplicate 1` stay fixed. Not verified: that the old pipeline's mapping-quality setting
was 20 too (only `-b 15` is recorded here).

### Ruling 18 — A failed view check fails only that patient (2026-12-18; consistent with Rulings 16 and the HLA gate)

John's policy is "fail only the patient" for HLA and GBCMS; the dropped-SSM check follows it. With
`multisample_fail_on_drop` true, a view whose `view_ssm_metrics.py --fail-on-drop` exits non-zero
(a joint SSM dropped by `generate_input`, for example at a multi-allelic position) — or any other
error of that script — excludes **its patient**: no NeoantigenEditing, per-tumor tables, per-tumor
JSONs or presence matrix for that patient. Every other patient completes. The patient is listed in
`multisample_failed_patients.tsv` with `check` = `view_metrics` and a reason naming how many of its
views failed and which; `<outdir>/<patient>/ssm_drop_FAILED.tsv` holds the same row. The run then
exits non-zero through `MULTISAMPLE_FAILED_PATIENTS`, also when every patient fails.

Mechanism, as Ruling 16 but without retries (the check is deterministic): `NEOEDIT_VIEWMETRICS`
gets `errorStrategy 'ignore'` (multisample-only selector). *(Amended 2026-12-18, fix wave 3: a
cluster/infra exit status — the base config's retry set, 130-145 incl. 137/140/143, 104, 175-177 —
is retried up to `maxRetries` first, so a preemption or OOM kill of a deterministic check no longer
drops the patient; any other exit status is final at once. Same closure for `PATIENT_UNION_MAF` and
`NEOEDIT_PERTUMORCOUNTS` (Ruling 19); pinned by `union_infra_kill_is_retried_then_patient_fails`.
A deterministic script that happened to exit with one of those codes would be retried once for
nothing: python exits 1 or 2 here.)* `MULTISAMPLE_NEOEDIT` releases a
patient to `NEOANTIGEN_EDITING` only once every one of its views (`n_samples` x engines) has
metrics (`groupTuple` on a `groupKey` of that size), and `viewMetricsFailures()` lists every
patient with a view that has no metrics. The per-view counts (`n_ssm_joint`, `n_ssm_dropped`, ...)
are printed by the script to the failed task's `.command.err`; the reason points there.
Consequences: NeoantigenEditing of a patient now waits for all of that patient's views (both
engines with `phylowgs_engine both`); peptides/netMHC TSVs, the joint fit and the passed views'
`ssm_metrics.tsv` of a failed patient are still published, and its passed views stay in
`multisample_view_metrics.tsv`. With `multisample_fail_on_drop` false the check never fails on a
drop, so only a script error can fail a patient here.

### Ruling 19 — A union-MAF or per-tumor-count failure fails only that patient (2026-12-18, fix wave 3; John's policy, consistent with Rulings 16 and 18)

Final review 2 (I1): the two stages that read real 233-column TEMPO MAFs were still run-level
(`errorStrategy finish`). One patient's annotation conflict (tumors re-annotated in different
Genome Nexus batches), duplicate key, contig/position/reference-allele check (Ruling 21) in
`PATIENT_UNION_MAF`, or any `per_tumor_counts.py` check in `NEOEDIT_PERTUMORCOUNTS` (after the
multi-day joint fit), stopped new submissions for every patient and left no failed-patients
table. Now each fails **that patient only**:

- `conf/modules.config`: multisample-only selector
  `.*MULTISAMPLE_NEOEDIT:(PATIENT_UNION_MAF|NEOEDIT_PERTUMORCOUNTS)` sets `errorStrategy 'ignore'`
  (deterministic data checks: a data failure is final at once; an infra exit status is retried
  first, see the note under Ruling 18).
- Union: `MULTISAMPLE_NEOEDIT` gates `GBCMS_MULTI`'s input on the patients with union outputs
  (`ch_union_ok_ids`, `.combine(by: 0)` before the strict `failOnMismatch` join); every later
  stage was already gated on GBCMS/split output. `unionFailures()` lists each patient handed to
  the union that left no output: `check` = `union_maf`, report
  `<outdir>/<patient>/union_FAILED.tsv`. The reason names the gates and points at the task's
  `.command.err` (the script prints counts and first examples there) and the `Error is ignored`
  line in `.nextflow.log`. A failed patient publishes only its HLA marker/metrics and the report.
- Per-tumor counts: a patient's presence matrix, its rows of `neoedit_per_tumor_counts.tsv` and
  the subworkflow's per-tumor emits are released only once every one of its views (`n_samples` x
  engines, the same count as Ruling 18) has counts (`groupKey` + `groupTuple(remainder: true)`).
  `perTumorCountsFailures()` lists patients with a view without counts: `check` =
  `per_tumor_counts`, report `<outdir>/<patient>/per_tumor_counts_FAILED.tsv`, reason naming the
  failed views. Still published for that patient: everything up to NeoantigenEditing and the
  passed views' per-tumor files under `<patient>/<tumor>/` (publishing happens per task); they are
  NOT in the run-level per-tumor table and there is no presence matrix.
- Both join `failedPatientsTable` and `ch_terminal_done`, so `MULTISAMPLE_FAILED_PATIENTS` exits
  non-zero after every other patient finished, also when every patient fails (an empty downstream
  is fine: every `collect` feeding the gate is guarded).
- *(Fix wave 4, re-review m3.)* When every patient handed to the union failed there,
  `allFailedAtUnion()` triggers one `log.error` naming the likely run-wide cause (gbcms_fasta /
  `.fai` build vs the MAFs, annotation source), as `allGenotypingFailedAtGbcms` does for GBCMS.
  Asserted present in `all_patients_fail_union`, absent in `union_fails_only_that_patient`.
- Still run-level: the Groovy list-length/tumor-id checks in both modules' script blocks
  (Nextflow terminates the run on those whatever the errorStrategy says), and the startup checks of
  Ruling 21. Sample-level mode is untouched (selectors anchored on `MULTISAMPLE_NEOEDIT:`).

Tests: subworkflow nf-tests `union_fails_only_that_patient`,
`per_tumor_counts_fails_only_that_patient`, `all_patients_fail_union_or_per_tumor_counts`,
`all_patients_fail_union` (test-only switches `fail_union_patients` / `fail_pertumor_views` in
`tests/config/genotyping_fail.config`), and six function tests of `unionFailures` /
`perTumorCountsFailures`. Kill: with the selector back to `finish`, the four subworkflow tests fail.

*(Fix wave 3, item 4, alongside: patient ids — and the per-tumor step's tumor id, view prefix and
`<tumor>=<maf>` specs — are single-quoted shell words in the `PATIENT_UNION_MAF`, `GBCMS_MULTI`,
`MAF_SPLITGENOTYPED` and `NEOEDIT_PERTUMORCOUNTS` command lines, as sample ids already were;
`per_tumor_counts.py` reads a variant id's contig as everything left of the last three `_` fields,
so an hg38-style `chr1_KI270706v1_random` contig is non-canonical, not chromosome 1.)*

### Ruling 20 — An empty `Hugo_Symbol` is a site-list placeholder, not an error (2026-12-18, fix wave 3)

Real somatic MAFs carry intergenic and some non-coding rows with an empty `Hugo_Symbol`,
and `MafParser` deliberately fits on all variants, so Ruling 3's "non-empty on every row" turned a
routine row into a failed task. The constraint is GBCMS's (it exits on an empty value), so it is
met in the **site list only**:

- `write_gbcms_sites` writes an empty (or literal `""`) `Hugo_Symbol` as `Unknown` in
  `<patient>.gbcms_sites.maf`. GBCMS never uses the gene name for counting.
- The union MAF keeps the real (empty) value; peptides, netMHC and `generate_input` read that.
- The substituted rows are counted as `n_empty_hugo` in `union_metrics.tsv` (0 when none). Only
  rows on canonical contigs are in the site list, so only those are counted.
- *(Fix wave 4, re-review I1.)* GBCMS `--omaf` echoes the site list's `Hugo_Symbol`, so
  `split_genotyped_maf.py`'s agreement check compares an empty union value through the same
  placeholder (`_clean(union) or GBCMS_PLACEHOLDER[c]`). Without that the patient failed at
  `MAF_SPLITGENOTYPED` after GBCMS had run. Only an EMPTY union value maps; a named gene against
  an echoed `Unknown` is still a disagreement. The per-sample MAFs carry the union's empty value.
  Test: `tests/python/test_union_split_chain.py` (real `union_maf` + fake GBCMS + real splitter).

Stays a **hard error**: an empty `Variant_Classification` (every annotator fills it; empty means an
unannotated row, which peptide generation could not handle either); the 14 required columns
(absent column); empty key cells (`Chromosome`, positions, alleles — see Ruling 21's position
check); annotation conflicts and duplicate keys (unchanged). Tests: pytest
`test_sites_empty_hugo_symbol_placeholder_counted_union_untouched`,
`test_cli_empty_hugo_symbol_passes_and_union_maf_keeps_empty`,
`test_sites_no_empty_hugo_counts_zero`; kills recorded in task-GP-report.md (fix wave 3).

### Ruling 21 — Reference build and coordinate checks (2026-12-18, fix wave 3)

Before this ruling only contig **names** were compared with the GBCMS `.fai`: MAFs called on
GRCh38 against a GRCh37 FASTA (both with bare `1..22, X, Y`) passed every check and GBCMS would
count at the wrong coordinates, returning plausible integers (final review 2, I3; probe: a site
at `1:999999` against a 1000 bp contig was accepted). Three checks, all cheap and all without
samtools:

1. **Positions inside the contig** (`union_maf.py _check_positions`, every site-list row):
   `Start_Position` and `End_Position` must be positive integers no larger than the contig's
   `.fai` length. Otherwise the patient's union task fails with the number of sites outside their
   contig, the number with a non-integer position (for example `200.0` from a pandas round-trip,
   final review 2 m2, now caught here), and the first example.
2. **Reference-allele spot check** (`ref_allele_check`, with `--fasta`): up to 200 SNP sites
   (`Variant_Type` `SNP`, reference `A/C/G/T`), spread evenly over the site list
   (`site[i * n // 200]`), have their `Reference_Allele` compared with the FASTA base, read in
   pure python by seeking to `offset + (pos-1) // linebases * linewidth + (pos-1) % linebases`
   from the `.fai`. A mismatch fraction above `multisample_max_ref_mismatch_frac` (new param,
   default 0.02; `nextflow_schema.json` and `validateInputParameters`, `[0, 1]`, a missing value
   is an error) fails the patient with the fraction and the first five examples. A wrong build
   reads as ~75% mismatches; a correct one as ~0. Before reading, the `.fai` must fit the file
   (every contig's last base inside it). A gzip FASTA is not read: `ref_check =
   skipped_not_plain_text` with a warning (GBCMS needs plain text anyway; the startup check below
   rejects the usual case). Metrics: `n_ref_checked`, `n_ref_mismatch`, `frac_ref_mismatch`
   (`NA` when nothing was checked), `ref_check` (`checked`, `no_snv_sites`, `skipped_no_fasta`,
   `skipped_not_plain_text`). The pipeline always passes the FASTA (`PATIENT_UNION_MAF` gained a
   `fasta` input); `skipped_no_fasta` is reachable only from a module test or a manual run.
3. **Startup** (`validateInputParameters` → `gbcmsReferenceError`, `--multisample` only): a
   `gbcms_fasta` whose name ends in `.gz` / `.bgz` (the single most likely first-run mistake:
   passing `params.reference_fasta`), a missing file, an empty `.fai`, a malformed `.fai` line
   (fewer than 5 columns, non-integer or negative, a contig length < 1 — fix wave 4 m4 —,
   `linewidth <= linebases`), or a `.fai` contig whose last
   base lies past the end of the FASTA (a `.fai` of another file) stops the run before any task.

Checks 1 and 2 fail the **patient** (Ruling 19: they run inside `PATIENT_UNION_MAF`); check 3 stays run-level (it is a configuration error, the same for every
patient). Not checked: a `.fai` that fits but belongs to another FASTA of the same size, and BAMs
aligned to another build than the FASTA (GBCMS's own exit, Ruling 4). Tests: pytest (fixture
`ref.fa` / `ref.fa.fai`, 2 kb, plus corrupted copies), union module nf-tests
`emits_gbcms_sites` (all SNP sites checked against `ref.fa`), `sites_past_contig_end_fail`,
`ref_allele_mismatch_fails`, pipeline nf-tests for the param (schema, `validateInputParameters`,
missing value) and the three startup rejections; kills in task-GP-report.md (fix wave 3).

### Correction to Rulings 7 and 14 (2026-12-18, task G5)

On the MAF path, `ssm_data.txt`'s `gene` column is `chrom_pos_ref_alt` with `-` written as `I`/`D`
(for example `1_8425918_C_T`), not `chrom_pos`. The reason is that `MafVariant.__init__` sets
`self.ID = generate_id()`, so the `ID` branch of `parse_variants` / `format_variants` is live.
This has two consequences:
- **Ruling 7's second reason is wrong.** The removed `comm -12` counter did match; the old module
  test asserted 23 imputed sites. The removal still stands on reason 1: with genotyped inputs no
  cell is missing, so the count is identically zero.
- **Ruling 14's premise ("keyed on `(CHROM, POS)` only") does not hold for MAF input.** Two
  alternate alleles at one position have distinct ids. This has not been re-checked end to end
  (whether the sampler or `write_results` treats them as separate ssms). Flagged for John
  (open question 5). *(G7: a short multievolve on the fixture ran with both ssms and finite LLH;
  write_results and the downstream match were not checked.)*

Reviewed against the vendored parser
(`modules/msk/phylowgs/createinput/resources/usr/bin/create_phylowgs_inputs.py`): `parse_variants`
builds `VariantId(CHROM, POS, ID)` from the `MafVariant` ID and deduplicates on the full 3-tuple,
and `format_variants` writes `variant.ID`. So for MAF input the multi-allelic `(chrom, pos)`
collapse **does not occur** at this layer: two alleles at one position are two ssm rows. Two
points are **still unchecked**:
- whether `generate_input` / NeoantigenEditing match PhyloWGS ssms to MAF rows on `chrom_pos` only
  (which would conflate the two ssms again downstream; `generate_input.py` lives in its container,
  not in this repo);
- ~~whether real GBCMS writes a separate row per allele for two alleles at one position (the fake
  does; G7 checks the real binary).~~ **SETTLED (G7):** it does; the two alleles at fixture site
  2:500 came out as separate GBCMS rows and two ssm rows (`2_500_A_G`, `2_500_A_C`).

## 4. Flow after this amendment (patient-level mode)

```
per tumor:   MAF_NORMALISE_CHROM (bare chrom)            -> "called sites" source
per patient: HLA_CHECK (gates everything)
             PATIENT_UNION_MAF  -> <patient>.union.maf      (annotation, 1 row/variant)
                                -> <patient>.gbcms_sites.maf (FASTA-style contigs)
                                -> union_metrics.tsv
             GBCMS_MULTI (S BAMs, one site list)          -> <patient>.genotyped.maf (S rows/variant)
             MAF_SPLITGENOTYPED                           -> <sample>.genotyped.maf x S, genotype_metrics.tsv
             MULTISAMPLE_PEPTIDES on the union MAF        (peptides + netMHC once per patient,
                                                           after a successful split, Ruling 16)
per patient: PHYLOWGS_CREATEINPUTMULTI(<sample>.genotyped.maf x S, cnvs x S)
             PHYLOWGS_MULTIEVOLVE(GO) + WRITERESULTS(GO)
fan out:     PHYLOWGS_SELECTVIEW -> NEOANTIGENUTILS_NEOANTIGENINPUT (union MAF + union netMHC)
             NEOEDIT_VIEWMETRICS (fail-on-drop) ; NEOANTIGEN_EDITING
per tumor:   CONVERTANNOTJSON -> NEOEDIT_PERTUMORCOUNTS (called = original per-tumor MAF)
per patient: NEOEDIT_PRESENCEMATRIX ; MULTISAMPLE_FAILED_PATIENTS
```

Terminal outputs that the failed-patient gate waits on become: the presence matrices, the
per-tumor counts table, `multisample_view_metrics.tsv` and the restored netMHC TSVs (the step-4
and pairs tables are gone).

## 5. Risks added or changed by this amendment

1. ~~**GBCMS exits the whole run** on a contig missing from a BAM, a duplicate sample name, or a
   non-existent BAM path.~~ **SUPERSEDED by Ruling 16 (2026-12-18):** a GBCMS or splitter failure
   now fails only that patient; a duplicate or malformed sample name is caught by the module's
   Groovy pre-check and stays a run-level configuration error.
2. **Malformed MAF rows are undefined behaviour in GBCMS** (no field-count check, `split()` drops a
   trailing empty field, CRLF leaves `\r`). Mitigated by Ruling 3's writer, which controls every
   byte of the site MAF.
3. ~~**`d = 0` cells** (Ruling 8) — UNVERIFIED against the sampler; G7 gates it.~~ **RESOLVED by
   Ruling 15:** the parser rejects `d = 0` before the sampler (verified in the container), so such
   cells are floored to `a = 1, d = 1`; G7 no longer gates it.
4. **Image provenance** for `gbcms:1.2.5` — ~~UNVERIFIED (Ruling 13).~~ **SETTLED by G7:** the binary is
   1.2.4; which image to pin is John's decision (Ruling 13).
5. **Runtime and memory** for GBCMS on real WES BAMs — UNVERIFIED (Ruling 12); the pilot measures
   it. (G7's fixture run measured container start-up only: GBCMS 0.2 s, ~50 MB.)
6. **Wall-clock cost per patient** grows by one sequential pass over S BAMs before PhyloWGS can
   start. Small next to a 168 h joint fit, but it is on the critical path, and `-resume` reruns it
   whenever the site list changes.
7. **Multi-allelic collapse** (Ruling 14) — pre-existing, now counted. *(Corrected: does not occur
   at the parser layer for MAF input; two downstream points unchecked, see the correction after
   Ruling 15.)*
8. **The pilot's engine comparison loses its sharpest numbers** (Σ, `delta_ll`): Go vs Python can
   now only be compared on trees, clone structure and per-tumor counts (base spec §8 criterion 3
   is void).

## 6. Open questions only John can answer

See the plan's final section; they are: the TEMPO BAM path layout (**answered: `{bams_dir}/{sample}/
{sample}.bam` + `.bam.bai`, built in G8, see Ruling 11**), the uncompressed indexed
reference FASTA to use on Iris (**a bare-contig GRCh37 FASTA on Iris is documented as an example
in `README-multisample.md`; no default is set**), whether a GBCMS failure should fail one patient or the run
(**answered 2026-12-18: one patient, Ruling 16**), whether
a genotype-support presence matrix is wanted, and whether the multi-allelic collapse should be
fixed (in both modes) or left counted (**reframed by the correction to Rulings 7 and 14:** the
collapse does not occur at the parser for MAF input; the downstream `chrom_pos` match is unchecked).
Added by G7: **which GBCMS image to pin** (the 1.2.4 binary in the `1.2.5` tag, or a rebuild from
`v1.2.5`; Ruling 13).
