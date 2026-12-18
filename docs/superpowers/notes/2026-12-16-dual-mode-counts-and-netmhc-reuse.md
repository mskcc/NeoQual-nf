# Dual-mode pipeline: per-tumor counts, netMHCpan reuse/parallelisation, and the mode contract

> **Status (2026-12-18):** historical evidence. NeoantigenEditing steps 3-4 (`NEOEDIT_PAIR`, `bin/neoedit_pair.py`, `*.step4.json`, `neoedit_step4.tsv`, `neoedit_pairs.tsv`, `*.step3_clones.tsv`, `tilde_x`) and the imputed-sites counter were removed by `docs/superpowers/specs/2026-12-17-gbcms-genotyped-maf-amendment.md` (Rulings 1, 2, 7); references to them below describe the code as it was when this note was written. The dropped-SSM metric now lives in `multisample_view_metrics.tsv`; absent variants are genotyped, not imputed.

Date: 2026-12-16. Branch `feat/multisample-neoedit`. **Evaluation + design only**: no production
code changed, nothing in `neoantigen-utils` touched, nothing run on Iris.

Answers three questions raised by John against the union-MAF design:
Q1 per-tumor neoantigen counts, Q2 netMHCpan reuse and parallelisation, Q3 the dual-mode
contract. Supersedes the follow-up task list in
`2026-12-15-generate-input-multisample-design.md` §4 (U1–U8 → V1–V12, §4 below).

Companion notes: `2026-12-15-generate-input-multisample-design.md` (the union-MAF design),
`2026-12-15-dropped-ssm-and-effective-n.md` (what dropping costs),
`2026-12-15-go-write-results-s2.md`. Spec: `docs/superpowers/specs/2026-12-15-multisample-neoedit-design.md`.

Code read at: `generate_input.py` / `convertannotjson.py` / `format_netmhcpan_output.py` /
`generate_mut_fasta.py` from tag `1.6.1` of `neoantigen-utils` (the version pinned in
`modules/msk/neoantigenutils/neoantigeninput/main.nf`); `compute_fitness.py` and
`predictions_clones.py` / `predictions_aggregated_loglikelihood_scores.py` from the authors'
checkout, which the earlier note confirmed byte-identical (md5 `764377a7…`) to
`LukszaLab/NeoantigenEditing@neoQual` HEAD `cd97838` for `compute_fitness.py`.

---

## 0. Summary

1. **Only three "counts" reach steps 3/4**, and only one of them is a neoantigen count:
   `F_P` (driver-gene mutation count per clone), `Effective_N` (whose denominator is the size of
   `mutations[]`), and `TMB` — and `TMB` is read **only** by our own
   `bin/neoedit_pair.py:count_empty_clones`, never by the authors' step 3 or step 4 code.
   `neoantigen_load` and `NA_Mut` survive into `*_annotated.json` and are read by **nothing**.
   So the union-MAF design does not corrupt any number the prediction consumes (§1.2).
2. **The one real casualty is `<id>_neoantigens.tsv`** from `NEOANTIGENUTILS_CONVERTANNOTJSON`
   — the flat per-neoantigen table, which in single-sample mode *is* the per-tumor neoantigen
   report. Under the union design its row count becomes a patient union count. This is exactly
   John's objection, and it is the only place it bites. `CONVERTANNOTJSON` is not wired in
   multisample mode today, so nothing is currently wrong — but nothing currently reports a
   per-tumor count either.
3. **Recommended fix: a `called_in_tumor` post-step** (§1.4) computed from the union artifacts
   plus each tumor's own MAF, importing the pinned `generate_input`'s own ID construction so the
   join cannot drift. Prototyped on the synthetic fixture: the union view filtered to
   `called_in_tumor == <tumor>` gives **exactly** the neoantigen id set of the sample-level run
   on that tumor's own MAF, for both tumors (24 == 24, set equality), with four kill-checks (§1.5).
   Nothing clone-intrinsic (`F_I`, `F_P`, `TMB`, `X`) is touched.
4. **netMHCpan output is per (peptide, allele)** and carries no sample field, and the only
   columns `generate_input` consumes are `Identity`, `pos`, `peptide`, `MHC`, `affinity` — none
   of them input-set-relative. So the union TSVs **can** be built by merging each tumor's own
   reformatted TSVs. Verified: `sort -u` of the two tumors' data rows reproduces the genuine
   union TSV **byte-identically**, and the resulting `*_input.json` is identical in content
   (differing only in `neoantigens[]` order). **Dedup is mandatory, not cosmetic**: a naive
   `cat` produced 48 `neoantigens[]` entries carrying only 27 distinct ids (§2.3).
5. **But I recommend re-running once on the union MAF as the primary path**, with
   merge-from-published as an explicit opt-in fallback (§2.5). The union is only ~1.1–1.2×
   *one* tumor's peptide/netMHC work, so re-running costs about one extra sample-equivalent per
   patient; the merge path buys that back only when a prior sample-level run provably exists
   with the same HLA set, tool version, flags and annotation, and it introduces a stale-reuse
   failure mode that the re-run path cannot have.
6. **Nothing in the peptide/binding path is parallel today** (§2.6): one `NETMHCPAN4` task per
   (sample, MUT|WT), all alleles in a single `-a`, the whole FASTA in a single `-f`, on
   `process_medium` (6 CPUs, 36 GB, 8 h) — and netMHCpan 4.1 is single-threaded, so five of
   those six CPUs are allocated and idle. A **per-allele scatter** behind an optional flag is
   the clean win. Proposal in §2.7; by code reading only, since netMHCpan/netMHCstabpan are
   licensed and vendored inside `netmhctools:1.1.1`, with no local run possible.
7. **The *pipeline-level* nf-test snapshot is not a content gate for the JSONs.** `tests/.nftignore`
   excludes `**/*_input.json`, `**/*_annotated.json`, `**/*_neoantigens.tsv` and every netMHC
   output from the content comparison, so `default.nf.test.snap` pins their **paths and names
   only**. The golden-file strategy therefore needs a separate deterministic pytest on the
   synthetic fixture; the pipeline snapshot stays the *layout* gate (§3.3). At the **module**
   level the netMHC path is better served: four **real** nf-tests with content snapshots exist
   for `netmhcpan4`, `netmhcstabpan`, `formatnetmhcpan` and the `netmhcstabandpan` subworkflow,
   and the last of those already pins the formatted TSVs end to end — it is the oracle a scatter
   implementation must reproduce (§2.1b).

---

## 1. Q1 — every count, what it means, and who consumes it

### 1.1 Where each count is produced

| Artifact | Produced by |
|---|---|
| `*_input.json` (`mutations[]`, `neoantigens[]`, `clone_mutations`, `HLA_genes`) | `generate_input.py` (`neoantigen-utils-base:1.6.1`) |
| `*_annotated.json` (adds `TMB`, `neoantigen_load`, `NA_Mut`, `F_I`, `F_P`, `Effective_N`, per-neoantigen `R`/`logC`/`logA`/`quality`/`is_eligible_fitness`) | `compute_fitness.py` (`neoantigen-editing:1.1`) |
| `<id>_neoantigens.tsv` | `NEOANTIGENUTILS_CONVERTANNOTJSON` → `convertannotjson.py`; **single-sample branch only** (`workflows/neoqual-nf.nf:167`) |
| `<prefix>.step4.json`, `neoedit_step4.tsv` | `bin/neoedit_pair.py:fit_step4`, collected in `subworkflows/local/multisample_neoedit/main.nf:185` |
| `<prefix>.step3_clones.tsv` | `bin/neoedit_pair.py:step3_table` |
| `neoedit_pairs.tsv` | `subworkflows/local/multisample_neoedit/main.nf:174` |
| per-patient imputed-site count (log only) | `PHYLOWGS_JOINT.out.imputed`, `subworkflows/local/multisample_neoedit/main.nf:84` |

`compute_fitness.clean_data` **deletes** `all_mutations`, `clone_mutations` and the per-clone
`neoantigens` id list from `*_annotated.json`. `TMB`, `neoantigen_load`, `NA_Mut`, `F_I`, `F_P`
survive.

### 1.2 The inventory

"used by 3/4" = read by `bin/neoedit_pair.py` **or** by the authors' `predictions_clones.py` /
`predictions_aggregated_loglikelihood_scores.py`. Verified by reading every subscript access in
all three files, not assumed. The complete set those three read is:
`clone_id`, `children`, `X`, `x`, `tilde_x`, `predicted_x`, `predicted_X`, `fitness`, `F_I`,
`F_P`, `score`, `Effective_N`, `cohort`, `id` — plus `TMB`, read **only** by our
`count_empty_clones`.

| Quantity | How computed | Sample level | Under union MAF | Used by 3/4? |
|---|---|---|---|---|
| `mutations[]` length | one entry per MAF row of type SNP/DNP/TNP/DEL/INS (`generate_input` 267–431) | variants called in this tumor | **patient union**; inflated by other tumors' private variants | no (but see `Effective_N`) |
| `mutations[].missense` | `Variant_Classification == Missense_Mutation` | per-variant flag | unchanged per variant; the *set* grows | via `TMB` only |
| `mutations[].gene` | `Hugo_Symbol` | per variant | must agree across tumors (U1/V1 hard-fails otherwise) | via `F_P` |
| `neoantigens[]` length | one entry per MUT netMHC row with `affinity < kD_cutoff` and a WT match; id = `Identity_peplen_pos_MHC`, **deterministic, no counter, no sample field** | this tumor's predicted binders over (variant × allele × 9/10-mer window) | **patient union** — includes peptides of variants this tumor never called. *This is the quantity John means* | no, not as a count |
| `neoantigens[].is_eligible_fitness` | `Kd <= kd_cutoff_fitness` (`compute_fitness` 339) | per neoantigen | unchanged per neoantigen | gates `mut2neo` → `F_I` |
| `clone_mutations` per clone | joint-tree ssms resolved through the MAF (`_collect_clone_mutations`) | that tumor's share of its own tree | **identical across views** — the point of the union fix | deleted before 3/4; feeds `TMB`/`F_P`/`F_I` |
| `TMB` per clone | `sum(missense)` over `all_mutations` = clone + ancestors (`compute_fitness:40`) | cumulative missense burden of that clone in that tumor | clone-intrinsic and **view-independent** (measured: 24/24 vs 21/24 before) | **only** by `count_empty_clones` (`bin/neoedit_pair.py:254`), which the companion note already showed is wrong and V6 replaces. Neither authors' script reads `TMB` |
| `neoantigen_load` per clone | `len(node["neoantigens"])` = eligible neoantigens over `all_mutations` (`compute_fitness:66`) | clone's neoantigen count in this tumor | union count per clone | **no — read by nothing** |
| `NA_Mut` per clone | mutations in `all_mutations` with ≥1 eligible neoantigen (`compute_fitness:67`) | clone's neoantigenic-mutation count | union count per clone | **no — read by nothing** |
| `F_I` per clone | `-max(quality)` over the clone's eligible neoantigens | immune fitness | view-independent; a max, so insensitive to duplicates and to list order | **yes** |
| `F_P` per clone | **count** of driver-gene mutations (TP53/KRAS/CDKN2A/SMAD4) in `all_mutations` | driver count for that clone in that tumor | view-independent union count — *intended* | **yes** |
| `Effective_N` (top level) | `1 / mean_mid(var_trees(X))` over `sample_json["mutations"]` ids; `norm` is dead (`=1`, companion note §B) | effective population size | **denominator becomes the union mutation set**; still per-view because X differs. Measured C 1234.63 vs D 1321.45; the union *removes* the 2.04× inflation the drop caused | **yes** (BIC term in `delta_ll`; `N_eff` column) |
| `HLA_genes[]` length | POLYSOLVER winners | germline → already per patient | unchanged (V5 asserts equality, never unions) | no |
| `new_x` per clone | hardcoded 0 | unused | unused | no (spec §2 non-goal) |
| `n_trees` (step4.json) | `len(sample_trees)` | tree count | same across views by joint `llh` | reported |
| `n_clones_new` (step4.json) | clones with X_prim < 0.03 ≤ X_rec | new-clone count for the pair | unchanged (frequency-only) | reported |
| `n_empty_clones_{primary,later}` | non-root clones with `TMB == 0` | **already confirmed wrong** (companion §A2) | with the union it is identically 0 by construction | reported; V6 replaces |
| `<id>_neoantigens.tsv` row count | one row per `neoantigens[]` entry (`convertannotjson.py`) | **the per-tumor neoantigen table** | would become the patient union table | not consumed by 3/4; it is the *report* |
| `PHYLOWGS_JOINT.out.imputed` | sites absent from ≥1 tumor MAF | n/a | per-patient upper bound on private sites | log only |
| `summ.json populations[c].num_ssms` | PhyloWGS | per-clone ssm count | joint, shared across views | input to the V6 dropped metric |

**Conclusion for Q1's first half:** the union-MAF design is safe for every number the
prediction consumes, and `neoantigen_load`/`NA_Mut` are dead weight in the current pipeline.
The only genuinely broken thing would be publishing the union `neoantigens[]` as a per-tumor
table.

### 1.3 What tumor-level reports exist today

- Single-sample mode: `<tumor>_neoantigens.tsv` (CONVERTANNOTJSON), published under
  `outdir/<tumor>/neoantigenutils/`. This is the only per-tumor neoantigen report in the repo.
- Multisample mode: **none**. `CONVERTANNOTJSON` is not wired (`workflows/neoqual-nf.nf:126–141`
  — the multisample branch emits `step4_tsv` as `ch_tsv_out` instead). The collected tables are
  `neoedit_pairs.tsv` and `neoedit_step4.tsv`, neither of which carries a mutation or
  neoantigen count.
- There is no aggregator, master-results table or QC table in this repo beyond those two
  `collectFile` outputs and MultiQC (which sees only FastQC).

So a per-tumor count in patient-level mode has to be **added**, not corrected.

### 1.4 Recommended design — `called_in_tumor`

A **new local module** `modules/local/neoedit/pertumorcounts` wrapping a new
`bin/per_tumor_counts.py`, run **once per view, in patient-level mode only**, after
`NEOANTIGEN_EDITING`. It does not change any input to `generate_input` or `compute_fitness`.

Inputs: the view's `*_input.json` (needed for `clone_mutations`, which `clean_data` deletes) and
`*_annotated.json` (for `quality`/`is_eligible_fitness`), the **union MAF**, and **every** tumor
MAF of that patient with its tumor key.

Mechanism — the part that matters:

> It builds each tumor's variant-id sets by calling the **pinned `generate_input`'s own**
> `read_maf` and the same ID rules, in the **same container**, rather than re-deriving them.
> Drift between the post-step's key construction and `generate_input`'s is then impossible by
> construction, not by review.

1.6.1 keeps **two spellings** of each variant: the `chrom_pos_dict` **key**, which
`neoantigens[].mutation_id` carries, and its `["id"]`, which `mutations[].id` carries. For DEL
they differ by one (companion note §1.2 — the real correctness bug in 1.6.1, fixed in 1.6.2 by
`a3f0c93`). The post-step therefore builds **both** sets per tumor and matches each field
against its own set. It must assert which spelling the container produced rather than assume.

Outputs:

- `<view>_neoantigens.tsv` — the `convertannotjson.py` columns **in the same order**, with
  `called_in_tumor` (comma-separated tumor keys) **appended last**, so a consumer of the
  single-sample TSV reads the patient-level one as a prefix-compatible superset.
- `<view>_per_tumor_counts.tsv`, one row per (patient, tumor, engine):
  `n_variants_union`, `n_variants_called_in_tumor`, `n_variants_private_to_tumor`,
  `n_missense_called_in_tumor`, `n_neoantigens_union`, `n_neoantigens_called_in_tumor`,
  `n_neoantigens_eligible_called_in_tumor`, `n_mut_with_neoantigen_called_in_tumor`.
- Per-clone descriptive columns of the top tree —
  `clone_mutations_called_in_tumor`, `neoantigen_load_called_in_tumor` — **labelled
  descriptive-only in the header comment**, and explicitly *not* fed back into
  `TMB`/`F_I`/`F_P`. Clone fitness must stay a property of the clone; a per-tumor restriction of
  it would reintroduce exactly the view-dependent fitness the union fix removed.
- Collected to `neoedit_per_tumor_counts.tsv` at `${params.outdir}`, next to `neoedit_step4.tsv`.

**It must raise, with a count, never return a plausible zero**, when: a tumor MAF has zero data
rows; the requested tumor key is not among the supplied MAFs; `n_variants_called_in_tumor == 0`
while that tumor's MAF is non-empty; or any tumor-MAF variant key is **absent from the union
MAF** (which would mean V1 lost a variant). The prototype's K3/K4 below show the naive version
reports a clean `0` in both of the first two cases, which is precisely the silent no-op the
quality gates forbid.

**Why a post-step and not a `generate_input` flag:** it needs no neoantigen-utils release and no
container bump; it is computable entirely from artifacts the pipeline already produces plus the
per-tumor MAFs it already stages; and it keeps the clone-intrinsic fitness inputs untouched by
construction — a `--per_tumor_maf` flag inside `generate_input` would put a per-tumor filter one
edit away from `clone_mutations`.

### 1.5 Prototype and kill-checks

Fixture: the §3 fixture of the companion note (27 joint SSMs, clones 0→1→{2,3} with 10/14/3,
3 trees, 2 tumors; each tumor's MAF lacks 3 sites the other has). Runs A/B (own MAF) and C/D
(union MAF) are the existing runs; the prototype is
`/private/tmp/claude-597246454/s/367117322465/scratchpad/exp/per_tumor_counts.py`, driven by
`run_proto.sh`, compared by `cmp_ids.py`, kill-checked by `killcheck.sh`.

| run | view | counted for | n_mutations | n_called_in_tumor | n_neoantigens | n_neo_called_in_tumor |
|---|---|---|---|---|---|---|
| C | union, tumor 1 | t1 | 27 | **24** | 27 | **24** |
| A | own MAF, tumor 1 | t1 | 24 | 24 | 24 | **24** |
| D | union, tumor 2 | t2 | 27 | **24** | 27 | **24** |
| B | own MAF, tumor 2 | t2 | 24 | 24 | 24 | **24** |

Set equality, not just count equality:

```
tumor1: union-view|called_in_t1 vs sample-level A: n=24 vs 24  equal=True
tumor2: union-view|called_in_t2 vs sample-level B: n=24 vs 24  equal=True
```

Kill-checks (a gate with no recorded kill is not trusted):

| # | Perturbation | Result | Verdict |
|---|---|---|---|
| K1 | filter the tumor-1 union view for **tumor 2** instead | `equal=False`, symmetric difference 24↔24 = **6** (= 3 + 3 private) | the filter discriminates; it is not matching everything |
| K2 | drop 2 rows from the tumor MAF | count falls 24 → **22**, exactly 2 | it tracks the MAF, not the union |
| K3 | header-only tumor MAF | **0** | passes *vacuously* — the real module must **raise** here |
| K4 | `--count_for` an unknown tumor key | **0** | passes *vacuously* — the real module must **raise** here |

**Scope of the equality claim, stated precisely:** it holds for the **flat `mutations[]` and
`neoantigens[]` lists**, which are tree-independent. It does **not** hold for per-clone counts,
because a true sample-level run fits that tumor's **own** phylogeny with different clones. The
contract to pin (invariant I8, §3.3) is therefore: *per-tumor mutation and neoantigen counts from
the patient-level run equal those from a sample-level run on the same MAF; per-clone counts are
not comparable across modes by construction.*

---

## 2. Q2 — netMHCpan reuse and parallelisation

### 2.1 The modules as they stand

| Path | Role |
|---|---|
| `subworkflows/msk/generate_mutated_peptides/main.nf` | MUTALYZER_RETRIEVER → GENERATEMUTFASTA → GENERATEHLASTRING → NEOSV |
| `modules/msk/generatemutfasta/main.nf` | `generateMutFasta.py --sample_id ${prefix} --output_dir ${prefix}_out --maf_file ${inputMaf}` → `*.MUT.sequences.fa`, `*.WT.sequences.fa` |
| `subworkflows/msk/netmhcstabandpan/main.nf` | `createNETMHCInput` → NETMHCSTABPAN **and** (NETMHCPAN4 \| NETMHC3) → NEOANTIGENUTILS_FORMATNETMHCPAN |
| `modules/msk/netmhcpan4/main.nf` | `netMHCpan -s 0 -BA 1 -f combined_input.fa -a ${hla} -l 9,10 -inptype 0 -xls -xlsfile <prefix>.<TYPE>.xls > <prefix>.<TYPE>.netmhcpan.output`; `process_medium`; container `netmhctools:1.1.1` |
| `modules/msk/netmhcstabpan/main.nf` | `netMHCstabpan -s -1 -f combined_input.fa -a ${hla} -l 9,10 -inptype 0 > …`; `process_medium` |
| `modules/msk/neoantigenutils/formatnetmhcpan/main.nf` | `format_netmhcpan_output.py` → the TSVs `generate_input` reads |

`process_medium` = 6 CPUs / 36 GB / 8 h (`conf/base.config:40`). `conf/modules.config` sets **no**
`withName` selector for any of these — no `ext.args`, no resources, no `storeDir`. The only
`storeDir` in the repo is `MUTALYZER_RETRIEVER` → `params.mutalyzer_cache_dir`.

**Licensing**: netMHCpan 4.1 and netMHCstabpan 1.0 are vendored at
`/usr/local/bin/netMHCpan-4.1/` and `/usr/local/bin/netMHCstabpan-1.0/` inside
`ghcr.io/mskcc-omics-workflows/netmhctools:1.1.1` (DTU Health Tech academic licence). Not
runnable here; everything in §2.6–2.7 is by code reading. `tests/.nftignore` already declares
`**/*.netmhcpan.output`, `**/*.netmhcstabpan.output` and `**/*.xls` as "vary across platforms" —
at the **pipeline** level. At the **module** level the picture is better (§2.1b).

### 2.1b Existing nf-tests on this path — the gate V9 needs already exists

| File | Tests |
|---|---|
| `modules/msk/netmhcpan4/tests/main.nf.test` (+ `.snap`) | 4 **real** tests (MUT/WT × ±SV) + 1 stub |
| `modules/msk/netmhcstabpan/tests/main.nf.test` (+ `.snap`) | real + stub |
| `modules/msk/neoantigenutils/formatnetmhcpan/tests/main.nf.test` (+ `.snap`) | pins the formatter's TSV output |
| `subworkflows/msk/netmhcstabandpan/tests/main.nf.test` (+ `.snap`) | 4 **real** end-to-end tests (`fa,hla_str → tsv`, ±SV, ±netmhc3) + 3 stub |

The `netmhcstabandpan` real snapshot therefore already pins the **formatted TSV content** for
the whole peptide→TSV path. That is exactly the oracle V9's scatter needs: a scattered run must
reproduce it. These tests need the licensed `netmhctools:1.1.1` image, so they run wherever that
image is available (Iris/CI), not here. Because V9 wraps the **unmodified** modules in a new
local subworkflow and leaves the upstream one untouched, all four snapshots above stay valid and
must remain green — a scatter implementation that required editing `modules/msk/netmhcpan4` or
`subworkflows/msk/netmhcstabandpan` would be the wrong design for that reason alone.

### 2.2 (a) Is the output per (peptide, allele)?

Yes, and — more usefully — **the columns the pipeline consumes are**.

`format_netmhcpan_output.py` is a pure line filter: it keeps every line whose first
non-whitespace character is a digit, strips the `<= WB`/`<= SB` markers, whitespace-splits and
tab-joins, and prepends a fixed header. **No sample identifier is written into any row.** The
only per-sample thing in the whole path is the output *file name*
(`{prefix}_netmhc{stab}{pan}.output.{MUT|WT}.tsv`).

Header written for netMHCpan: `pos MHC peptide core OF Gp Gl Ip Il icore Identity score_el
rank_el score_ba rank_ba affinity`. `generate_input` reads **only** `Identity`, `pos`, `peptide`,
`MHC`, `affinity` — verified exhaustively: the complete set of `row_mut[...]` / `row_WT[...]`
accesses in the file is exactly those five keys each, and `score_el`, `rank_el`, `score_ba`,
`rank_ba`, `core` and `icore` never appear anywhere in the file. This
matters: even if the percentile ranks were computed relative to the input set, they would be
irrelevant — `affinity` is netMHCpan's `-BA` regression output for one peptide against one
allele, and the Identity/pos/peptide/MHC columns are copies of the input.

`Identity` is the FASTA header: `generate_mut_fasta.py:174-177` writes
`">" + mut.identifier_key + "_M"` / `"_W"`, and the earlier note established `makeID` encodes
position + allele + class only — **no sample field**. So two tumors that call the same variant
with the same annotation produce the *same* Identity and the *same* peptide.

### 2.3 (b) Merging each tumor's existing TSVs — verified

Measured on the fixture (`dup_test.sh`), merging tumor 1's and tumor 2's reformatted MUT and WT
TSVs and re-running the pinned `main()` on the union MAF:

| merge | data rows (MUT) | `neoantigens[]` | distinct neoantigen ids |
|---|---|---|---|
| reference union TSV (as if netMHC re-run on the union MAF) | 27 | 27 | 27 |
| naive `cat`, no dedup | **48** | **48** | **27** |
| `sort -u` on data rows | **27** | **27** | **27** |

- `sort -u` reproduces the reference union TSV **byte-identically** for both MUT and WT
  (`diff` on sorted data rows: identical).
- The resulting `*_input.json` has the **same id set and the same record for every id**; the
  only difference from the reference union run is the **order** of `neoantigens[]`.
- **Dedup is mandatory.** `generate_input` appends to `outer_dict["neoantigens"]`
  unconditionally, so duplicate TSV rows become duplicate records *with the same id*.
  Downstream: `map_neoantigen_qualities` is a dict keyed by id, so `F_I` (a max) survives — but
  `mut2neo[...].append(neo)` double-counts, so `neoantigen_load` and the `*_neoantigens.tsv` row
  count would be inflated by the overlap factor. Measured: 48 for 27.

Order consequences: `compute_fitness` builds dicts keyed by id, `F_I` is a max and
`neoantigen_load` is a length, so **no number changes**. Only artifact byte-order does — which
means a byte-for-byte golden comparison of `*_input.json` between a merged run and a re-run will
fail on order alone. Either the merge sorts to the FASTA-record order netMHCpan would emit, or
the test compares order-insensitively. Flag, not a blocker.

**Requirements for the merge to be valid** (each must be checked, not assumed):

1. **Same HLA set** per patient — V5 already asserts this (assert equal, never union).
2. **Same tool, version and flags**: container digest `netmhctools:1.1.1`, netMHCpan 4.1,
   `-s 0 -BA 1 -l 9,10 -inptype 0`, `task.ext.args` (none configured today), and the same
   `params.netmhc3`. A provenance manifest must be published next to the TSVs and compared.
3. **Same peptide generation per variant, including transcript choice**: same
   `neoantigen-utils-base` container and the same `Transcript_ID`/`HGVSc`/`Protein_position`/
   `Amino_acids`/`Additional_Transcripts` for the shared variant. V1's must-agree conflict check
   already enforces exactly this list and hard-fails on disagreement — so **V1 is a prerequisite
   of the merge path, not an independent task**.
4. **Both MUT and WT, from every tumor, merged together.** Run F of the companion note showed a
   per-tumor MAF with union TSVs raises `KeyError` at `generate_input.py:742`, and run G showed a
   union MAF with per-tumor TSVs exits 0 with a wrong `neoantigens[]` count. MAF and TSVs must
   move together.
5. **Dedup on the full data row**, and strip every file's header (not only the first).

**Edge cases found:**

- *Variant called in several tumors with different annotations* → V1 hard-fails first. Without
  V1, the two tumors would emit different peptides under the **same** Identity, dedup would keep
  both, and `generate_input` would silently produce two neoantigen sets for one variant.
- *Indels / frameshift*: the MUT loop caches NMD per `no_positon_ID` and derives
  `num_windows = len(WTdict[no_positon_ID]["peptides"])`. `WTdict` is built by **assignment**, so
  duplicate WT rows collapse and `num_windows` is unaffected by the merge. Safe.
- **Multi-transcript is a landmine.** `generate_mut_fasta.py:492` assigns alt-transcript peptides
  a surrogate id of `str(len(surrogate_by_seq) + 1)` — a **per-run sequential counter**. Tumor A's
  "7" and tumor B's "7" are different peptides, so merging alt FASTAs or their netMHC output
  would alias them. `--multi_transcript` is **not used anywhere** in this pipeline (grep of
  `modules/`, `conf/`, `nextflow.config` finds nothing), so it is inert today — but the merge path
  must **refuse** when `*.altMUT.fa` / `*.transcript_map.tsv` are present.
- *NETMHCSTABPAN*: same Identity key, same per-(peptide, allele) argument, different header
  (`pos HLA peptide Identity Pred Thalf(h) %Rank_Stab`). Its TSVs are produced but **not
  consumed**: `workflows/neoqual-nf.nf:117–124` selects `fromStab == false` for both MUT and WT,
  and `stabNetMHCpanMut`/`stabnetMHCpanWT` are assigned and never used. So stability binding is a
  pure cost today, not a correctness concern — and it is the more expensive of the two tools.
- *netMHC3 path* (`params.netmhc3`): different header again (`pos peptide score_el affinity
  Identity MHC`); the same argument holds, but a merge must refuse to mix TSVs produced with
  different `netmhc3` settings.

### 2.4 Saving estimate

Let a patient have S tumors with V variants each and a union of U. With two tumors sharing
~85–90% of variants, U ≈ 1.1–1.2 V.

- **Re-run on the union**: ~1.1–1.2 tumor-equivalents of GENERATEMUTFASTA + NETMHCPAN4 +
  NETMHCSTABPAN, per patient per engine. (The peptide/netMHC steps are engine-independent, so in
  practice once per patient.)
- **Merge from a prior sample-level run**: 0 new netMHC jobs — *if* that run exists and passes
  the provenance checks. If it does not, the merge path must first run S tumor-equivalents, i.e.
  **more** than the union re-run.

So the merge saves roughly **one union-sized pass over the two longest non-PhyloWGS tasks**
(netMHCstabpan being the heavier), per patient — and only in the "sample-level ran first"
scenario. Against the per-patient joint PhyloWGS fit, which `conf/modules.config:66–73` sizes at
**144–168 h**, this is noise.

### 2.5 Recommendation: re-run primary, merge as opt-in fallback

**Primary — re-run netMHC once on the union MAF** (the plain §2 design of the companion note).
Reasons, in order:

1. One code path. Patient-level correctness does not become conditional on whether a
   sample-level run happened, which is exactly the kind of history-dependence that is hard to
   test and easy to get wrong six months later.
2. The marginal cost is about **one extra sample-equivalent per patient**, not S — it is already
   cheap.
3. It is cache-safe by construction (§2.8) and produces provably the reference artifacts, in the
   reference order.
4. The merge path's new failure mode — silently reusing TSVs from a different VEP run, netMHC
   version, HLA call or `netmhc3` setting — is the sort that produces plausible numbers rather
   than an error.

**Fallback — `--reuse_netmhc <dir>`, default off.** Specified as V8 below: read the published
per-tumor `*_netmhcpan.output.{MUT,WT}.tsv`, verify the provenance manifest (container digest,
tool version, flags, HLA string, `neoantigen-utils` version, `netmhc3`), refuse when any
alt-transcript artifact is present, merge with full-row dedup, and emit
`n_rows_per_tumor`/`n_rows_union`/`n_rows_duplicate` so the overlap is visible in the outputs.
**Flip this to primary only if a pilot timing run shows netMHC dominating patient-level
walltime** — that is a number we do not have, and it is cheap to get from the first pilot patient.

### 2.6 (c) What is parallel today: nothing

- `createNETMHCInput` emits exactly two tuples per sample (MUT, WT); each becomes **one**
  `NETMHCPAN4` task **and one** `NETMHCSTABPAN` task.
- All alleles go in a single `-a ${hla}` (the comma-joined GENERATEHLASTRING output). **No
  per-allele scatter.**
- The whole FASTA goes in a single `-f combined_input.fa` (`cat ${inputFasta} ${inputSVFasta}`).
  **No chunking.**
- No merge/concat process exists (`CAT_CAT` is not vendored).
- The wrapper passes **no thread or parallelism flag** and runs one netMHCpan process, so
  `process_medium`'s 6 CPUs are reserved for the whole 8 h window while at most one is used — on
  a shared `cmobic_cpu` partition. (Whether netMHCpan 4.1 can use more than one core at all is
  **unverified** — the tool is licensed and cannot be run here. Either way the wrapper does not
  ask it to.)

### 2.7 Parallelisation proposal — optional per-allele scatter

**Axis: per allele.** Preferred over per-peptide-chunk for three reasons: netMHCpan loads one
allele's matrices per task instead of all of them (startup cost falls, not just divides); its
text output is already blocked **allele-outer, peptide-inner**, so concatenating the per-allele
raw outputs in `-a` order reproduces the unsplit order, whereas chunk-outer concatenation does
not; and granularity (typically 6 class-I alleles) is a sensible task size without a tuning
parameter. Per-peptide-chunk can be layered on later if 6 is not enough.

**Where it sits.** `subworkflows/msk/netmhcstabandpan/main.nf` is an upstream `msk/` artifact and
must not be edited in this repo (the Task 6 review already reverted such edits; see
`contributing-msk-workflows`). So: a **new local subworkflow**
`subworkflows/local/netmhc_scatter/main.nf` that includes the **unmodified** `NETMHCPAN4`,
`NETMHCSTABPAN` and `NEOANTIGENUTILS_FORMATNETMHCPAN` modules, selected in
`workflows/neoqual-nf.nf` by `params.netmhc_scatter` (default `false` → the upstream subworkflow
is used verbatim and the default DAG is byte-unchanged).

**Split point**: immediately after the `createNETMHCInput` equivalent, on the
`[meta, fasta, svFasta, hlaString, inputType]` tuple —
`flatMap { … hlaString.split(',').collect { a -> [meta + [allele: a, n_alleles: n], fasta, sv, a, type] } }`.
`meta.allele` must enter `ext.prefix` so the per-allele outputs do not collide in the work dir.

**Merge point**: **before** `NEOANTIGENUTILS_FORMATNETMHCPAN`, by `groupTuple` on the
pre-split meta plus a `collectFile`/concat of the raw `.netmhcpan.output` files ordered by the
allele's index in the original `-a` string (not by file name — allele names do not sort into
`-a` order). Formatting then runs **once** per (sample, type), so the formatter, its container
and the `.tsv` naming are untouched. Merging the raw output rather than the formatted TSV also
keeps the `.xls` path unchanged: the `-xlsfile` artifacts are per-allele-task and are not
consumed by anything (`generate_input` reads the TSVs), so they are published per allele or
dropped.

**Output-identity claim, honestly scoped.** The formatted TSV **data rows** are a deterministic
function of (peptide, allele) and will be the same *set*. Byte-identity of the file additionally
requires the concat order to match netMHCpan's own, which the allele-outer argument above says it
should — but that is a code-reading inference about netMHCpan's output layout, not something I can
run. So: the flag ships with the claim *"same set of data rows; order verified on first real
run"*, and V9's acceptance test is an Iris run comparing scattered vs unscattered formatted TSVs
both raw (expect identical) and sorted (expect identical). A contract change needs one real-data
run before it is called validated.

**Resources**: each scattered task should drop to `process_single` (1 CPU / 6 GB / 4 h) — the
point is to stop reserving 6 CPUs for a single-threaded program — set via a
`withName: '.*NETMHC_SCATTER:.*'` selector so single-sample resources are untouched. Note
`ext.args` **is** part of the task hash while `cpus`/`memory`/`time` are not
(`conf/base.config` comment), so a resource-only selector cannot invalidate any existing cache.

### 2.8 Dual-mode caching

**Today there is no persistent netMHC cache.** Nextflow's work-directory cache is keyed on the
task hash (staged input content + script text + container), is per-work-directory, and needs
`-resume`. In patient-level mode `GENERATEMUTFASTA` receives the **union MAF** and `meta.id` =
the patient key, so its hash differs from every single-sample task's. Consequences:

- A patient-level run **cannot** accidentally reuse or corrupt a single-sample cache entry, and
  vice versa — the re-run design is cache-safe **by construction**, with no new keying rules.
- Equally, a patient-level run **cannot** reuse sample-level netMHC work through the cache at
  all. "Reuse" can only mean reading **published** per-tumor TSVs (§2.5 fallback). This is the
  honest answer to "how should dual-mode caching work so a patient-level run reuses sample-level
  work": it cannot, through the cache; it must be an explicit input.

If a `storeDir` is ever added for netMHC, it must be keyed on a **content hash of (peptide FASTA,
HLA string, tool + version + flags, input type)** — never on `meta.id`. Keying on `meta.id` would
let a patient key and a tumor key collide (patient `X` and a tumor also named `X`), and would
serve a stale entry whenever the MAF changed without the id changing. Default
`params.netmhc_cache_dir = null` (off). **`MUTALYZER_RETRIEVER` is a precedent not to copy**: its
`storeDir = "${params.mutalyzer_cache_dir}"` has no per-input subdirectory and its output is a
bare `path("*.tar.gz")` with no meta, i.e. a global singleton keyed only on the directory. That
is acceptable for a reference cache whose content is a function of the genome build alone; it is
not acceptable for per-sample predictions.

---

## 3. Q3 — the dual-mode contract

### 3.1 Identical in both modes

`generate_input.py` and its container (`neoantigen-utils-base:1.6.1`); the output JSON schema;
`compute_fitness.py`, `align_neoantigens_to_IEDB.py` and their `ext.args`; the peptide and
binding modules and every flag they pass; `params.kd_cutoff`, `kd_cutoff_fitness`,
`compute_fitness_{a,k,w}`; the HLA genotype (germline).

### 3.2 What differs

| Aspect | Sample level (`--multisample false`) | Patient level (`--multisample true`) |
|---|---|---|
| Samplesheet | one row per tumor | one row per tumor **plus** a patient column (P/M + counter, `MULTISAMPLE_INPUT`) |
| Phylogeny | one fit per tumor (`PHYLOWGS` or `PHYLOWGS_STUB`) | **one joint fit per patient** + one `summ.json` view per tumor (`PHYLOWGS_SELECTVIEW`) |
| MAF into peptides / netMHC / `generate_input` | the tumor's own | the patient's **union MAF** |
| netMHC TSVs into `generate_input` | the tumor's own | the patient's **union TSVs** |
| `meta.id` for GENERATEMUTFASTA / NETMHCPAN4 / NETMHCSTABPAN / FORMATNETMHCPAN | tumor key | **patient key** |
| `meta.id` for NEOANTIGENINPUT / NEOANTIGEN_EDITING / SELECTVIEW | tumor key | `<patient>__<tumor>__<engine>` (`meta.sample_id` keeps the tumor) |
| `meta.id` for NEOEDIT_PAIR | n/a | `<patient>__<later>__<engine>` |
| publishDir | `outdir/<tumor>/<process>` (`conf/modules.config:14`) | peptides/netMHC become `outdir/<patient>/<process>`; neoedit processes already forced to `outdir/<patient>/neoedit/` (`conf/modules.config:80–104`) |
| `--top_n_trees` | module default | `5` (`conf/modules.config:107`), because tree choice is by joint `llh` |
| Per-tumor neoantigen table | `<tumor>_neoantigens.tsv` (CONVERTANNOTJSON) | `<view>_neoantigens.tsv` **with `called_in_tumor`** + `<view>_per_tumor_counts.tsv` (V7) |
| Aggregate tables | none | `neoedit_pairs.tsv`, `neoedit_step4.tsv`, `neoedit_per_tumor_counts.tsv`, `view_ssm_metrics.tsv` |
| Steps 3/4 | not run | per (patient, later tumor, engine) |
| Caches | work-dir hash; `mutalyzer_cache_dir` shared | same; hashes disjoint from single-sample by construction (§2.8) |
| Engines | `--phylowgs_engine` affects trees only | `both` runs the whole downstream twice; `meta.engine` keys every join |

### 3.3 Invariants a test must pin

| # | Invariant | How |
|---|---|---|
| I1 | With `--multisample false`, the published tree (paths + names) is unchanged | existing `tests/default.nf.test` ×3 snapshots + `tests/multisample.nf.test:61 single_sample_unchanged` stub test. **Do not regenerate the `.snap`** |
| I2 | Single-sample `*_input.json` is byte-identical | **new pytest golden test** on the §3 synthetic fixture. The nf-test snapshot does **not** cover this: `tests/.nftignore` excludes `**/*_input.json`, `**/*_annotated.json`, `**/*_neoantigens.tsv`. `json.dump(..., indent=1)` is stable. Kill-check by perturbing one `cellular_prevalence` |
| I3 | No new process in the single-sample DAG | the I1 path snapshot already pins it (new processes create new publishDir entries) |
| I4 | No `conf/modules.config` selector reaches a single-sample task | every new selector prefixed `.*MULTISAMPLE_NEOEDIT:` / `.*NETMHC_SCATTER:` or guarded by `params.multisample`; assert by grep in CI |
| I5 | `NEOANTIGENUTILS_NEOANTIGENINPUT` single-sample `ext.args` stays exactly `--kD_cutoff ${params.kd_cutoff}` | `ext.args` is part of the task hash; a pytest/groovy assertion on the resolved config |
| I6 | Cross-view identity per (patient, engine): identical `mutations[]`, `neoantigens[]`, per-tree `clone_mutations` and `score`; **differing** `X` | pytest on the fixture (already demonstrated for runs C vs D, all 3 trees) |
| I7 | `n_ssm_dropped == 0` for every view | V6 metric, hard-fail |
| I8 | Per-tumor counts match the sample-level run | V7 test: union view filtered to `called_in_tumor` has the **same neoantigen id set** as a sample-level run on that MAF (demonstrated, §1.5); per-clone counts explicitly **not** compared |
| I9 | Scatter flag off ⇒ default DAG unchanged; on ⇒ same formatted-TSV data-row set | V9; nf-test stub for the graph, plus the **existing real** `subworkflows/msk/netmhcstabandpan` snapshot as the content oracle (§2.1b) — it already pins the formatted TSVs end to end and must stay green |

### 3.4 Order of implementation

Golden files **first** — before any refactor and before the union wiring, so every later step has
a gate that can fail:

1. **V0/V1** golden-file harness + union MAF builder (the union builder is a prerequisite of
   everything else, including the merge fallback, because its conflict check is what makes
   peptides comparable across tumors).
2. **V2–V4** module + wiring (multisample branch only), gated by I1/I2.
3. **V5** HLA assertion, **V6** the dropped-SSM metric (replacing the wrong
   `n_empty_clones_*`).
4. **V7** the per-tumor count post-step — after the union wiring, because it consumes union
   artifacts.
5. **V8** the netMHC reuse fallback and **V9** the scatter flag — both optional, both default
   off, neither on the critical path.
6. **V11/V12** the `neoantigen-utils` refactor (`--sample_index`) last, as an independent PR; the
   union design needs no release, so the refactor is a cleanup, not a blocker. Upstream already
   extracted `parse_maf_mutations` and `find_most_similar_string` in 1.6.2 — carry those, don't
   redo them.

---

## 4. New follow-up task list (replaces U1–U8)

Pipeline repo / this worktree unless stated. Every task is **test first**.

| V | Task | Test first | Touches |
|---|---|---|---|
| **V0** | **Golden-file harness.** Freeze `*_input.json` for the §3 synthetic fixture (and ≥2 real single-sample inputs when available — one with a DEL + a frameshift, one SNP-only) under `tests/python/golden/`; re-create `exp/mkexp.py` as `tests/python/fixtures/` so the fixture outlives the scratch dir | the golden test itself: byte-compare `*_input.json`; **kill-check** by perturbing one `cellular_prevalence` and confirming failure | `tests/python/` |
| **V1** | `bin/union_maf.py`: union N MAFs by (chrom, pos, ref, alt, type); primary-wins representative; **raise** with a count on must-agree column conflicts (`Hugo_Symbol`, `Variant_Classification`, `Variant_Type`, `Feature`/`Transcript_ID`, `HGVSc`, `HGVSp_Short`, `Protein_position`, `Amino_acids`); emit `union_metrics.tsv` (`n_variants_union`, `n_variants_per_tumor`, `n_private_per_tumor`, `n_annotation_conflicts`) | pytest: 2-MAF union; private variant kept; conflicting `Hugo_Symbol` **raises**; conflicting `t_alt_count` does **not**; zero-overlap input; a MAF with 0 data rows **raises**; a MAF whose header is present but all rows filtered **raises** | new `bin/`, `tests/python/` |
| **V2** | `modules/local/maf/union` wrapping V1 | nf-test stub + one real run on `tests/fixtures/multisample/{s1,s2,s3}.maf` | new module |
| **V3** | Wire the union MAF + per-patient peptides/netMHC in `workflows/neoqual-nf.nf` (**multisample branch only**) | nf-test: multisample stub graph; **`single_sample_unchanged` snapshot unchanged** (I1) and the V0 golden test green (I2) | `workflows/neoqual-nf.nf` |
| **V4** | Rejoin `ch_input_assembled`: union MAF + union netMHC TSVs **by patient**, `summ`/`muts`/`mutass` **by view** | nf-test stub asserting each view's task receives the union MAF and its own view `summ` | `subworkflows/local/multisample_neoedit/main.nf` |
| **V5** | Per-patient HLA consistency assert (primary's file wins; mismatch fails with a count). **Never union alleles** | pytest/nf-test: identical files pass; one differing allele fails | `MULTISAMPLE_INPUT` or a small local module |
| **V6** | Replace `n_empty_clones_*` with the artifact-based dropped metric (`n_ssm_joint`, `n_ssm_kept`, `n_ssm_dropped`, `frac_ssm_dropped`, `n_clones_emptied`, `n_clones_partial`) and **fail the view when `n_ssm_dropped > 0`**; correct the false docstring at `bin/neoedit_pair.py:260` | pytest on the fixture: A → 3 dropped / 1 partial, B → 3 / 1 emptied, C/D → 0; **kill-check** with a deliberately truncated MAF | new `bin/view_ssm_metrics.py`, `subworkflows/local/multisample_neoedit/main.nf` |
| **V7** | **NEW — per-tumor counts.** `bin/per_tumor_counts.py` + `modules/local/neoedit/pertumorcounts`: `called_in_tumor` per mutation and per neoantigen, built with the **pinned `generate_input`'s own** `read_maf`/ID rules in the same container (both the `chrom_pos_dict` key and the `["id"]` spelling, for the 1.6.1 DEL off-by-one); writes `<view>_neoantigens.tsv` (convertannotjson columns + `called_in_tumor` **appended last**) and `<view>_per_tumor_counts.tsv`; collected to `neoedit_per_tumor_counts.tsv`. **Raises** on an empty tumor MAF, an unknown tumor key, zero matches against a non-empty MAF, or a tumor variant absent from the union MAF | pytest on the fixture: union view filtered to `called_in_tumor` has the **same neoantigen id set** as the sample-level run (24 == 24, set equality — §1.5); **kill-checks** K1 (cross-tumor filter differs by exactly the private count), K2 (truncated MAF drops exactly N), K3 (header-only MAF **raises**, not 0), K4 (unknown key **raises**, not 0) | new `bin/`, new module, `subworkflows/local/multisample_neoedit/main.nf` |
| **V8** | *(optional, default off)* `--reuse_netmhc <dir>`: merge published per-tumor TSVs with **full-row dedup** instead of re-running netMHC. Verify a provenance manifest (container digest, netMHC version + flags, HLA string, `neoantigen-utils` version, `netmhc3`); **refuse** when any `*.altMUT.fa` / `*.transcript_map.tsv` is present; emit `n_rows_per_tumor`, `n_rows_union`, `n_rows_duplicate` | pytest: dedup merge of two tumors' TSVs equals the genuine union TSV byte-for-byte (demonstrated, §2.3); **naive `cat` is rejected**, and if forced yields 48 records for 27 ids; mismatched manifest **raises**; alt-transcript artifact present **raises** | new `bin/merge_netmhc_tsv.py`, new module |
| **V9** | *(optional, default off)* `params.netmhc_scatter`: per-allele split in a new `subworkflows/local/netmhc_scatter/main.nf` wrapping the **unmodified** upstream modules; merge the raw `.netmhcpan.output` in `-a` order before a single FORMATNETMHCPAN; scattered tasks on `process_single` via a `.*NETMHC_SCATTER:.*` selector. Consider the plain `NETMHCPAN4 → process_single` resource fix **first**, separately (§2.6) | nf-test stub: flag off ⇒ default DAG byte-unchanged (I1); flag on ⇒ n_alleles tasks and one formatter. Then a **real** run of the new local subworkflow against the existing `subworkflows/msk/netmhcstabandpan` snapshot's inputs, comparing formatted TSVs raw and sorted (§2.1b) — the oracle exists, and a contract change is not validated without running against it. The four existing real netMHC snapshots must stay green untouched | new local subworkflow, `workflows/neoqual-nf.nf`, `conf/modules.config` |
| **V10** | Spec + docs update: §5.2 "that tumor's MAF" → "the patient's union MAF and union netMHC TSVs"; §5.3 column list; §7 risk 6 retired; record the per-tumor-count contract and the `neoantigen_load`/`NA_Mut` dead-field finding | — | `docs/superpowers/specs/2026-12-15-multisample-neoedit-design.md` |
| **V11** | *(neoantigen-utils, separate PR, not blocking)* module split per companion §2.3 + `--sample_index` (default 0) | the V0 golden test, byte-identical after each move, kill-checked | `neoantigen-utils` |
| **V12** | *(neoantigen-utils, separate PR)* decide the 1.6.1 → 1.6.3 container bump for the DEL `mutation_id` off-by-one. Note it also affects **V7's** per-tumor neoantigen count, since deletion neoantigens never attach to clones in 1.6.1 | golden test re-baselined deliberately, with the diff reviewed | `modules/msk/neoantigenutils/neoantigeninput/main.nf` (upstream) |

Changes from U1–U8: U1→V1, U2→V2, U3→V3, U4→V4, U5→V5, U6→V6, U7→V10, U8→V11. **New**: V0
(golden files pulled to the front), V7 (per-tumor counts), V8 (netMHC reuse), V9 (scatter), V12
(the container-bump decision made explicit). `PHYLOWGS_CREATEINPUTMULTI` (Task 2 of the original
plan) is still **not** touched; the union MAF is never fed to PhyloWGS.

---

## 5. Open questions for John

1. **Should `CONVERTANNOTJSON` be wired in patient-level mode at all?** Its output would be the
   patient's **union** neoantigen table published as `<view>_neoantigens.tsv`. My call is to
   replace it with V7's annotated table (same columns + `called_in_tumor`) rather than publish
   both — but if anything downstream of this pipeline consumes the single-sample
   `<tumor>_neoantigens.tsv` by column position, say so, because then `called_in_tumor` must stay
   strictly last (which is how V7 is specified) and the file name should probably not change.
2. **What does "called in this tumor" mean exactly?** V7 uses "present in that tumor's own
   (already FILTER-ed) MAF", which is what makes it match the sample-level run exactly. The
   alternative — a VAF or alt-read threshold on the union MAF's per-tumor read counts — would be a
   *different*, softer definition and would **not** reproduce the sample-level count. Pick one; I
   recommend the MAF-membership definition precisely because it is the one that makes mode
   comparison meaningful.
3. **Re-run vs reuse for netMHC.** I recommend re-run primary (§2.5). This flips if netMHC turns
   out to dominate patient-level walltime — one timing number from the first pilot patient
   settles it. Do you want V8 built now anyway, or deferred until that number exists?
4. **Per-allele scatter: ship it default-off permanently, or flip the default once validated?**
   The current allocation reserves 6 CPUs for a single-threaded program for up to 8 h, which on
   `cmobic_cpu` is the real cost — arguably worth fixing with a plain
   `NETMHCPAN4 → process_single` resource selector **before** any scatter.
5. **`neoantigen_load` and `NA_Mut` are read by nothing** in the current pipeline or in the
   authors' step 3/4 code. Is either used in your own downstream analysis? If yes, they need the
   `called_in_tumor` treatment too and V7 should emit per-tumor variants of them; if no, they can
   be left as-is and documented as union-scoped.
6. **The 1.6.1 DEL off-by-one again (V12).** It makes deletion neoantigens fail to attach to
   clones in **single-sample** runs too, so it silently affects the current per-tumor neoantigen
   counts as well as the multisample ones. Bumping the container changes single-sample output —
   which is the point, but it is a deliberate break of the "unchanged outputs" requirement and
   needs your decision, not mine.
7. **Annotation provenance** (carried from the earlier note, still open): are all of a patient's
   tumors always annotated by the same Genome Nexus / VEP run? V1's conflict check — and
   therefore V8's merge validity — depends on it.

---

## 6. Reproduction artifacts

Scratch (session-local, will be cleaned):
`/private/tmp/claude-597246454/s/367117322465/scratchpad/exp/` —
`per_tumor_counts.py` (the V7 prototype), `run_proto.sh` (the four runs),
`cmp_ids.py` (set equality), `killcheck.sh` (K1–K4), `dup_test.sh` (the merge/dedup experiment),
`merge/` (naive and deduped merged TSVs), `out/M_{naive,dedup}/` (the two merged runs),
plus the pre-existing `mkexp.py`, `run_main.py`, `cmp.py` and `out/{A..G}` from the earlier
evaluation. The pinned 1.6.1 source runs in `../venv_nu` (`NU_SRC`/`NU_GI`), because the amd64
`neoantigen-utils-base:1.6.1` image segfaults on `import pandas` under qemu on this Mac.

Nothing here touched Iris, and netMHCpan/netMHCstabpan were not run: they are licensed and
vendored inside `netmhctools:1.1.1`, so §2.6–2.7 are code reading, explicitly flagged as such.
