# netMHCpan collision-safe IDs, scatter and dedupe Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans. Steps use checkbox (`- [ ]`) syntax.

**Goal:** Make the peptide/netMHCpan stage collision-safe, parallel and cheaper: a pipeline-side ID rename with a sidecar (opt-in), per-patient union inputs for the patient-level mode, FASTA-chunk scatter of netMHCpan, and peptide-sequence dedupe, so a run fits the 6 h target.

**Architecture:** New local modules/scripts only (nothing under `modules/msk/**` is edited; `neoantigen-utils` is not changed in this plan). Peptide FASTA headers are renamed to `V<idx36>_<M|W>` with a sidecar (`peptide_ids.tsv`) that also yields the first collision report; netMHC results are mapped back to the legacy identity before `generate_input.py`. Scatter splits the (optionally deduplicated) peptide list into chunks, runs the unmodified upstream netMHC modules per chunk, and merges. Everything defaults off and sample-level behaviour is unchanged.

**Tech Stack:** Python 3.11 stdlib (+pytest), Nextflow DSL2 + nf-test, a fake netMHCpan (`tests/fixtures/netmhc/fake_netmhcpan.py`) because the real binary is licensed.

**Spec/notes:** `docs/superpowers/notes/2026-12-16-netmhc-id-encoding.md` (decoded legacy scheme, collisions, option B, split/merge byte results, dedupe measurements), `docs/superpowers/notes/2026-12-16-dual-mode-counts-and-netmhc-reuse.md`, `docs/superpowers/notes/2026-12-15-generate-input-multisample-design.md`.

## Global Constraints

- John's decisions (2026-12-16): option B for IDs (sidecar pipeline-side for testing; the real fix, `generateMutFasta` writing the sidecar plus an indexed ID scheme, goes through the proper upstream release later); `chr`-prefixed chromosomes must be accommodated; a non-empty collision report FAILS the run; byte-identity is NOT required, the final computed VALUES (neoantigen quality, Kd, KdWT, R, fitness in `*_input.json`) must match within tolerance; peptide dedupe is important for runtime (target under 6 h end to end); chunk size is a parameter, default 10000 enumerated peptides per job; scatter and dedupe are parameters; multi-transcript mode (`*.altMUT.fa`, `transcript_map.tsv`) is in progress and NOT wired: the merge step must refuse when those files are present.
- netMHCpan truncates names to 15 characters after mapping non `[A-Za-z0-9_-]` to `_`; the new ID format uses 9. Do not rely on duplicate names being tolerated.
- Sample-level (single-sample) default path is untouched when the new params are off; the existing `single_sample_unchanged` stub test and `tests/python` stay green.
- No patient/sample IDs anywhere (synthetic names only). Pushing waits on John.

## Review Focus

1. Two different variants that share a legacy name (e.g. `1KAA_MT_M` for two SNPs ~100 kb apart): the collision report is non-empty and the run FAILS naming the count (N1), never silent.
2. A `chr`-prefixed MAF (`chr22`): MUT and WT names must differ and the union key must treat `chr1` and `1` as the same chromosome (N2).
3. A chunk merge that concatenates out of chunk order, or silently loses a chunk (N3): detected by a row-count assertion against the closed form.
4. Dedupe expansion with a sequence that has no result row, or a result row with no requesting mutation (N4): both raise.
5. Tie-order differences after dedupe must not change the computed values (N0/N4 value comparison).

---

### Task N0: value-equivalence harness

**Files:** Create `bin/compare_input_values.py`, `tests/python/test_compare_input_values.py`

**Interfaces:** Produces `compare_input_values(a: dict, b: dict, rtol: float = 1e-9, atol: float = 1e-12) -> list[str]` (empty list = equal; messages name the field/id but no patient IDs) comparing two `*_input.json` (or annotated) documents on the order-insensitive set of `neoantigens[]` keyed by `id` (quality, Kd, KdWT, R, logC, logA, mutation_id, Gene) and `mutations[]` keyed by `id`; CLI `compare_input_values.py A.json B.json` exits non-zero when any difference is reported.

- [ ] **Step 1:** Tests: `test_identical_documents_equal`, `test_order_of_neoantigens_does_not_matter`, `test_changed_kd_beyond_tolerance_reported`, `test_missing_neoantigen_reported`, `test_duplicate_id_reported` (the legacy collision shows up as a duplicate id), `test_cli_exit_code`.
- [ ] **Step 2:** Run (FAIL), implement, run (PASS); kill check: compare only the first neoantigen → `test_missing_neoantigen_reported` fails.
- [ ] **Step 3:** Commit `test(netmhc): value-equivalence harness for input JSON`.

### Task N1: rename + sidecar + restore + collision report

**Files:** Create `bin/rename_peptide_ids.py`, `bin/restore_peptide_ids.py`, `tests/python/test_peptide_ids.py`, `modules/local/netmhc/{renameids,restoreids}/{main.nf,meta.yml,tests/main.nf.test}`

**Interfaces:** `rename_fasta(fasta_in: str, fasta_out: str, sidecar_out: str) -> dict` (maps each `>legacy_M|_W` header to `V<idx36>_<M|W>` where idx counts distinct (legacy key, variant) in file order; writes the sidecar with columns `new_id, legacy_id, wt_or_mut, window_len` plus any variant columns recoverable from the FASTA header; returns `{n_records, n_collisions}`; a legacy id used by more than one distinct variant (same legacy id, different record sequence/position info) is a collision); `restore_tsv(tsv_in, sidecar, tsv_out) -> int` rewrites the netMHC TSV `Identity`/ID column from `new_id` back to `legacy_id` and returns rows rewritten, raising on any id not in the sidecar; CLI wrappers `rename_peptide_ids.py --fasta F --out-fasta O --sidecar S [--fail-on-collision]` and `restore_peptide_ids.py --tsv T --sidecar S --out O`. `--fail-on-collision` exits non-zero with the count. Module `PEPTIDE_RENAME_IDS(tuple val(meta), path(fasta))` → `fasta`, `sidecar`; `PEPTIDE_RESTORE_IDS(tuple val(meta), path(tsv), path(sidecar))` → `tsv`.

- [ ] **Step 1:** Tests: `test_rename_length_budget_is_9_of_15`, `test_roundtrip_restores_legacy_ids`, `test_two_variants_same_legacy_name_is_collision` (the `1KAA_MT_M` case, synthetic), `test_fail_on_collision_exits_nonzero_with_count`, `test_restore_unknown_id_raises`, `test_chr_prefixed_names_stay_distinct_mut_vs_wt` (Review Focus 2 on the 16-char names), `test_new_ids_unique`.
- [ ] **Step 2:** Run (FAIL), implement, run (PASS); kill check: make rename reuse an index for repeated legacy ids → `test_two_variants_same_legacy_name_is_collision` fails.
- [ ] **Step 3:** Real-binary spot check: run the fake_netmhcpan end to end on a renamed FASTA and restore; and (optional, Docker is up) run the pinned `netmhctools:1.1.1` on a 6-record renamed FASTA and confirm every new id survives (<=15 chars, no truncation).
- [ ] **Step 4:** Commit `feat(netmhc): collision-safe peptide ids with sidecar and restore`.

### Task N2: chr-prefix handling

**Files:** Modify `bin/union_maf.py` (key normalisation + metric `n_chr_prefixed`), `tests/python/test_union_maf.py`; add the same normalisation in `bin/rename_peptide_ids.py` sidecar columns.

- [ ] **Step 1:** Tests: `test_union_chr1_and_1_are_same_variant` (one MAF `chr1`, the other `1` → one union row, not a conflict), `test_union_output_keeps_primary_chromosome_spelling`, `test_mixed_prefix_counted_in_metrics`.
- [ ] **Step 2:** Implement, run, kill check (disable normalisation → the first test fails); commit `feat(multisample): treat chr-prefixed chromosomes as the same variant`.

### Task N3: chunk split + merge subworkflow

**Files:** Create `bin/fake_netmhcpan.py` under `tests/fixtures/netmhc/`, `modules/local/netmhc/{splitpeptides,mergetsv}/…`, `subworkflows/local/netmhc_scatter/{main.nf,tests/main.nf.test}`; modify `nextflow.config`/`nextflow_schema.json` (`netmhc_scatter` false, `netmhc_chunk_size` 10000)

**Interfaces:** `SPLIT_PEPTIDES(tuple val(meta), path(fasta))` → `[meta, chunk_k.fa...]` (chunks by enumerated 9/10-mer count, not record count; each chunk records its index in the file name); `MERGE_NETMHC_TSV(tuple val(meta), path(tsvs, stageAs: 'chunk?/*'))` → merged TSV in chunk-index order per allele block, header once; refuses when `*.altMUT.fa` or `*.transcript_map.tsv` are staged; row-count assertion against the sum of chunk rows. The subworkflow wraps the UNMODIFIED upstream `NETMHCPAN4` module; default DAG (`netmhc_scatter=false`) is unchanged.

- [ ] **Step 1:** Fixture `fake_netmhcpan.py` reproducing the real block layout (allele-outer, deterministic per-(peptide, allele) scores) with a test that naive concatenation differs and per-allele/chunk-ordered merge equals the unsplit run (the note records the real-binary evidence).
- [ ] **Step 2:** nf-tests: `scatter_equals_unsplit` (merged == unsplit on the fake, under the value comparison and raw), `merge_out_of_order_chunks_detected`, `merge_missing_chunk_fails`, `merge_refuses_alt_fasta`, `chunk_size_param_changes_chunk_count`.
- [ ] **Step 3:** Implement; kill check: merge by `groupTuple` arrival order → `merge_out_of_order_chunks_detected` fails; commit `feat(netmhc): optional chunk scatter and merge`.

### Task N4: peptide dedupe (WT first, then MUT)

**Files:** Create `bin/dedupe_peptides.py`, `bin/expand_netmhc.py`, `tests/python/test_dedupe_peptides.py`, module `modules/local/netmhc/{dedupe,expand}`; param `netmhc_dedupe` (`off`|`wt`|`all`, default `off`)

**Interfaces:** `enumerate_unique(fasta, lengths=(9,10), sidecar) -> (unique_peptides: list[str], expansion: list[tuple[new_id, pos, k, seq]])`; `expand(netmhc_pep_output, expansion) -> rows` joins on (allele, sequence), restoring `pos` and `Identity`, raising on any (allele, sequence) key missing or unused, and asserting the closed-form row count (alleles × expansion rows). netMHCpan is run in peptide-list mode (`-p -inptype 1`); results are mapped back to the FASTA-mode layout consumed by `generate_input`; row order within score ties is canonicalised and the equivalence test uses the N0 value comparison, not bytes.

- [ ] **Step 1:** Tests on synthetic FASTAs: `test_wt_dedupe_reduces_unique_peptides`, `test_expand_restores_every_requested_row`, `test_unmatched_sequence_raises`, `test_unused_result_raises`, `test_row_count_closed_form`, `test_dedupe_values_equal_plain_run_under_fake_netmhc` (N0 comparison), `test_mutant_dedupe_off_by_default`.
- [ ] **Step 2:** Run (FAIL), implement; kill check: drop one expansion row → closed-form test fails; commit `feat(netmhc): optional peptide-sequence dedupe`.
- [ ] **Step 3:** Compose with N3 in `subworkflows/local/netmhc_scatter` (dedupe → chunk the unique list → merge per allele → expand); nf-test `dedupe_plus_scatter_equals_plain` on the fake.

### Task N5: patient-level wiring (U3/U4 from the earlier plan)

**Files:** Modify `workflows/neoqual-nf.nf`, `subworkflows/local/multisample_neoedit/main.nf`, `tests/multisample.nf.test`, `tests/fixtures/multisample/s1.maf` (normalise literal `""` cells to empty, fixture-only)

**Interfaces:** consumes `PATIENT_UNION_MAF`, `HLA_CHECK`, `PEPTIDE_RENAME_IDS`/`PEPTIDE_RESTORE_IDS`, the scatter subworkflow. In multisample mode: `HLA_CHECK` runs BEFORE netMHCpan (carry-forward from U5); peptides and netMHCpan run once per patient on the union MAF (`meta.id` = patient key, multisample branch only); every view's `NEOANTIGENUTILS_NEOANTIGENINPUT` gets the union MAF + union netMHC TSVs + that view's `summ.json`; `params.multisample_fail_on_drop` default flips to true once this task lands; collision report non-empty fails the run.

- [ ] **Step 1:** nf-tests: `views_get_union_inputs` (each view's task receives the patient's union MAF and its own view summ), `hla_check_runs_before_netmhc` (a mismatched patient starts no netMHC task), `single_sample_unchanged` still passes, `private_variant_neoantigens_present_in_every_view` (union content) using the stub plus a real-script run on the §3.1 fixtures.
- [ ] **Step 2:** Implement; kill check: feed one view its own per-tumor MAF → the dropped-SSM metric (U6) reports non-zero and `--fail-on-drop` fails it.
- [ ] **Step 3:** Commit `feat(multisample): per-patient union peptides and netMHC; HLA check first`.

### Task N6 (blocked on John: Option A vs B tables)

Per-tumor neoantigen outputs (`called_in_tumor` post-step, per-tumor `neoantigens.tsv`/`per_tumor_counts.tsv`, `neoantigen_load_called`/`NA_Mut_called` columns): design is in `docs/superpowers/notes/2026-12-16-dual-mode-counts-and-netmhc-reuse.md` and the artifact comparison; implementation waits for the table-layout decision.

## Self-review (2026-12-16)

- **Coverage:** John's decisions map to N0 (value gate), N1 (option B, fail on collision), N2 (chr), N3 (chunk param, altMUT refusal), N4 (dedupe WT first), N5 (HLA before netMHC, union inputs). Upstream `generateMutFasta` indexed-ID release is explicitly out of scope.
- **Type consistency:** sidecar columns used by N1 restore are the ones N4 expansion keys on (`new_id`); N3 chunk index file naming is what MERGE sorts by.
- **Proportion:** six tasks, mostly test lists; algorithms only where the interface does not determine them.

## Amendments (2026-12-16, after N1)

- **N1 interface as built** (commit `4961a1e`): `PEPTIDE_RENAME_IDS(tuple val(meta), path(fasta), path(maf))` → `fasta`, `sidecar`, `collisions`, `versions`; the MAF is REQUIRED (the FASTA header cannot reveal a collision when only one of two variants reached the FASTA); id index is the 1-based RECORD ordinal (`V<idx36>_<M|W>`); the module always passes `--fail-on-collision`; bare-integer (multi-transcript) headers and mixed `_M`/`_W` files are refused; both scripts refuse an output that resolves to an input (use `tokenize('/')[-1]` output names with `stageAs`). N3/N4/N5 must follow the same output rule and wire the MAF that `generateMutFasta` actually read.
- **N5 must handle neoSV:** `NETMHCPAN4` concatenates the neoSV FASTA into the same netMHCpan run (`cat ${inputFasta} ${inputSVFasta}`) and `NETMHCSTABANDPAN` feeds it as well. With renaming on and a non-empty SV FASTA, restore fails loudly on SV ids. N5 either (simplest) fails early with a clear message / keeps SV runs on the legacy path, or renames SV FASTAs in a disjoint namespace `S<idx36>_<M|W>` with collision detection against the bedpe ids, restoring through one combined sidecar per side and asserting the new-id sets are disjoint.
- **Expected N0 difference:** after restore, 16-character `chr`-prefixed names reach `generate_input` in full where the legacy path saw truncated, unmatched names, so the value gate will report extra neoantigens for chr-prefixed indels vs the legacy path. This is intended; do not "fix" it.
- **Open for John:** `distinct_sequences` (duplicate MAF rows of one variant, e.g. different transcripts, giving different windows) FAILS the run today; confirm fail vs warn.
- N4 (dedupe) pairs MUT/WT through `legacy_id`, not through `V<idx>`.

### Task N2b: bare chromosome names end to end in patient-level mode (added after the N2 review)

Finding (N2 review, traced in code): PhyloWGS `create_phylowgs_inputs.py` does NOT normalise chromosomes on the MAF path; `is_good_chrom` accepts only bare `1`-`22`, `X`, `Y`, so a `chr`-prefixed MAF row is DROPPED from the PhyloWGS input entirely and surviving ssm names are always bare (`<chrom>_<pos>...`). `generate_input` builds `chrom_pos_dict` keys from the view's own MAF, so a union MAF that keeps the primary's `chr1` spelling would not match bare tree names and would drop those SSMs again.

- Decision (controller): in patient-level mode the union MAF WRITES the normalised (bare, `chr` stripped, `chrM`/`M` → `MT`) chromosome in every row (the union key already normalises); a small module `MAF_NORMALISE_CHROM` (`bin/normalise_maf_chrom.py`, stdlib) normalises each PER-TUMOR MAF before `PHYLOWGS_CREATEINPUTMULTI`, with a counted metric `n_chr_prefixed` and a loud error if normalisation makes two rows collide on the same key with different annotation. The sample-level (single-sample) path is NOT changed here (a pre-existing risk for chr-prefixed production MAFs; reported to John).
- Interfaces: `normalise_maf(path_in, path_out) -> dict` (`n_rows`, `n_chr_prefixed`, `n_key_collisions`); module `MAF_NORMALISE_CHROM(tuple val(meta), path(maf))` → `maf`, `metrics`, `versions` (output name distinct from the input name).
- [ ] **Step 1:** Tests: `test_chr_prefix_stripped_in_all_rows`, `test_bare_maf_unchanged_bytes`, `test_chrM_becomes_MT`, `test_key_collision_with_different_annotation_raises`, `test_union_output_chromosome_is_bare` (replaces `test_union_output_keeps_primary_chromosome_spelling`: update that test and meta.yml text), `test_phylowgs_would_keep_normalised_rows` (assert every output chromosome matches PhyloWGS `is_good_chrom`'s accepted set, except MT which PhyloWGS excludes by design).
- [ ] **Step 2:** Run (FAIL), implement, run (PASS); kill check: skip normalisation of the output → `test_union_output_chromosome_is_bare` fails. Commit `feat(multisample): bare chromosome names for PhyloWGS and the union MAF`.

- **N5 must (from the N2b review):** peptides (GENERATE_MUTATED_PEPTIDES) and netMHCpan run on the UNION MAF, which writes bare chromosomes (N2b), and every view's generate_input receives that same union MAF, so legacy ids agree between the peptide step and generate_input. Until N5 lands, multisample mode still feeds the peptide step the RAW per-tumor MAF while generate_input gets the normalised one, so chr-prefixed MAFs can mismatch there (interim, unreleased). N5 adds an end-to-end test with a chr-prefixed MAF.
- **N2b minors deferred:** same-annotation key collisions after normalisation are kept as duplicate rows (compare against ALL rows seen for the key, include read counts, repurpose `n_key_collisions` to count tolerated duplicates); trailing blank line dropped; default publishDir writes `<outdir>/<tumorid>/maf/`.

### Task N4b: peptide-list route in the scatter subworkflow (dedupe composition; was N4 Step 3)

Why: the upstream `NETMHCPAN4` module hard-codes FASTA mode (`-inptype 0`, `-l 9,10`, `cat ${inputFasta} ${inputSVFasta}`), so dedupe (peptide-list mode `-p -inptype 1`) needs a LOCAL module wrapping the same container/binary (`netmhctools:1.1.1`; mirror modules/msk/netmhcpan4/main.nf flags and environment exactly; nothing under modules/msk is edited; the upstream change goes through the proper release path later).

**Files:** Create `modules/local/netmhc/netmhcpanpep/{main.nf,meta.yml,tests/main.nf.test}`, `bin/split_peplist.py` + `tests/python/test_split_peplist.py` (line-count split of `unique.pep`, zero-padded chunk index, manifest; merge reuses `bin/merge_netmhc_tsv.py` if its row-count/ordering contract can cover peptide-list outputs, otherwise a sibling), extend `tests/fixtures/netmhc/fake_netmhcpan.py` with `-p`/`-inptype 1` mode; modify `subworkflows/local/netmhc_scatter/{main.nf,tests/main.nf.test}`; param `netmhc_dedupe` (`off|wt|all`, already in nextflow.config) is consumed ONLY inside the scatter subworkflow.
**Interfaces:** with `netmhc_dedupe` = `wt` (or `all`), the WT (and MUT for `all`) FASTA goes: `PEPTIDE_DEDUPE` → `unique.pep` → split by lines (chunk size = `params.netmhc_chunk_size` peptides, same param) → `NETMHCPANPEP` per chunk (real flags from the upstream module, all alleles in one `-a`) → merge per allele → `PEPTIDE_EXPAND` (with `--alleles` from the pipeline HLA string, canonical allele forms matched against the real result header spelling `HLA-A*02:01`) → the same formatted TSV the unsplit route produces; MUT stays on the plain (scatter or unsplit) route when `netmhc_dedupe = wt`. neoSV FASTA: unchanged route (never deduped; refuse `all`/`wt` dedupe when the SV FASTA is non-empty ONLY if it would otherwise corrupt SV rows — decide and test).
- [ ] **Step 1:** REAL-binary probe first (Docker up; `netmhctools:1.1.1`; amd64 under qemu): a peptide list containing an `X` peptide (and a `*`-free list) through `-p -inptype 1`: does it accept and score `X` exactly as in FASTA mode (the N4 review found this unverified)? Commit the probe as `tests/fixtures/netmhc/real_probe_pep/` with commands + md5s in `docs/superpowers/notes/2026-12-16-netmhc-scatter-evidence.md` (append). If peptide-list mode rejects/skips `X`, STOP and report (dedupe must then exclude X peptides or fall back to FASTA mode for them).
- [ ] **Step 2:** Tests: `peplist_split_chunks_cover_all_lines_in_order`, `dedupe_scatter_equals_plain_values_on_fake` (N0 comparator on `*_input.json`-level values AND row-set equality of the formatted TSV), `dedupe_off_route_unchanged`, `wt_mode_leaves_mut_on_plain_route`, `expand_allele_spelling_matches_real_header` (use the real probe header `HLA-A*02:01` vs the pipeline HLA string `HLA-A02:01`), `x_peptide_roundtrip` (real probe).
- [ ] **Step 3:** One real-binary end-to-end check: plain FASTA run vs dedupe+scatter+expand on the note's fixtures — row sets equal on all 16 columns, WTdict first-row affinity equal; commit evidence. Commit `feat(netmhc): peptide-list dedupe route in the scatter subworkflow`.
