# generate_input.py for the multisample (joint-tree) pipeline — evaluation and design

> **Status (2026-12-18):** historical evidence. NeoantigenEditing steps 3-4 (`NEOEDIT_PAIR`, `bin/neoedit_pair.py`, `*.step4.json`, `neoedit_step4.tsv`, `neoedit_pairs.tsv`, `*.step3_clones.tsv`, `tilde_x`) and the imputed-sites counter were removed by `docs/superpowers/specs/2026-12-17-gbcms-genotyped-maf-amendment.md` (Rulings 1, 2, 7); references to them below describe the code as it was when this note was written. The joint PhyloWGS input is now built from GBCMS-genotyped per-tumor MAFs, not from imputed absent variants.

Date: 2026-12-15. Branch `feat/multisample-neoedit`. **Evaluation + design only**: no
production code changed, nothing in `neoantigen-utils` touched.

Companion notes: `2026-12-15-dropped-ssm-and-effective-n.md` (what the drop costs
downstream), `2026-12-15-multisample-neoedit-design.md` §5.2 / §7 risk 6 (the spec this
revises), `2026-12-15-go-write-results-s2.md`.

## 0. Summary

The joint fit produces one tree per patient over the **union** of mutation sites; each
tumor view currently gets its **own** MAF, so `_collect_clone_mutations` silently drops
every joint SSM private to another tumor. Measured consequence: the same clone of the
same tree gets different mutation content, different TMB and different fitness in
different views, and `Effective_N` moves by ~2x.

**The fix needs no neoantigen-utils release.** Feeding each view the patient's union MAF
and the patient's union netMHCpan TSVs makes `dropped` = 0 and clone content byte-identical
across views, with only `X`/`x` differing — verified end to end on a synthetic joint
fixture with the pinned 1.6.1 source (§3). The only pipeline change is **which** MAF and
netMHC TSVs the existing module is handed; `generate_input.py`, the module and the
container are unchanged. The refactor John asked for (shared code between a single-sample
and a multisample entry point) therefore becomes an independent cleanup, not a blocker —
and upstream has already done half of it (1.6.2 extracted `parse_maf_mutations` and
`find_most_similar_string` out of `main`).

Versions read: `1.6.1` (pinned in `modules/msk/neoantigenutils/neoantigeninput/main.nf`,
md5 `b7f397c6…`), `1.6.2` == `1.6.3` for this file (md5 `478097df…`), and `origin/main`
(== 1.6.3). The dev checkout's local `main` is behind `origin/main` and still equals 1.6.1.

## 1. Function map — `generate_input.py` (line numbers from tag 1.6.1)

Container: `neoantigen-utils-base:1.6.1`. "SS" = carries a single-sample assumption.

| Function | Lines | Role | Single-sample / MAF assumption | Pure vs I/O |
|---|---|---|---|---|
| `compute_purity` | 32–63 | Σ of root children's `cellular_prevalence[0]`; raises on 0 or on structure/populations disagreement | **SS**: hardcoded `[0]`. Works on a joint summ only because `PHYLOWGS_SELECTVIEW` rewrote every per-sample list to `[cp[i]]` | pure |
| `convert_polysolver_hla` | 66–85 | one POLYSOLVER allele → `A*02:01` | none | pure |
| `read_maf` | 88–102 | MAF → DataFrame, skipping leading `#` lines | none | I/O |
| `select_top_trees` | 105–124 | top `n` tree keys by descending `llh` | none. `llh` is the **joint** likelihood, so every view of a patient gets the same trees in the same order — the property NEOEDIT_PAIR's contract check relies on | pure |
| `_assign_frequencies` | 127–161 | `X = cp[0]/purity` (root pinned 1.0), `x = X − Σ child X`, `new_x = 0` | **SS**: hardcoded `[0]`, same as `compute_purity`. **This is the only genuinely per-view quantity in the whole file** | pure |
| `_collect_clone_mutations` | 164–204 | maps a clone's PhyloWGS ssm names → MAF mutation ids via `chrom_pos_dict` | **The defect.** `try/except Exception` per ssm, `print` to stdout, returns a short list; a clone whose whole set is missing returns `[]` and still carries its real `X` | pure |
| `build_topology` | 207–247 | recursive topology dict; root (`start`) carries no mutations | inherits both above | pure |
| `main` | 250–813 | everything else (below) | — | I/O |
| ↳ load summ/muts | 252–258 | `summ.json`, `muts.json` | — | I/O |
| ↳ MAF mutation tables | 267–431 | builds `chrom_pos_dict` (ssm-name → record), `mutation_list` (output `mutations`), `mutation_dict` (`makeID` → ssm-name key) for `SNP/DNP/TNP/DEL/INS` only | **MAF == the MAF used for PhyloWGS.** `chrom_pos_dict` keys *are* the PhyloWGS ssm names, so a joint ssm absent from this MAF is unresolvable. Extracted as `parse_maf_mutations` in 1.6.2 | pure after `read_maf` |
| ↳ tree loop | 433–455 | per selected tree: open `"./" + args.tree_directory + "/" + tree + ".json"`, purity, topology, `score = llh` | `"./"` prefix forces the tree dir to be **relative to cwd** (an absolute `--tree_directory` fails; the module happens to pass a relative name) | I/O |
| ↳ HLA | 461–469 | POLYSOLVER winners → `HLA_genes` | per-tumor file, but germline → identical across a patient's tumors | I/O |
| ↳ status/OS/PFS | 471–489 | hardcoded zeros (`--patient_data_file` is a no-op stub) | none | — |
| ↳ ensembl/netMHC load | 491–498 | `bedpe_load`, `ensembl_load`, `pd.read_csv` of both netMHC TSVs | `ensembl_load` is called **unconditionally** even when no frameshift exists | I/O |
| ↳ `find_first_difference_index` | 500–506 | nested helper, mutated position | none | pure |
| ↳ WT table | 508–585 | `WTdict` keyed by `<stem>_<len>_<mhc>_<pos>` and a position-free fallback | none | pure |
| ↳ `find_most_similar_string` | 587–623 | pairwise2 best/second-best WT peptide | none. Module-level + `score_only=True` in 1.6.2 | pure |
| ↳ MUT loop | 624–809 | neoantigen records: WT match, mutated position, NMD, `Kd`/`KdWT` | **Hard dependency MAF ⊇ netMHC TSV**: `mutation_dict[row_MUT_identity]` at line 742 raises `KeyError` for a netMHC row whose mutation is not in the MAF (verified, §3 run F) | pure + pyensembl |
| ↳ write | 811–813 | `<patient_id>_<id>_input.json` | — | I/O |
| `trim_id` | 816–822 | `_M_`/`_V_` suffix normalisation | none | pure |
| `makeID` | 825–922 | MAF row → encoded FASTA/netMHC identity | none (position+allele+class only; no sample field) | pure |
| `VariantCallingFormat`/`BedpeFormat`/`bedpe_load`/`makeID_bedpe` | 925–1088 | SV path | none | mixed |
| NMD block: `get_exon_range`, `get_longest_transcript`, `get_transcript`, `ensembl_load`, `get_exons_from_transcriptID`, `_strip_transcript_version`, `_exon_len`, `_spliced_offset`, `_locate_exon`, `extract_nmd_features`, `classify_nmd`, `_get_transcript_model`, `determine_NMD` | 1091–1358 | NMDetective-B on the MAF's `Feature` transcript | per-mutation only; `Feature` must be present and consistent | pure except `ensembl_load`/`_get_transcript_model` |
| `_non_negative_int`, `parse_args`, `console`, `__main__` | 1362–1461 | CLI | — | I/O |

### 1.1 Inputs, and what each is used for

| Input | CLI | Used for | Per view or per patient? |
|---|---|---|---|
| MAF | `--maf_file` | the three mutation tables; `mutations[]`; gene; `Feature` transcript for NMD | **today per tumor; should be per patient (union)** |
| summ.json | `--summary_file` | `trees[*].llh` (tree choice + `score`), `structure`, `populations[*].cellular_prevalence[0]` (purity, `X`) | **per view** (written by `PHYLOWGS_SELECTVIEW`) |
| muts.json | `--mutation_file` | `ssms[<id>].name` → the `chrom_pos_ref_alt` key | per patient (joint, already shared) |
| mutass tree dir | `--tree_directory` | `mut_assignments[<clone>].ssms` | per patient (joint, already shared) |
| netMHCpan MUT/WT TSV | `--netMHCpan_{MUT,WT}_input` | `neoantigens[]`: sequence, WT sequence, `Kd`, `KdWT`, mutated position, NMD | **today per tumor; should be per patient (union)** |
| HLA (POLYSOLVER winners) | `--HLA_genes` | `HLA_genes[]` | germline ⇒ per patient already, whichever tumor's file is used |
| GTF + cDNA | `--gtf-file/--cdna-file` | pyensembl `Genome` for NMD | per run, global |
| `--top_n_trees` | 5 via `conf/modules.config:108` | tree subset | per patient (joint `llh`) |
| `--kD_cutoff` | `params.kd_cutoff` | neoantigen filter | global |

**Confirmed**: purity and all clone frequencies come **only** from `summ.json`. The MAF
carries no frequency information into `generate_input`; `t_ref_count`, `t_alt_count`,
`t_depth`, `Tumor_Sample_Barcode` are **never read** by it. (Grep of the file: the only
MAF columns touched are `Variant_Type`, `Variant_Classification`, `Chromosome`,
`Start_Position`, `Reference_Allele`, `Tumor_Seq_Allele2`, `Hugo_Symbol`, `Feature`.)

### 1.2 ID chain, MAF row ↔ PhyloWGS ssm ↔ netMHC row

```
MAF row ──makeID()──────────────► "1KIP_MT_M"  = netMHC Identity (MUT); WT = stem + "_W"
        └─chrom_pos_ref_alt key ─► muts.json ssms[*].name  ─► mut_assignments ssms ─► clone_mutations
                                   (= chrom_pos_dict key)      (chrom_pos_dict[...]["id"])
```
- SNP/DNP/TNP: key and id are both `chrom_pos_ref_alt`.
- INS: `chrom_<pos>_I_<alt>`.
- DEL in **1.6.1**: `chrom_pos_dict` **key** uses `Start_Position − 1` (matching PhyloWGS)
  while its `"id"` uses `Start_Position`; `mutation_dict[makeID]` points at the key, and
  line 799 writes `mutation_id = mutation_dict[...]` — i.e. the **key**, off by one from
  the `mutations[]` id. `compute_fitness` attaches neoantigens to clones by that id, so in
  1.6.1 every deletion neoantigen fails to attach. **1.6.2 fixes this** (`neoantigen_mutation_id`,
  commit `a3f0c93`, which dereferences `chrom_pos_dict[...]["id"]`). This is a real
  correctness bug in the pinned version, independent of multisample, and it is the one
  reason to consider a container bump (§5.3).

### 1.3 Everything that is single-sample-specific

1. `cellular_prevalence[0]` in `compute_purity` and `_assign_frequencies` (2 call sites).
   Already neutralised by `PHYLOWGS_SELECTVIEW`; a `--sample_index` flag would make the
   view step unnecessary but is **not** required.
2. The implicit contract **MAF == the MAF PhyloWGS was built from**. Violated by design in
   multisample mode. This is the whole problem; §2 is the fix.
3. The implicit contract **MAF ⊇ netMHC TSVs** (line 742 `KeyError`). Unchanged by the
   fix as long as MAF and netMHC TSVs are swapped to the union **together**.
4. Nothing else. `select_top_trees`, `makeID`, the WT/MUT matcher and the NMD block are
   sample-agnostic; the output's `id`/`patient`/`cohort` are pure labels.

## 2. Design

### 2.1 Union MAF — specification

One union MAF per patient (per `meta.patient`), consumed by **`GENERATE_MUTATED_PEPTIDES`
and `NEOANTIGENUTILS_NEOANTIGENINPUT` only**. It is **not** fed to PhyloWGS:
`PHYLOWGS_CREATEINPUTMULTI` keeps taking the per-tumor MAFs (it needs per-tumor
`t_ref_count`/`t_alt_count`/depth to build the S-column `ssm_data.txt`, and it already does
its own union + imputation). So the union MAF's read-count columns are never read by
anything; they are carried for format compatibility only.

**Variant key** (must match what `generate_input` builds, so the union collapses exactly
the rows PhyloWGS collapsed): `Chromosome`, `Start_Position`, `Reference_Allele`,
`Tumor_Seq_Allele2`, `Variant_Type`. Rows agreeing on that key are the same variant.

**Columns that must agree across tumors for the same key** — because they change
downstream output:

| Column | Consumer | If tumors disagree |
|---|---|---|
| `Hugo_Symbol` | `mutations[].gene`, `neoantigens[].Gene`, driver-gene fitness `F_P` | **must agree**; disagreement ⇒ different `F_P` per view |
| `Variant_Classification` | `missense` flag (→ `TMB`), `makeID` class letter, peptide generation | **must agree**; also decides whether the variant yields peptides at all |
| `Variant_Type` | which ID form is built | **must agree** (part of the key) |
| `Feature` / `Transcript_ID` | NMD transcript, `generateMutFasta` peptide windows | **must agree**; disagreement ⇒ different peptides/NMD per view |
| `HGVSc`, `HGVSp_Short`, `Protein_position`, `Amino_acids` | `generateMutFasta` | **must agree** |
| `Additional_Transcripts` | `generateMutFasta --multi_transcript` | should agree |
| `t_ref_count`, `t_alt_count`, `t_depth`, `n_*` | nothing on this path | free |
| `Tumor_Sample_Barcode` | nothing on this path (`generateMutFasta --sample_id` is used only to **name outputs**, verified: it never filters rows) | free; write the patient key |
| `FILTER` | nothing here (CREATEINPUTMULTI applies it to its own copies) | free |

**Build rule (my call):** group rows by the variant key; take the row from the
**lowest-`order` tumor that called the variant** (primary wins) as the representative;
rewrite `Tumor_Sample_Barcode` to the patient key; **compare** every must-agree column
across the other tumors' rows for that key and **fail with a count** if any differs.
Rationale: the annotation columns are produced by the same Genome Nexus/VEP run per cohort,
so disagreement means something is wrong (different VEP version or different canonical
transcript choice) and should not be averaged away. Report, don't guess.

- **A variant called in one tumor only**: included unchanged. It is a real union site; the
  joint tree already carries it (CREATEINPUTMULTI imputes alt = 0 for the tumors that did
  not call it), and its neoantigens must be present in every view for clone content to be
  view-independent. Count these per patient (`n_private_<tumor>`).
- **Multi-allelic / multi-transcript duplicates**: rows that share chrom/pos/ref but differ
  in alt are different keys and both survive — same as today.
- **Metric to emit**: `n_variants_union`, `n_variants_per_tumor`, `n_private_per_tumor`,
  `n_annotation_conflicts` (→ non-zero exit if > 0, see §5.4).

**Where it is built (my call):** a **new local module** `modules/local/maf/union` running a
new `bin/union_maf.py`, keyed by patient, placed in `MULTISAMPLE_INPUT` (or at the top of
`MULTISAMPLE_NEOEDIT`) so its output feeds both `GENERATE_MUTATED_PEPTIDES` and
`NEOANTIGENUTILS_NEOANTIGENINPUT`. Reasons: `msk/` modules live upstream in
`mskcc-omics-workflows/modules` and must not be edited here (the Task 6 review already
reverted such edits); `CREATEINPUTMULTI` is the wrong home because PhyloWGS's own union is
a different artifact (filtered, imputed, read-count-bearing) and we must not couple the two;
and putting it in the peptide step would hide it from the `generate_input` call.
Container: anything with pandas — reuse `neoantigen-utils-base:1.6.1`, or none at all if
`bin/union_maf.py` is written with `csv` only (preferred: no new image, runs in the
pipeline's base container).

### 2.2 Pipeline changes

Scope: **multisample mode only**. Single-sample must stay byte-identical.

| Step | File | Change |
|---|---|---|
| Union MAF | `modules/local/maf/union/main.nf` (new), `bin/union_maf.py` (new) | per patient, from `ch_tumors` MAFs ordered by `meta.idx` |
| Peptides | `workflows/neoqual-nf.nf` ~L57–69 | in multisample mode feed `GENERATE_MUTATED_PEPTIDES` **one union row per patient** instead of one row per tumor. Subworkflow and modules unchanged; `meta.id` becomes the patient key |
| netMHCpan | `workflows/neoqual-nf.nf` ~L113–129 | unchanged code; it simply now runs once per patient. **Large win**: S× fewer netMHCpan jobs, each ~union-sized |
| HLA | `workflows/neoqual-nf.nf`, `MULTISAMPLE_INPUT` | HLA is germline ⇒ identical across a patient's tumors. Today each tumor's `hla_file` is passed separately. Take the primary tumor's file as the patient's, and **assert** the other tumors' `GENERATEHLASTRING` output matches (cheap: compare file contents). Do **not** union alleles — a union of genuinely differing POLYSOLVER calls would invent a genotype. A mismatch means a sample-swap or a failed POLYSOLVER run and must fail loudly |
| Neoantigen input | `subworkflows/local/multisample_neoedit/main.nf` L111–134 | `ch_input_assembled` joins the union MAF + union netMHC TSVs **by patient** instead of by `sample_id`; it keeps joining `PHYLOWGS_SELECTVIEW.out.summ` and the joint `muts`/`mutass` **by view**. The module call, container and `ext.args` are unchanged |
| Metric | `subworkflows/local/multisample_neoedit/main.nf` | replace the `n_empty_clones_*` TMB-based columns (shown wrong in `…dropped-ssm-and-effective-n.md` §A2) with the artifact-based metric of §A3 computed from `*_input.json` + the view `summ.json`, and assert `n_ssm_dropped == 0` |
| `NEOANTIGEN_EDITING`, `NEOEDIT_PAIR` | — | unchanged (they consume `*_input.json`) |
| `CONVERTANNOTJSON` | — | still not wired in multisample mode (pre-existing gap; out of scope) |
| `PHYLOWGS_*` | — | unchanged; still per-tumor MAFs |
| Docs | `docs/superpowers/specs/2026-12-15-multisample-neoedit-design.md` §5.2, §5.3, §7 risk 6 | §5.2 "Inputs per view: that tumor's MAF … netMHC TSVs" becomes "the patient's union MAF and union netMHC TSVs"; risk 6 is retired (no longer relies on tolerance); §5.3 column list updated |

**Nothing else consumes the per-tumor MAF on this path.** Checked: no TMB is computed
pipeline-side (TMB is written by `compute_fitness`); NMD is computed inside
`generate_input` from the MAF's `Feature`; there is no expression/RNA step in this
pipeline's multisample branch (`annotate_rna.py` exists in neoantigen-utils but is not
called by `neoqual-nf.nf`).

**Consequence to state plainly:** peptides and netMHCpan predictions become a property of
the *patient*, not the tumor. A per-tumor "neoantigen burden" read off these artifacts
would now be a union burden. Nothing in steps 3/4 reads it that way (burden enters only
through clone `TMB`, which is what we *want* to be view-independent), but any report that
counted `neoantigens[]` per tumor must be re-read as per patient.

### 2.3 Refactor proposal (independent of the fix)

Target layout in `neoantigen-utils`, built on what 1.6.2 already extracted:

```
src/neoantigen_utils/
  generate_input/
    __init__.py
    mutations.py   # parse_maf_mutations, makeID, trim_id, neoantigen_mutation_id   [pure]
    topology.py    # compute_purity, select_top_trees, _assign_frequencies,
                   # _collect_clone_mutations, build_topology, build_sample_trees  [pure]
    neoantigens.py # WT table, find_most_similar_string, find_first_difference_index,
                   # the MUT loop as build_neoantigens(...)                        [pure]
    nmd.py         # the whole 1091-1358 block                                      [pure]
    hla.py         # convert_polysolver_hla, read_hla_file
    io.py          # read_maf, load_summ, load_muts, load_tree, write_output
    cli.py         # parse_args (single-sample), main()
  generate_input.py          # thin shim re-exporting every public name (import compat)
```

- `build_sample_trees(summ, muts, tree_dir, chrom_pos_dict, top_n, sample_index=0)` is the
  one function both entry points call; `sample_index` replaces the hardcoded `[0]` and
  defaults to 0, making single-sample behaviour identical by construction.
- **CLI**: keep `generate_input.py` as the only entry point and add `--sample_index N`
  (default 0). *My call*: a flag, not a second script. A separate
  `generate_input_multi.py` would duplicate ~30 CLI arguments, need its own console entry,
  its own container PATH and its own tests, to express one integer — and with the union-MAF
  design the multisample case is otherwise argument-identical to the single-sample case.
  `--multisample` as a boolean is worse still: it would have to mean "index 0 of a joint
  file", which is what index 0 already means.
- Migration order, **single-sample output byte-identical at every step**:
  1. **Golden files first.** Freeze the current `*_input.json` for ≥2 real single-sample
     inputs (one with a DEL and a frameshift, one SNP-only) plus the synthetic fixture of
     §3, as `tests/golden/`. Add a test that runs `main()` and compares the JSON **byte for
     byte** (`json.dump(..., indent=1)` is stable). Kill-check it by perturbing one
     `cellular_prevalence` and confirming the test fails.
  2. Move the pure blocks out of `main()` one module at a time, re-exporting from
     `generate_input.py`; golden test green after each move. (1.6.2 already did steps for
     `parse_maf_mutations` and `find_most_similar_string` — carry those, don't redo.)
  3. Introduce `sample_index` as a keyword with default 0 threaded through
     `compute_purity`/`_assign_frequencies`/`build_sample_trees`; golden test green.
  4. Add `--sample_index` to the CLI; add a joint-summ test asserting index 1 reproduces
     what `select_sample_view.py --index 1` + index 0 produces.
  5. Add the hard-failure guard of §5.4 behind a flag defaulting to today's behaviour;
     flip the default in a later major.

## 3. Experiment

Local, synthetic, no patient data. Docker runs amd64 under Rancher Desktop; the
`neoantigen-utils-base:1.6.1` image segfaults on `import pandas` under qemu (prior note),
so the **pinned 1.6.1 source** was run in a scratch venv instead. The
`neoantigen-editing:1.1` image *does* work under qemu and was used for `compute_fitness`.

Fixture (`/private/tmp/claude-597246454/s/367117322465/scratchpad/exp/mkexp.py`): 27 joint
SSMs, clones 0(germline)→1→{2,3} with 10/14/3 SSMs, 3 trees, 2 samples. Per-tumor MAFs each
lack 3 sites the other has — view 1 lacks 3 of clone 2's (partial clone), view 2 lacks
clone 3's whole set (emptied clone). Views built with the pipeline's own
`bin/select_sample_view.py`. netMHCpan TSVs synthesised per variant set with Identities from
the pinned `makeID`. Runner: `exp/run_main.py` calls the pinned `main()` unmodified; the
only stub is `ensembl_load()` (called unconditionally at line 496, but its return value is
dereferenced only inside `determine_NMD`, which a missense-SNP-only fixture never reaches).

Commands:

```
S=/private/tmp/claude-597246454/s/367117322465/scratchpad
NU_SRC=$S/nu161/src NU_GI=$S/nu161/src/neoantigen_utils/generate_input.py \
  $S/venv_nu/bin/python -I mkexp.py .
$S/venv_nu/bin/python -I <worktree>/bin/select_sample_view.py \
  --summ summ_joint.json --index 0 --out view1.summ.json      # and --index 1 -> view2
# per run (cwd = out/<tag>, trees/ symlinked because main() prefixes "./"):
$S/venv_nu/bin/python -I ../../run_main.py --maf_file <maf> --summary_file <view summ> \
  --mutation_file muts.json --tree_directory trees --HLA_genes hla.txt \
  --netMHCpan_MUT_input <net>.net_mut.tsv --netMHCpan_WT_input <net>.net_wt.tsv \
  --id <tag> --patient_id SYNTH --cohort SYNTH --top_n_trees 5
docker run --rm -v $S/exp:/w -w /w ghcr.io/mskcc-omics-workflows/neoantigen-editing:1.1 \
  compute_fitness.py --alignment align.tsv --sample_file cf/<tag>.json --kd_cutoff_fitness 500
$S/venv_nu/bin/python -I cmp.py
```

### 3.1 `generate_input` output (top tree of 3; all 3 trees agree)

| Run | MAF | netMHC | `mutations` | `neoantigens` | clone_mutations 0/1/2/3 | X 0/1/2/3 | log |
|---|---|---|---|---|---|---|---|
| A | v1 own (24) | v1 | 24 | 24 | 0 / 10 / **11** / 3 | 1.0 / 1.0 / 0.625 / 0.275 | `Clone 2: dropped 3 of 14` ×3 trees |
| B | v2 own (24) | v2 | 24 | 24 | 0 / 10 / 14 / **0** | 1.0 / 1.0 / 0.1714 / 0.6571 | `Clone 3: dropped 3 of 3` ×3 trees |
| C | **union (27)** | union | 27 | 27 | 0 / 10 / 14 / 3 | 1.0 / 1.0 / 0.625 / 0.275 | *(no drops)* |
| D | **union (27)** | union | 27 | 27 | 0 / 10 / 14 / 3 | 1.0 / 1.0 / 0.1714 / 0.6571 | *(no drops)* |
| E | union + **5 extra rows absent from the tree** (32) | union | 32 | 27 | 0 / 10 / 14 / 3 | 1.0 / 1.0 / 0.625 / 0.275 | *(no drops)* |

Dropped metric (§A3 of the companion note), top tree:

| Run | n_ssm_joint | n_ssm_kept | n_ssm_dropped | frac | emptied | partial |
|---|---|---|---|---|---|---|
| A | 27 | 24 | 3 | 0.1111 | 0 | 1 |
| B | 27 | 24 | 3 | 0.1111 | **1** | 0 |
| **C** | 27 | **27** | **0** | 0.0 | 0 | 0 |
| **D** | 27 | **27** | **0** | 0.0 | 0 | 0 |
| **E** | 27 | **27** | **0** | 0.0 | 0 | 0 |

Cross-view identity, C vs D, **all 3 trees**: clone id sets equal ✓, `clone_mutations`
identical ✓, `score` (llh) equal ✓, `X` differs ✓. `mutations[]` identical ✓,
`neoantigens[]` identical ✓, `HLA_genes` identical ✓.

Extra rows harmless, C vs E, all 3 trees: `clone_mutations` identical ✓, `X` identical ✓,
`neoantigens[]` identical ✓; `mutations[]` grows from 27 to 32 by exactly the 5 extra ids
(`1_1123300_C_T` … `1_1123848_C_T`). **Extra MAF rows not present in the tree are inert**
apart from appearing in `mutations[]` (where `compute_fitness` uses them only for
`mark_missense_mutations`/`mark_driver_gene_mutations` lookups keyed by id).

Two further findings from the same runs:

- **F** (per-tumor MAF **+** union netMHC TSVs, i.e. swapping only the netMHC files):
  `KeyError: '1KER_MT_M'` at `generate_input.py:742`, **exit 1**. The MAF must be a
  superset of the netMHC TSVs — MAF and TSVs must be switched to the union *together*.
- **G** (union MAF **+** per-tumor netMHC TSVs): exits 0 with `mutations` 27 but
  `neoantigens` 24. Clone content would be identical across views but `F_I` would not, so
  this half-measure does not solve the problem either.

### 3.2 After the real `compute_fitness` (container `neoantigen-editing:1.1`)

Top tree, per clone (`F_P` is 0 throughout because the fixture's gene names are not in the
driver list — the driver path is exercised structurally, not numerically):

| clone | A own primary | B own later | C union primary | D union later |
|---|---|---|---|---|
| 0 | TMB 0, F_I 0 | TMB 0, F_I 0 | TMB 0, F_I 0 | TMB 0, F_I 0 |
| 1 | TMB 10, F_I −2.781 | TMB 10, −2.781 | TMB 10, −2.781 | TMB 10, −2.781 |
| 2 | TMB **21** | TMB **24** | TMB 24 | TMB 24 |
| 3 | TMB **13**, X 0.275 | TMB **10**, X 0.6571 | TMB 13, X 0.275 | TMB 13, X **0.6571** |

- Union views: `TMB`, `F_I`, `F_P` **identical across views for every clone**, `X` differs. ✓
- Own-MAF views: `TMB` **not** identical across views (clone 2: 21 vs 24; clone 3: 13 vs 10). ✗
- `Effective_N`: A 1292.34 vs C 1234.63 (primary); B **2701.83** vs D **1321.45** (later) —
  the 2.04× inflation the companion note measured, removed by the union MAF.

Everything the union fixes is therefore confirmed end to end with the pinned source and the
real fitness code, and **no `generate_input.py` change was needed to get there**.

## 4. Follow-up plan — proposed Task list (small, TDD-able)

Pipeline repo `neoantigen_reporun` / this worktree unless stated.

| T | Task | Test first | Touches |
|---|---|---|---|
| U1 | `bin/union_maf.py`: union N MAFs by (chrom,pos,ref,alt,type); primary-wins representative; **raise** on must-agree column conflicts with a count; emit `union_metrics.tsv` | pytest: 2-MAF union; private variant kept; conflicting `Hugo_Symbol` raises; conflicting `t_alt_count` does **not**; zero-overlap input; a MAF with 0 data rows raises | new `bin/`, `tests/python/` |
| U2 | `modules/local/maf/union` wrapping U1 | nf-test stub + one real run on `tests/fixtures/multisample/{s1,s2,s3}.maf` | new module |
| U3 | Wire union MAF + per-patient peptides/netMHCpan in `workflows/neoqual-nf.nf` (multisample branch only) | nf-test: multisample stub graph; **single-sample snapshot unchanged** (the existing `single_sample_unchanged` test is the gate) | `workflows/neoqual-nf.nf` |
| U4 | Rejoin `ch_input_assembled` by patient for MAF + netMHC, by view for summ/muts/mutass | nf-test stub asserting each view's task gets the union MAF and its own view summ | `subworkflows/local/multisample_neoedit/main.nf` |
| U5 | HLA consistency assert per patient (primary's file wins; mismatch fails with a count) | pytest/nf-test: identical files pass, one differing allele fails | `MULTISAMPLE_INPUT` or a tiny local module |
| U6 | Replace `n_empty_clones_*` with the artifact-based dropped metric (`n_ssm_joint`, `n_ssm_kept`, `n_ssm_dropped`, `frac_ssm_dropped`, `n_clones_emptied`, `n_clones_partial`) and **fail the view when `n_ssm_dropped > 0`** | pytest on the §3 fixture: A→3/1 partial, B→3/1 emptied, C/D→0; kill-check with a deliberately truncated MAF | `bin/neoedit_pair.py` or a new `bin/view_ssm_metrics.py`, `subworkflows/local/multisample_neoedit/main.nf` |
| U7 | Spec + docs update (§5.2, §5.3, §7 risk 6 retired; `count_empty_clones` docstring at `bin/neoedit_pair.py:260` corrected) | — | `docs/superpowers/specs/…` |
| U8 | *(neoantigen-utils, separate PR, not blocking)* golden-file harness then the §2.3 module split + `--sample_index` | byte-identical golden `*_input.json`, kill-checked | `neoantigen-utils` |

Tasks of the **existing** plan that change: Task 6's `ch_input_assembled` wiring (→ U4),
Task 6's `n_empty_clones_*` columns (→ U6), spec §5.2/§7 risk 6 (→ U7). Tasks 1–5 and
Task 0 are unaffected. `PHYLOWGS_CREATEINPUTMULTI` (Task 2) is **not** touched.

## 5. Risks, calls, and questions for John

### 5.1 My calls (no decision needed, but flag if you disagree)
1. Union MAF built by a **new `modules/local` module**, not inside CREATEINPUTMULTI and not
   in the peptide step.
2. **Primary-wins** representative row + **hard failure** on annotation conflicts, rather
   than merging or picking by VEP rank.
3. HLA: **assert equal, never union**.
4. Refactor exposes **`--sample_index`**, not a second script and not `--multisample`.
5. Union MAF is **not** given to PhyloWGS; read counts in it are inert and carried for
   format only.

### 5.2 Needs John
1. **Is the union-of-neoantigens semantics acceptable?** Every view's `*_input.json` will
   list the patient's union `neoantigens[]`, including peptides from variants that tumor
   never called. For steps 3/4 this is exactly right (fitness must be a property of the
   clone). For any per-tumor neoantigen count or report it changes the meaning.
2. **Hard-fail or warn on `n_ssm_dropped > 0`?** With the union MAF it should be
   identically 0, so I recommend fail. Say if a pilot patient should be allowed through
   with a count instead.
3. **Container bump for the DEL id fix?** 1.6.1 writes deletion `neoantigens[].mutation_id`
   off by one from `mutations[]` (§1.2), so deletion neoantigens never attach to clones —
   in single-sample runs too. 1.6.2/1.6.3 fix it. Bumping
   `modules/msk/neoantigenutils/neoantigeninput/main.nf` to `:1.6.3` would change
   single-sample output (that is the point) and the module lives upstream. Separate
   decision from this design; the union fix works either way.
4. **Annotation provenance**: are all of a patient's tumors always annotated by the same
   Genome Nexus/VEP run? If not, U1's conflict check will fire on real pilot data and we
   need a tie-break rule instead.

### 5.3 Known risks
- Peptide + netMHCpan now run once per patient on a union-sized input: fewer jobs, each
  larger. Walltime/memory for `GENERATEMUTFASTA`/`NETMHCPAN4`/`NETMHCSTABPAN` were sized
  per tumor; for a union of ~1500 SSMs (spec §8 cap) they should be fine, but this is
  **unverified** and wants one real timing run in the pilot.
- `meta.id` for the peptide/netMHC tasks becomes the patient key in multisample mode;
  output names and `publishDir` layout change accordingly. Must not leak into
  single-sample mode.
- `generate_input` requires `--tree_directory` to be **relative** (`"./" + dir`). Unchanged
  by this design, but a trap for anyone running it by hand.
- `_collect_clone_mutations` still swallows per-ssm failures. With the union MAF it has
  nothing to swallow; the §5.4 guard below is what makes that auditable.

### 5.4 Hard failure: utils-side vs pipeline-side
Pipeline-side (U6) **and nothing in utils for now**. The metric
(`summ.json populations[c].num_ssms` vs `*_input.json clone_mutations`) is computable from
artifacts the pipeline already produces, needs no release, and covers the single-sample
mode too. A utils-side `--max_dropped_ssms`/`--metrics_out` is the right long-term home
(it sees per-ssm reasons, which the artifact metric cannot) and belongs with U8, after the
refactor — not before, because adding it now would force a 1.6.4 release and a container
bump for a check we can make outside.

## 6. Reproduction artifacts

Scratch (session-local, will be cleaned):
`/private/tmp/claude-597246454/s/367117322465/scratchpad/exp/` — `mkexp.py` (fixture),
`run_main.py` (pinned-`main()` runner), `cmp.py` (comparison), `out/<tag>/` (five runs +
logs), `cf/` (`compute_fitness` inputs/outputs). The fixture generator is self-contained
and worth re-creating under `tests/python/fixtures/` as part of U6.
