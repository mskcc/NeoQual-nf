# netMHCpan peptide-name encoding: what it loses, and an ID scheme safe for chunked/union runs

> **Corrected 2026-12-16 (N4b review fix):** netMHCpan names a record from the WHOLE header line
> (whitespace mapped to `_`), not its first token. See the correction box in §1.2.

Date: 2026-12-16. Branch `feat/multisample-neoedit`. **Evaluation + design only**: no production
code changed, nothing in `neoantigen-utils` touched, nothing run on Iris. Everything below was
measured locally on synthetic fixtures (no patient data).

Companions: `2026-12-15-generate-input-multisample-design.md` (union-MAF design),
`2026-12-16-dual-mode-counts-and-netmhc-reuse.md` (netMHCpan reuse/parallelisation, mode contract).

Code read at tag `1.6.1` of `neoantigen-utils` (the version pinned in
`modules/msk/neoantigenutils/neoantigeninput/main.nf` and `modules/msk/generatemutfasta/main.nf`):
`generate_mut_fasta.py`, `generate_input.py`, `format_netmhcpan_output.py`; `1.6.2`/`1.6.3` diffed
against it. Tool behaviour measured by running the pinned container
`ghcr.io/mskcc-omics-workflows/netmhctools:1.1.1` (already present locally; nothing redistributed)
on synthetic FASTAs.

---

## 0. Summary

1. **The limit is 15 characters, measured, for both tools.** netMHCpan-4.1 and netMHCstabpan-1.0
   rewrite every non-`[A-Za-z0-9_-]` character of the WHOLE FASTA header line (whitespace
   included; corrected 2026-12-16, see §1.2) to `_` and then
   truncate to **15 characters**. Not 12. They do **not** uniquify duplicate names.
2. **The legacy name is a lossy hash of (chromosome, position, class, first 3 bases of the alt).**
   `1KER_MT_M` = chrom `1` + position code `KER` + `_` + class `M` (missense) + alt `T` + `_M`
   (MUT; WT is `_W`). It carries **no gene, no transcript, no row index, no ref allele**, and the
   position code is **375-to-1** on 7-digit positions alone (and ∞-to-1 across digit lengths).
3. **Measured collision rates**: two SNPs with the same alt base inside the same gene (10 kb) share
   a name with p ≈ 1/292; a random 1500-variant union MAF yields **0.97 silently overwritten
   variants per run** (3.30 at 3000 variants).
4. **On collision, `generate_input` silently mis-assigns**, demonstrated end to end: the neoantigen
   of variant A is emitted with variant B's `mutation_id`, `Gene`, `WT_sequence` and `KdWT`, and
   both neoantigens get the **same** `id`.
5. **Parallelisation needs no ID change.** netMHCpan scores are a pure function of
   (peptide, allele); measured with the real binary: a per-allele split concatenates
   **byte-identically**, and a per-FASTA-chunk split is byte-identical after allele-grouped,
   chunk-ordered merging. Naive concatenation is **not** (recorded kill test).
6. **Recommendation: option B** — numeric IDs in the FASTA for the scatter/union path plus a
   pipeline-side post-step that restores the legacy IDs before `generate_input`, and a sidecar
   lookup TSV. `neoantigen-utils` untouched; the sample-level path is left literally unchanged
   (new path only on an opt-in flag), so sample-level output is byte-identical by construction.
7. **Sequence-level dedup works, with one hard caveat** (§5): every per-peptide column is identical
   between FASTA mode and peptide-list mode (396/396 rows, 0 mismatches), so unique sequences can
   be scored once and re-expanded. But **row order cannot be reconstructed byte-exactly**: 26.3 % of
   rows sit in printed-`Score_EL` tie groups whose intra-block order is decided by full-precision
   scores the output rounds away. Measured gain: **0 % on MUT, 8–71 % on WT, 8–58 % pooled**
   (9+10-mers; WT dominates because truncating variants give long WT windows). Whole-*record* dedup
   gains ≈0 (0–2 %). So: chunk-split = byte-identical; dedup = identical content, canonical order,
   hence **opt-in only**, with the sample-level path staying on the plain FASTA route.

---

## 1. End-to-end trace: MAF row → FASTA name → netMHC TSV → `mutations[]`

### 1.1 `generateMutFasta.py` (`generate_mut_fasta.py`, class `mutation.__init__`)

```
identifier_key = str(Chromosome) + encoded_position + "_" + class_letter + Allele2code
FASTA MUT header = ">" + identifier_key + "_M"      (main(), line ~174)
FASTA WT  header = ">" + identifier_key + "_W"      (line ~176)
```
written only when `len(mt_altered_aa) > 5`.

`encoded_position` (three letters, `ALPHABET = A..Z`, from `str(Start_Position)`):

| part | rule |
|---|---|
| `encoded_start` | `d[0:2]` as int; `< 26` → `ALPHABET[v]`, else `ALPHABET[v // 4]` |
| middle | `ALPHABET[sum(int(d) for d in d[2:-2]) % 26]` |
| `encoded_end` | `d[-2:]` as int; `< 26` → `ALPHABET[v]`, else `ALPHABET[v // 4]` |

`class_letter` from `Variant_Classification.lower()`:
`missense→M, nonsense→X, silent→S, frame_shift_ins→Fi, frame_shift_del→Fd, in_frame_ins→If,
in_frame_del→Id, splice_site→Sp`, anything else → `SY`.

`Allele2code`: deletions → `Reference_Allele[0:3]`; INS/DNP/TNP → `Tumor_Seq_Allele2[0:3]`;
SNP → `Tumor_Seq_Allele2`.

**Decoding `1KER_MT_M`** (the fixture ID in the `generate_input.py` KeyError at ~line 742):
chromosome `1`; position code `KER` = first-two-digits `10`, middle digit-sum ≡ 4 (mod 26),
last-two-digits `17` or `68–71` (the `//4` aliasing); class `M` = missense; `T` = alt base;
`_M` = mutant record. Measured: **375** distinct 7-digit positions on chr1 produce exactly
`1KER_MT_M` (first few: 1000417, 1000468, 1000469, 1000470, 1000471 — the last three are the `//4`
aliasing), plus the same count in every other digit length (10000417, …).

### 1.2 netMHCpan-4.1 / netMHCstabpan-1.0 (measured)

Run in the pinned container on a FASTA with deliberately hostile headers:

| FASTA header | `Identity` in `.output` |
|---|---|
| `1KER_MT_M` (×2, two different sequences) | `1KER_MT_M`, `1KER_MT_M` — **not uniquified** |
| `ABCDEFGHIJKLMNOPQRSTUVWXYZ` | `ABCDEFGHIJKLMNO` (15 chars) |
| `ABCDEFGHIJKLMNO` and `ABCDEFGHIJKLMNOP` | both → `ABCDEFGHIJKLMNO` (collide) |
| `a.b\|c:d-e_f g(h)` | `a_b_c_d-e_f_g_h` (replace-then-truncate; `-` and `_` survive) |
| `12345678901234567890` | `123456789012345` |

Same 15-char truncation in `netMHCstabpan-1.0` and in the `-xls` `ID` column.

> **Correction (2026-12-16, N4b review fix).** An earlier version of this paragraph said "only the
> first whitespace-delimited token of the header is used". That contradicted the table row above
> (`a.b|c:d-e_f g(h)` → `a_b_c_d-e_f_g_h`: the space became `_`), and a dedicated real-binary probe
> settles it for the TABLE: netMHCpan-4.1b mangles the **whole header line**, whitespace included,
> then truncates to 15 (`netmhctools:1.1.1`, `-l 9,10 -inptype 0`, committed as
> `tests/fixtures/netmhc/real_probe/hdr.fa` + `hdr_netmhcpan.output.MUT.tsv`, md5s
> `046ecdda00a68331581d55d888abf69d` / `a5f67e538cedb949fdaa395c0c6d3df5`):
>
> | header | Identity |
> |---|---|
> | `a.b\|c d:e_M` | `a_b_c_d_e_M` |
> | `ab cdefghijklmnopq` | `ab_cdefghijklmn` (first-token rule would give `ab`) |
> | `tab<TAB>here_M` | `tab_here_M` |
> | `x(y)z extra words here` | `x_y_z_extra_wor` |
> | `chr22_12345678_MT_M` | `chr22_12345678_` |
>
> `bin/dedupe_peptides.py::netmhc_identity` and the test fake follow this rule; headers with
> leading/trailing whitespace (unmeasured) are refused by `dedupe_peptides.py`. No producing path
> (`generateMutFasta`, `PEPTIDE_RENAME_IDS`) writes whitespace into headers today. `Pos` is 1-based in the netMHCpan `.output`,
0-based in the `.xls` and in the netMHCstabpan `.output` — the pipeline consumes the `.output`.

### 1.3 `format_netmhcpan_output.py`

Keeps only lines whose first non-space character is a digit, strips `<= WB`/`<= SB`, splits on
whitespace, joins with tabs, and prepends a fixed header
(`pos MHC peptide core OF Gp Gl Ip Il icore Identity score_el rank_el score_ba rank_ba affinity`).
**All block structure is discarded**: the per-protein banners and the `Protein <name>. Allele …`
footers are dropped, so two protein blocks that share a truncated name become indistinguishable
interleaved rows. Row order = file order = (allele outer, FASTA record inner, peptides sorted by
`Score_EL` descending inside each record).

### 1.4 `generate_input.py` (main matching loop)

* `trim_id()` normalises `*_M_<n>`/`*_V_<n>` back to `*_M`/`*_V`.
* WT pass: key `id = Identity[:-2] + "_" + peplen + "_" + HLA + "_" + pos`, plus a position-less key
  `no_positon_ID` holding a `{peptide: id}` dict. **Both are overwritten on duplicate keys.**
* MUT pass: builds the same two keys; exact WT hit for missense, otherwise
  `find_most_similar_string()` (global alignment over the position-less peptide pool) for
  indels/frameshifts, with a first/last-residue tie-break.
* `mutation_dict[makeID(row)] → chrom_pos_dict key`; `makeID()` is a verbatim copy of
  `generate_mut_fasta`'s encoder plus `"_M"`. **Last MAF row wins** on duplicate keys.
* `mutation_id`/`Gene` come from `chrom_pos_dict[mutation_dict[Identity]]`; in 1.6.1 the deletion
  branch stored `Start_Position - 1` in `mutation_dict` and the canonical `Start_Position` in
  `mutation_list`, so deletion neoantigens carried a `mutation_id` absent from `mutations[]`;
  1.6.2 added `neoantigen_mutation_id()` (`chrom_pos_dict[...]["id"]`) to fix it.
  `generate_input.py` is **identical** in 1.6.2 and 1.6.3 (`diff` empty).
* The KeyError at ~line 742 is `mutation_dict[row_MUT_identity]` — a netMHC row whose `Identity`
  has no MAF counterpart. Any scheme that lets the TSV and the MAF disagree (name mangling,
  reusing a netMHC run against a different MAF, chunk loss) surfaces here as a hard crash.

### 1.5 Every place identity is lost or ambiguous

| # | Loss | Consequence |
|---|---|---|
| L1 | Position → 3-letter code (375-to-1 per digit length, ∞ across lengths) | two variants share a name |
| L2 | Alt allele truncated to 3 bases; ref allele absent for INS/SNP | same-position different-alt collisions |
| L3 | No gene, no transcript, no MAF row index | multi-transcript rows for one variant are indistinguishable |
| L4 | 15-char truncation | `chr`-prefixed MAFs: `chr22MZW_FiAAA_M` (16) → `chr22MZW_FiAAA_` — **MUT and WT truncate to the same name** |
| L5 | Duplicate names not uniquified by netMHCpan; block structure dropped by the formatter | rows from two variants interleave with one name |
| L6 | `mutation_dict`/`WTdict` overwritten on duplicate keys | last MAF row wins, silently |
| L7 | WT↔MUT pairing partly by sequence similarity, not by identity | with a collided name, the WT pool mixes two mutations' peptides |
| L8 | Duplicate MAF rows for one variant (per-tumor rows in a union MAF) | duplicate FASTA records → duplicate neoantigens with identical `id`. Already mitigated: `bin/union_maf.py` dedups on (chrom, start, ref, alt) and keeps one representative row |
| L9 | multi-transcript mode writes bare integer headers (`>1`, `>2`) into `*.altMUT.fa` | `generate_input` classifies a name with no `_` as a neoSV record (`len(IDsplit[0]) < 3`, `count("_") == 1`) and would misparse it — alt FASTAs must not be merged into the primary netMHC run that feeds `generate_input` |
| L10 | Row order carries meaning (which duplicate wins; JSON list order) | a merge that reorders rows changes the output even when the multiset is identical |

Not lost: **per-allele and per-file splitting**. Scores do not depend on the input set (§4).

---

## 2. Quantification (exact commands and numbers)

Scratch: `/private/tmp/claude-597246454/s/367117322465/scratchpad/ide/` (`collide.py`, `mkide.py`,
`fake_netmhcpan.py`), pinned source at `.../scratchpad/nu161/src`, venv `.../scratchpad/venv_nu`.
All ID computation calls the pinned `generate_input.makeID()` itself.

```bash
S=/private/tmp/claude-597246454/s/367117322465/scratchpad
NU_SRC=$S/nu161/src NU_GI=$S/nu161/src/neoantigen_utils/generate_input.py \
  $S/venv_nu/bin/python -I collide.py
```

**Key space of the position code** (300 000 random positions per row):

| positions | distinct 3-letter codes (of 17 576) | largest bucket |
|---|---|---|
| 7-digit (1e6–1e7) | 12 987 | 0.031 % |
| 8-digit (1e7–1e8) | 13 285 | 0.026 % |
| 9-digit (1e8–2.5e8) | 10 125 | 0.028 % |

**Name lengths** (netMHCpan truncates at 15):

| case | MUT name | len |
|---|---|---|
| SNP missense chr1 | `1KAA_MT_M` | 9 |
| SNP missense chr22 | `22MZW_MT_M` | 10 |
| frameshift-ins 3 bp chr22 | `22MZW_FiAAA_M` | 13 |
| in-frame-del 3 bp chr22 | `22MZW_IdAAA_M` | 13 |
| frameshift-ins, `chr1`-prefixed | `chr1MZW_FiAAA_M` | 15 (at the limit) |
| frameshift-ins, `chr22`-prefixed | `chr22MZW_FiAAA_M` | **16 → `chr22MZW_FiAAA_`, identical for MUT and WT** |

**Collision probability** (200 000 random pairs each):

| two SNPs, same alt, within | P(same name) |
|---|---|
| 10 kb (same gene) | 0.00343 (1 in 292) |
| 100 kb | 0.00242 (1 in 414) |
| 1 Mb | 0.00172 (1 in 581) |

**Random union MAFs** (realistic class mix, 23 chromosomes, 40 trials each, names truncated to 15):

| variants | colliding name groups / run | variants silently overwritten / run | % of rows |
|---|---|---|---|
| 200 | 0.00 | 0.00 | 0.00 % |
| 500 | 0.07 | 0.07 | 0.01 % |
| 1000 | 0.47 | 0.47 | 0.05 % |
| **1500** | **0.97** | **0.97** | **0.07 %** |
| 3000 | 3.30 | 3.30 | 0.11 % |

So a typical patient-level union MAF loses about one variant's identity per run, a hypermutator
about three — on top of the per-gene 1-in-292 risk for the pairs that matter most (two hits in the
same gene).

### 2.2 Does `generate_input` resolve a collision? No — it mis-assigns, silently

Fixture `mkide.py`: two *different* missense SNPs 99.8 kb apart, different genes, different
transcripts — `GENEX` at `1:1000000 C>T` and `GENEY` at `1:1099800 C>T`. Both
`makeID()` → `1KAA_MT_M`. Distinct peptides and distinct WT peptides/affinities per variant.

```bash
cd $S/ide
NU_SRC=... NU_GI=... $S/venv_nu/bin/python -I mkide.py .
NU_SRC=... NU_GI=... $S/venv_nu/bin/python -I $S/exp/run_main.py \
  --maf_file collide.maf --summary_file summ.json --mutation_file muts.json \
  --tree_directory trees --HLA_genes hla.txt \
  --netMHCpan_MUT_input collide.net_mut.tsv --netMHCpan_WT_input collide.net_wt.tsv \
  --id collide --patient_id SYNTH --cohort C
```

Result (`SYNTH_collide_input.json`), pinned 1.6.1 code, only `ensembl_load` stubbed:

```
mutations: ['1_1000000_C_T', '1_1099800_C_T']
 neo 1KAA_MT_M_9_0_A0201  1_1099800_C_T  GENEY  AVAAAAAAA  CCCCCCCCC  Kd=100.0  KdWT=3000.0
 neo 1KAA_MT_M_9_0_A0201  1_1099800_C_T  GENEY  CVCCCCCCC  CCCCCCCCC  Kd=100.0  KdWT=3000.0
```

* `AVAAAAAAA` is **GENEX**'s peptide but is reported against **GENEY**'s `mutation_id` and `Gene`
  (last MAF row wins in `mutation_dict`).
* Its `WT_sequence` and `KdWT` are **GENEY**'s (`WTdict` overwritten; the similarity fallback draws
  from the pooled peptide dict), so `mutated_position` and the fitness amplitude are wrong too.
* Both neoantigens carry the **same `id`** — downstream keying by neoantigen id is ambiguous.
* No warning, no error, exit 0.

Duplicate-row case (`dup.maf`, one variant with a per-tumor row each, which is what an
un-deduplicated union MAF would produce): two identical neoantigens with the same `id`, and
`mutations[]` contains the variant twice — i.e. `Effective_N`'s denominator is inflated. This is
already prevented by `bin/union_maf.py`'s variant-key dedup; the collision case above is not.

---

## 3. Proposed encoding

### 3.1 Options

**(A) Keep legacy names; sidecar only for the chunk/merge step.**
*Pro*: zero risk, nothing in `neoantigen-utils` or the msk modules changes; sufficient for
parallelism alone, because the merge only needs allele + chunk order (§4), not identity.
*Con*: fixes none of L1–L7 — the union MAF keeps losing ~1 variant per 1500.

**(B) New numeric IDs in the FASTA + legacy-ID restoration post-step (recommended).**
`generateMutFasta` still writes the legacy FASTA; a pipeline-side step rewrites the FASTA headers
to unique short IDs and emits a sidecar; netMHCpan runs on those (no truncation, no collisions,
safe chunking and cross-mode caching keyed by peptide); a second pipeline-side step rewrites the
`Identity` column of the formatted TSV back to the legacy name before `generate_input`.
*Pro*: `neoantigen-utils` untouched (no release needed); msk modules untouched; the restored TSV is
byte-identical to an unsplit legacy run (§4), so the existing `generate_input` keeps working
unchanged; the sidecar is available *today* for any consumer that wants the true key (per-tumor
attribution, collision reporting, multi-transcript). *Con*: collisions still exist *inside*
`generate_input` (the restoration is faithful, including the loss) — it buys correct scatter/merge
and an auditable collision report, not correct joining; two moving parts to keep in sync.

**(C) Change `generateMutFasta` + `generate_input` (needs a `neoantigen-utils` release).**
Headers become the new IDs; `generate_input` gains `--peptide_id_map` and joins on the sidecar.
*Pro*: the only option that actually fixes L1–L7 and makes the join exact. *Con*: new release,
container bump, and sample-level output changes unless it is behind a flag
(`--id_scheme legacy|indexed`, default `legacy`); `generate_input`'s WT-matching still needs its
own key rework (it matches on `Identity[:-2]` plus peptide similarity).

### 3.2 Recommendation

**B now, C next, A's merge logic in both.** B is the smallest change that makes the parallel/union
path safe and leaves sample-level behaviour literally untouched (the new steps only run when the
scatter/union flag is on). Land C as a follow-up release that adds an **opt-in** `--id_scheme
indexed` to `generateMutFasta` plus `--peptide_id_map` to `generate_input`; keep `legacy` as the
default forever so old runs reproduce.

### 3.3 ID format and length budget

Charset: `[A-Za-z0-9_-]` only (anything else becomes `_`). Budget: **15** characters after
replacement.

```
V<idx>_<M|W>        idx = zero-padded base36 of the sidecar row index
```

| field | chars | capacity |
|---|---|---|
| `V` sentinel (never produced by the legacy scheme: legacy always has `_` at position 2–6 and starts with a chromosome) | 1 | — |
| `idx` base36, zero-padded | 6 | 2 176 782 336 records |
| `_M` / `_W` | 2 | — |
| **total** | **9** | 6 characters spare |

Worked examples (same four cases as §2's length table):

| MAF row | legacy name | new name |
|---|---|---|
| `1:1000000 C>T` missense `GENEX/ENST…01` | `1KAA_MT_M` | `V000001_M` (WT `V000001_W`) |
| `1:1099800 C>T` missense `GENEY/ENST…02` | `1KAA_MT_M` ← **collides** | `V000002_M` |
| `chr22:123456789 ->AAAG` frameshift-ins | `chr22MZW_FiAAA_` ← **MUT==WT** | `V000003_M` / `V000003_W` |
| alt-transcript surrogate peptide | `1` (bare int, misparsed as SV) | `V000004_M` |

The 6 spare characters allow a `-<chunk>` debug tag (`V000001_M-07`, 12 chars) if we ever want the
chunk recoverable from the TSV; not required, since the merge keys on allele + chunk order.

Sidecar `*.peptide_ids.tsv` (tab-separated, header, one row per FASTA record; same shape and
spirit as the existing `*.transcript_map.tsv` written by 1.6.1's multi-transcript mode):

```
new_id  legacy_id  wt_or_mut  mutation_key  chromosome  start_position  reference_allele
tumor_seq_allele2  variant_classification  variant_type  hugo_symbol  transcript_id
hgvsp_short  source  maf_row_index  window_len
```
`mutation_key` is exactly `generate_input`'s canonical id (`chrom_pos_ref_alt`, with the
INS/DEL spellings it uses), so a future consumer joins on it with no re-derivation.
`source ∈ {annotated, alt_transcript, sv}`. The restoration step must **fail loudly** if any
`Identity` in a TSV is missing from the sidecar (never silently drop), and must emit a
`collisions.tsv` listing every legacy_id mapping to >1 new_id — that is the first time this
pipeline has ever been able to count L1–L7 on real data.

---

## 4. Parallelisation shape, byte-equivalence, and tests

### 4.1 What netMHCpan's output layout actually is

`.output` is: per allele (in the order given to `-a`), a `----`/header/`----` banner, then one block
per FASTA record in FASTA order, peptide rows sorted by `Score_EL` descending, then a
`Protein <name>. Allele <hla>. …` footer. `format_netmhcpan_output.py` keeps only the digit-leading
rows, so the formatted TSV is one header line plus rows in (allele, FASTA record, score) order.

### 4.2 Measured equivalence (real binary, pinned container)

Synthetic 6-record FASTA (25-aa sequences), `-a HLA-A02:01,HLA-B07:02 -l 9,10 -BA 1 -s 0`, unsplit
vs 2 chunks of 3 records vs 2 per-allele runs; each `.output` formatted with the pinned
`format_netmhcpan_output.py`:

| comparison | result |
|---|---|
| unsplit rows | 396 |
| per-allele split, concatenated in `-a` order (header once) | **byte-identical** (42 495 B == 42 495 B) |
| per-chunk split, **naive** concatenation | **differs** (allele blocks interleave) |
| per-chunk split, grouped by allele then by chunk index | **identical row-for-row** |
| per-chunk split, multiset of rows | identical |

So the byte-equivalence argument is: netMHCpan's per-peptide numbers are a pure function of
(peptide, allele, tool version) — ranks come from precompiled score distributions, not from the
input set — therefore splitting changes only *which file* a row lands in and *in what order*.
Restoring the unsplit order means: allele order from `-a`, then chunk index, then the chunk's own
row order (untouched). Note the corollary: **the merge must sort by chunk index explicitly**;
Nextflow's `groupTuple` does not preserve emission order.

### 4.3 Where it sits in the pipeline

`modules/msk/{netmhcpan4,netmhcstabpan,neoantigenutils/formatnetmhcpan}` and
`subworkflows/msk/netmhcstabandpan` are upstream and **must not be edited**. Shape:

* New local subworkflow `subworkflows/local/netmhcstabandpan_scatter/main.nf` that `include`s the
  same msk modules and adds the scatter/gather, selected by `params.netmhc_scatter` in
  `workflows/neoqual-nf.nf`; the existing call stays the default path.
* Both axes are wanted: **chunk the peptide FASTA** (John, 2026-12-16) and, optionally, split per
  allele. Chunking is the axis that scales with union-MAF size; per-allele is free extra width.
* Split: no new process needed for the FASTA axis — Nextflow's `splitFasta(by: n, file: true)` on
  the mut/wt channel, with `meta.chunk` set from the emission index; per-allele axis: split the HLA
  string in the channel map (one element per allele, `meta.allele` set). Chunk by **peptide count**
  (`sum(len(seq) - l + 1)`), not record count: frameshift windows differ in length by orders of
  magnitude.
* Merge: new local module `modules/local/netmhc/mergetsv` after `FORMATNETMHCPAN`, consuming
  `groupTuple` output keyed on the original meta, sorting by `(allele_index, chunk_index)`, taking
  the header from the first part, asserting all headers equal and
  `rows_out == sum(rows_in)`, failing on any mismatch.
* Restoration (option B): new local module `modules/local/netmhc/restoreids` between the merge and
  `NEOANTIGENUTILS_NEOANTIGENINPUT`, rewriting the `Identity` column from the sidecar. Place it
  *after* the merge so there is exactly one place where IDs change.
* `meta.typeMut` / `meta.fromStab` / `meta.fromPan` must survive the scatter unchanged — the
  `workflows/neoqual-nf.nf` filters at lines 117–124 key on them.

### 4.4 Test strategy without the licensed binary

`$S/ide/fake_netmhcpan.py` (written and run here) is a drop-in stand-in: it parses `-f/-a/-l`,
applies the same first-token/15-char/charset rule, and emits the real block layout with
`Score_EL = sha256(peptide|allele)` — deterministic, order-independent, no license. Run against it,
the pinned formatter produces 396 rows for the same fixture and reproduces the split/merge algebra
exactly:

```
naive chunk concat == unsplit:            False      <- kill test
allele-grouped chunk merge == unsplit:    True
per-allele merge == unsplit:              True
```

Proposed tests:
1. `tests/test_merge_netmhc_tsv.py` (pytest): hand-built chunk TSVs → merged TSV compared
   byte-for-byte against the expected file; plus the **kill test** that naive concatenation fails,
   plus a header-mismatch case and a row-count-mismatch case that must raise.
2. `tests/test_restore_ids.py`: round-trip `legacy → new → restore == legacy` on the §2 fixtures,
   including the colliding pair (restoration must reproduce the collision faithfully *and* list it
   in `collisions.tsv`) and a missing-sidecar-entry case that must raise, not drop.
3. nf-test for the local merge module (`modules/local/netmhc/mergetsv/tests/main.nf.test`) with the
   stub FASTA/TSV fixtures, snapshotting the merged TSV content (not just its name).
4. One nf-test integration run of the local scatter subworkflow with the fake wrapper on `PATH`
   (local module, no container), asserting split+merge == unsplit for 1, 2 and 7 chunks and for
   1 vs 6 alleles.
5. A pipeline-level `-stub` run must still be exercised, but it proves nothing about ordering — the
   fake-wrapper test is the real gate.

---

## 5. Deduplication by peptide sequence (John's addendum)

netMHCpan output is a function of (sequence, allele), so unique sequences can be scored once and
re-expanded. Two different granularities, with very different properties.

### 5.1 Measured: peptide-list mode gives identical numbers

Same 6-record fixture; all 198 unique 9/10-mers extracted and scored with `-p -inptype 1`
(`big.pep`), then both outputs run through the pinned `format_netmhcpan_output.py`:

```bash
netMHCpan -s 0 -BA 1 -p -f big.pep -a HLA-A02:01,HLA-B07:02 -inptype 1 > pep.output
```

| check | result |
|---|---|
| formatted header, FASTA mode vs peptide-list mode | **identical** (same 16 columns; no `Exp` column unless the input file carries measured values) |
| rows | 396 vs 396 |
| per-peptide columns (`core OF Gp Gl Ip Il icore score_el rank_el score_ba rank_ba affinity`) for every (allele, peptide) | **0 mismatches / 396 rows**, 0 missing |
| columns that differ | `pos` (always 1 in peptide-list mode) and `Identity` (always `PEPLIST`) |

So the only information peptide-list mode destroys is exactly the information the sidecar holds.

### 5.2 The hard caveat: row order is not reconstructible

Re-expanding `pep.output` back into the FASTA-mode layout (per allele, per record, k-mers in
generation order, sorted by `Score_EL` descending) gives the **right 396 rows with the wrong
order**: the first divergence is at row 22, inside a group of rows that all print
`score_el = 0.0000010`. netMHCpan sorts a protein block by the full-precision score, and the
output rounds to 7 decimals. Measured on this fixture: **104 of 396 rows (26.3 %) in 39 printed-score
tie groups**. Neither `(-score, pos)` nor a stable sort in generation order reproduces the real
order, and no further information is available in the text.

Consequences:
* **Chunk-split without dedup stays byte-identical** (§4.2) — every block is copied verbatim from
  the chunk's own run, so ties keep their original order.
* **Dedup can only promise "identical content, canonical order."** Since `generate_input` emits
  `neoantigens[]` in TSV row order, a dedup run's JSON can differ from a legacy run by list order
  (and, where a name collision exists, by which duplicate wins in `WTdict`). Hence: **opt-in flag,
  sample-level path untouched** — that is the only way to keep sample-level bytes identical.
* A middle option — dedup whole *records* instead of k-mers, keeping FASTA mode so blocks are
  copied verbatim — preserves byte-identity exactly, but measured gain is ≈0: duplicate whole
  records are 0/1500 (MUT) and 1–3/1500 (WT) at realistic clustering, 3/1500 and 33/1500 in the
  hotspot-dense worst case. The union MAF's variant-key dedup (`bin/union_maf.py`) and
  `generateMutFasta`'s own `(mutation, sequence)` surrogate dedup already remove the other
  record-level duplicates.

### 5.3 Measured size reduction (synthetic, pinned `extract_altered_windows`)

`$S/ide/dedup.py`; windows built with the pinned `generate_mut_fasta.extract_altered_windows`
(pad 10) over synthetic 350-aa proteins with the production class mix; 9+10-mers counted the way
netMHCpan would enumerate them.

| fixture | k-mer rows (MUT / WT) | unique (MUT / WT) | reduction MUT / WT / pooled |
|---|---|---|---|
| 1500 variants, 1400 genes (realistic) | 32 800 / 135 178 | 32 788 / 124 467 | 0.0 % / 7.9 % / **8.1 %** |
| 1500 variants, 300 genes (clustered) | 32 758 / 129 822 | 32 726 / 93 129 | 0.1 % / 28.3 % / **24.4 %** |
| 1500 variants, 60 genes (hotspot-dense) | 32 726 / 124 152 | 32 475 / 35 975 | 0.8 % / 71.0 % / **58.1 %** |
| 150 variants, 140 genes (sample-level) | 3 024 / 11 344 | 3 024 / 10 330 | 0.0 % / 8.9 % / **9.1 %** |

Reading: **the WT file is 4× the work of the MUT file** (truncating variants give long WT windows:
~90 k-mers per WT record vs ~22 per MUT record), and essentially all of the dedup gain is in WT,
from overlapping WT windows of several variants in the same gene. MUT peptides are almost never
duplicated within one patient, so dedup is not a substitute for chunking — it is a 1.1–2.4×
multiplier on top of it, concentrated on the WT run. The synthetic proteins are random, so these
are lower bounds for sharing in real proteomes (repeats, low-complexity regions); the number to
check before committing is one command on a real published FASTA pair:
`awk '!/^>/' *.WT.sequences.fa | python - # enumerate 9/10-mers, count unique`.

### 5.4 How dedup composes with the ID scheme and the scatter

Pipeline-side, option B extends naturally; order of steps:

1. **Rename + sidecar** (as §3.3): FASTA headers → `V<idx36>_<M|W>`, sidecar gains
   `peptide_sequences` (the record's window) — the renamed FASTA *is* the id→sequence map, so the
   sidecar only has to carry `new_id → window` to make the expansion join self-contained.
2. **Dedup**: enumerate 9/10-mers per record, emit `unique.pep` (sorted, deduplicated) plus an
   `expansion.tsv` of `(new_id, pos, k, sequence)` — one row per (record, position, length), i.e.
   exactly the rows the FASTA run would have produced.
3. **Chunk** `unique.pep` by line count (trivially safe: peptide-list mode has no block structure,
   every row is independent) and/or split by allele. Run netMHCpan `-p -inptype 1` per chunk.
4. **Merge**: concatenate chunk TSVs grouped by allele (same rule as §4.2; with no blocks, within-
   allele order is irrelevant because step 5 re-sorts).
5. **Expand + restore**: join `expansion.tsv` × merged TSV on `(allele, sequence)`, write `pos` and
   the legacy (or new) `Identity`, emit rows per allele, per record, sorted by `score_el`
   descending — the canonical order of §5.2. Assert: every `(allele, sequence)` found (fail loudly,
   never drop), and `rows_out == sum over records of (len-9+1) + (len-10+1) × n_alleles`.

Both the dedup and the restoration join key on the *sidecar*, not on the netMHC name, so the 15-char
limit stops mattering for the deduped path entirely — the only name netMHCpan ever sees in
peptide-list mode is `PEPLIST`.

Tests (additional to §4.4, all with the fake wrapper, no licensed binary):
* `expand == unsplit` on content (multiset of rows, all per-peptide columns) — must hold exactly;
  this is the assertion that catches a broken join.
* `expand == unsplit` on bytes — asserted **only** for a fixture with no printed-score ties
  (construct one), and explicitly documented as not guaranteed in general. Kill test: a fixture
  *with* ties must show the content assertion passing and the byte assertion failing, so nobody
  later "fixes" the comparison by weakening it unknowingly.
* Expansion count check against the closed-form row count above; a dropped or duplicated
  `expansion.tsv` row must fail.
* `generate_input` invariance: run it on the legacy TSV and on the canonically-ordered expanded TSV
  for a collision-free fixture and assert the `*_input.json` is byte-identical (it should be, since
  all keys are per-row); this bounds how much the order caveat actually costs.

---

## 6. Open questions for John

1. **`chr`-prefixed MAFs**: do any production MAFs carry `chr1`/`chr22` in `Chromosome`? With a
   `chr`-prefix, frameshift/indel names reach 16 characters and MUT and WT truncate to the *same*
   name (L4) — silent, and much worse than a plain collision. If this can ever happen, it should be
   a hard pre-flight check in `bin/union_maf.py` regardless of the ID work.
2. **Scope of "byte-identical"**: the final `*_input.json` / annotated TSV only, or also the
   published `*.netmhcpan.output` / `*.xls`? The raw `.output` text necessarily differs if headers
   change, so option B can only be byte-identical for the *formatted TSV and everything downstream*
   unless the new path is kept off for sample-level runs (which is what is proposed).
3. **Interim tolerance**: accept ~1 mis-assignment per 1500-variant union MAF until option C lands,
   or make the restoration step *fail* the run when `collisions.tsv` is non-empty?
4. **Sidecar ownership**: write it pipeline-side (option B, no release) or move it into
   `generateMutFasta` next to the existing `*.transcript_map.tsv` (cleaner, needs a release)?
5. **Multi-transcript mode**: is `*.altMUT.fa` ever concatenated into the netMHC run that feeds
   `generate_input`? Bare integer headers would be misparsed as neoSV records (L9).
6. **Chunk size**: chunk-split of the peptide FASTA is wanted (John, 2026-12-16) and is
   byte-identical with the allele-grouped merge — what target per-job size? Suggested default:
   chunk by enumerated-peptide count (≈20–40 k peptides/job), which equals ~1000 MUT records or
   ~250 WT records; `params.netmhc_chunk_peptides`, with per-allele split layered on top.
7. **Dedup scope**: accept the canonical-order caveat (§5.2) and ship dedup as an opt-in that is
   content-equivalent but not byte-equivalent, or restrict dedup to the union/multisample path only
   where the output JSON is new anyway? Record-level dedup is byte-safe but buys ≈0.
8. **Which run to dedup**: WT carries ~80 % of the peptides and ~all of the dedup gain — is it worth
   deduplicating only the WT run first (smaller change, most of the benefit)?
