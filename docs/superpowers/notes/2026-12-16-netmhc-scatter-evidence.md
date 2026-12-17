# netMHCpan scatter: real-binary evidence (N3)

Date: 2026-12-16. Binary: netMHCpan 4.1b in `ghcr.io/mskcc-omics-workflows/netmhctools:1.1.1`
(amd64, run under qemu on an aarch64 host). Formatter: `format_netmhcpan_output.py` 1.0 from
`ghcr.io/mskcc-omics-workflows/neoantigen-utils-base:1.6.1`. Split/merge: `bin/split_peptides.py`,
`bin/merge_netmhc_tsv.py` at the commit that adds this note. All sequences and names are synthetic.

Raw `.netmhcpan.output` files are not reproducible byte for byte: they carry the date, the host and
the tmp dir in the `#` preamble. The FORMATTED TSVs are reproducible: the `mixed` TSV below gave the
same md5 in two separate runs (probe and E2).

## Fixtures (committed)

| file | content |
|---|---|
| `tests/fixtures/netmhc/scatter/scatter.MUT.sequences.fa` | 8 records, lengths 25,25,9,8,60,25,30,25 (279 peptides) |
| `tests/fixtures/netmhc/real_probe/mixed.fa` | `XRES_M` (25 aa, one `X`), `STAR_M` (25 aa, one `*`), `SH8_M` (8 aa), `EX9_M` (9 aa), `EX10_M` (10 aa) |
| `tests/fixtures/netmhc/real_probe/odd.fa` | `ODD_M` (26 aa containing `U B Z J O`) |
| `tests/fixtures/netmhc/real_probe/shortonly.fa` | `SH8_M` (8 aa), `SH5_M` (5 aa) |
| `tests/fixtures/netmhc/real_probe/*_netmhcpan.output.MUT.tsv` | real binary + real formatter output for the three probe FASTAs (`-a HLA-A02:01,HLA-B07:02`) |

## Common commands

netMHCpan is called exactly as `modules/msk/netmhcpan4/main.nf` calls it:

```bash
N=/usr/local/bin/netMHCpan-4.1/netMHCpan
export TMPDIR=/w/tmp/; mkdir -p /w/tmp
$N -s 0 -BA 1 -f <fasta> -a <alleles> -l 9,10 -inptype 0 -xls -xlsfile <x>.xls > <x>.netmhcpan.output
```

Containers:

```bash
docker run --rm --platform linux/amd64 -v $W:/w ghcr.io/mskcc-omics-workflows/netmhctools:1.1.1 bash /w/run.sh
docker run --rm --platform linux/amd64 -u $(id -u):$(id -g) -v $W:/w -w /w \
  ghcr.io/mskcc-omics-workflows/neoantigen-utils-base:1.6.1 \
  format_netmhcpan_output.py --netMHCpan_output <x>.netmhcpan.output --id <id> --type_MUT
```

Split and merge (the chunk TSV ids are `S.chunk_<k>`, as `NETMHC_SCATTER` names them). Chunks are
passed to the merge in REVERSE order on purpose:

```bash
python3 bin/split_peptides.py --chunk-size <N> --prefix S.MUT <fasta>
#   run netMHCpan on <fasta> -> S.MUT.netmhcpan.output       (unsplit)
#   run netMHCpan on each S.MUT.chunk_<k>.fa -> S.chunk_<k>.MUT.netmhcpan.output
#   format: --id S (unsplit), --id S.chunk_<k> (chunks)
mkdir m && cd m && python3 bin/merge_netmhc_tsv.py --manifest ../S.MUT.chunk_manifest.tsv \
  $(ls ../S.chunk_*_netmhcpan.output.MUT.tsv | sort -r)
cmp S_netmhcpan.output.MUT.tsv ../S_netmhcpan.output.MUT.tsv
```

"Naive" below means the chunk TSVs concatenated in index order with one header.

## E1: split + merge on the 8-record fixture

Input `scatter.MUT.sequences.fa`, alleles `HLA-A02:01,HLA-B07:02,HLA-C07:01`, `--chunk-size 50`.

- Split: 6 chunks with n_peptides 33, 34, 103, 33, 43, 33 (the 9-mer and the 8-mer share chunk 1).
- Unsplit TSV: 837 rows (279 × 3). The 8-mer gave 0 rows and the 9-mer gave 1 row per allele.
- Merged TSV: **byte-identical** to unsplit. md5 `dc56305c30e590829f947be7b3cb5b2b` for both.
- Naive concatenation: **differs**.

## E2: split + merge on the X / `*` / short-record fixture

Input `real_probe/mixed.fa`, alleles `HLA-A02:01,HLA-B07:02`, `--chunk-size 30`.

- Split: 3 chunks with n_records/n_peptides 1/33, 2/33, 2/4. `SH8_M` rides with `EX9_M`, so no zero-peptide chunk is formed.
- Unsplit: 140 rows. md5 `86c1c9c866e660d6b9a670d23229c4ba`, identical to the committed `real_probe/mixed_netmhcpan.output.MUT.tsv`.
- Merged: **byte-identical** to unsplit (md5 `86c1c9c8…`).
- Naive concatenation: **differs**.

## E3: how the real binary handles edge cases

Each probe ran as its own netMHCpan call with `-a HLA-A02:01,HLA-B07:02`. Every call exited 0.

| record | length | rows per allele | what the binary does |
|---|---|---|---|
| `XRES_M` (one `X`) | 25 | 33 | every window is scored, including those with `X` (e.g. `SLGEEGLSEX`) |
| `STAR_M` (one `*`) | 25 | 33 | every window is scored; `*` is printed as `X` (`ALDXAGRIF`) |
| `ODD_M` (`U B Z J O`) | 26 | 35 | every window is scored; each non-standard letter is printed as `X` (`GLSEXXXXX`) |
| `SH8_M` | 8 | 0 | prints `No peptides derived from protein ID SH8_M len 8. Skipped`; stderr gets harmless `paste: ... *.all: No such file` lines |
| `EX9_M` | 9 | 1 | |
| `EX10_M` | 10 | 3 | |
| `shortonly.fa` (8 aa + 5 aa) | n/a | 0 | the formatted TSV is header-only (md5 `a50e6cc2081a0b40b8b8e961e7144041`) |
| empty FASTA | n/a | 0 | prints `Error. No FASTA entries read`, yet still exits 0 |

Real formatted TSV md5s: mixed `86c1c9c866e660d6b9a670d23229c4ba`, odd `ad169f035f39e4f500ec3e64168bb28f`, shortonly `a50e6cc2081a0b40b8b8e961e7144041`.

## Consequences for the code

- **Counting matches the binary exactly.** Rows per allele per record are always `sum_{k in 9,10} max(0, L - k + 1)`, with L the raw sequence length. No window is skipped for `X`, `*` or other non-standard letters. So `split_peptides.py`'s enumeration and `merge_netmhc_tsv.py`'s closed form `rows(chunk, allele) == n_peptides(chunk)` hold as written. The `peptide` column can differ from the input substring (letters mapped to `X`), but no code here relies on it.
- **Zero-peptide chunks are defined.**
  - The split never forms one unless the WHOLE input has zero peptides. A record shorter than 9 aa neither opens nor closes a chunk; it rides with its neighbour.
  - If a zero-peptide chunk does reach the merge (manifest n_peptides 0), the merge accepts a header-only TSV (what the real binary + formatter produce) or a 0-byte file.
  - A zero-peptide chunk whose TSV has rows fails the merge, and so does an empty TSV for a chunk that has peptides.
- **The fake (`tests/fixtures/netmhc/fake_netmhcpan.py`) mirrors these behaviours.**
  - Non-standard letters are printed as `X` and still scored.
  - Short records print the `No peptides derived` line.
  - On `mixed.fa` and `odd.fa`, the multiset of (pos, MHC, peptide, Identity) per row is identical between the real binary and the fake. On `shortonly.fa`, the non-comment skeleton is identical.
- **Tests run without Docker.** The real-binary checks live in pytest against the committed fixtures: `test_x_residue_record_matches_real_binary_counts`, `test_record_exactly_9_and_10_aa`, `test_short_record_only_chunk`, and `test_merge_real_short_only_chunk_output`.

---

# Peptide-list mode (`-p -inptype 1`): real-binary probe (N4b Step 1)

Date: 2026-12-16, same image (`netmhctools:1.1.1`, amd64 under qemu) and same pinned formatter
(`neoantigen-utils-base:1.6.1`). All sequences synthetic. Question the N4 review left open: does
peptide-list mode accept and score peptides containing `X` exactly as FASTA mode does?
**Answer: yes, bit for bit on every value column.**

## Commands

```bash
N=/usr/local/bin/netMHCpan-4.1/netMHCpan
export TMPDIR=/w/tmp/; mkdir -p /w/tmp
# exactly the upstream module's flags, but peptide-list mode and no -f FASTA:
$N -s 0 -BA 1 -p -f <list>.pep -a HLA-A02:01,HLA-B07:02 -inptype 1 -xls -xlsfile <x>.xls \
   > <x>.netmhcpan.output
```

`mixed.pep` is the 66 DISTINCT peptides of the FASTA-mode probe `real_probe/mixed.fa`, taken from
the `peptide` column of `real_probe/mixed_netmhcpan.output.MUT.tsv` (so 38 of the 66 contain `X`,
32 are 10-mers and 34 are 9-mers):

```bash
awk -F'\t' 'NR>1{print $3}' tests/fixtures/netmhc/real_probe/mixed_netmhcpan.output.MUT.tsv \
  | sort -u > mixed.pep
```

## Findings

| probe | input | result |
|---|---|---|
| P1 | `mixed.pep`, no `-l` | exit 0, 66 rows per allele, 132 total |
| P2 | `mixed.pep`, `-l 9,10` | data rows **identical** to P1; `.xls` md5 identical (`6ef4cad5…`) |
| P3 | `mixed.pep`, `-l 9` | data rows **identical** to P1 — the 10-mers are still scored |
| P4 | `dups.pep` (4 peptides, one repeated, one blank line) | exit 0, "Number of peptides 5": the duplicate line is scored TWICE, the blank line is skipped |
| P5 | list with NO trailing newline | exit 0, both peptides scored (the last line is read) |
| P6 | CRLF line endings | exit 0, same 2 peptides scored |
| P7 | leading/trailing spaces on a line | exit 0, same 2 peptides scored |
| P8 | `len.pep` = one 8-mer, one 11-mer, one 12-mer | exit 0, **all three scored** |
| P9 | empty file, and a file of only blank lines | `Error. No Peptide entries  read from <f>`, exit 0, no data rows; the formatted TSV is header-only (md5 `a50e6cc2081a0b40b8b8e961e7144041`, the same header-only file `shortonly` produced in FASTA mode) |

**`-l` is ignored in peptide-list mode** (P2/P3/P8): the length of each LINE decides, and lengths
outside 9/10 — even a 12-mer — are scored. So the peptide list handed to this mode must already
contain exactly the k-mers the FASTA run would have enumerated (`bin/dedupe_peptides.py` does that),
and `NETMHCPANPEP` deliberately does NOT pass `-l`.

**Duplicate lines are scored twice** (P4), which is why `expand_netmhc.py` refuses a duplicated
`(allele, peptide)` result row and `unique.pep` is written deduplicated.

**Layout and columns** (`p1.netmhcpan.output`): allele-outer, exactly as FASTA mode, but with ONE
block per allele instead of one per record (`Protein PEPLIST. Allele HLA-A*02:01. … Number of
peptides 66`). In every row `pos` is `1` and `Identity` is `PEPLIST`. The allele column is printed
`HLA-A*02:01` — the `*`/`:` spelling, not the `-a` spelling `HLA-A02:01` — so
`expand_netmhc.canonical_allele` must keep normalising both.

## X peptides: FASTA mode vs peptide-list mode (the Step 1 gate)

Formatted `mixed.pep` run vs the committed FASTA-mode `real_probe/mixed_netmhcpan.output.MUT.tsv`,
joined on `(MHC, peptide)`:

```
pep rows 132  unique keys 132  fasta rows 140
pos values in pep mode: ['1']   Identity: ['PEPLIST']
alleles pep: ['HLA-A*02:01','HLA-B*07:02']  fasta: identical
missing keys: 0 | column mismatches: 0   (core OF Gp Gl Ip Il icore score_el rank_el score_ba rank_ba affinity)
X-containing fasta rows: 76   all present in pep run: True   X rows with any column mismatch: 0
```

(140 vs 132 because 4 of the 70 FASTA-mode windows per allele are duplicate sequences across
records — exactly what dedupe removes.) **Peptide-list mode neither rejects nor skips `X`, and its
numbers for an `X` peptide are identical to FASTA mode's.** The dedupe route therefore needs no
X-peptide exclusion and no FASTA-mode fallback.

## Committed fixtures (`tests/fixtures/netmhc/real_probe_pep/`)

| file | md5 |
|---|---|
| `mixed.pep` | `2e24e9c781068420dddaa271031ca9e1` |
| `mixed_pep_netmhcpan.output.MUT.tsv` | `c52c8fa886198cef16349744eaf57907` |
| `dups.pep` | `4e6a05198ac9cd4156f2664088a346ce` |
| `dups_pep_netmhcpan.output.MUT.tsv` | `34de931976e3a23ea304283e0eaba75b` |
| `len.pep` | `1ddc2bd57b853d31b99352047da64256` |
| `len_pep_netmhcpan.output.MUT.tsv` | `469071556dfd317234c284c6c2391d8d` |
| `empty_pep_netmhcpan.output.MUT.tsv` | `a50e6cc2081a0b40b8b8e961e7144041` |

## One environment oddity, recorded

In the first probe batch the LAST netMHCpan call of the container (`nonl.pep`) left a **0-byte**
`.netmhcpan.output` although it exited 0 and its `-xlsfile` held both peptides; re-run on its own
(P5 above) it produced the full 5 264-byte output. The redirection target is a bind-mounted host
path and the container exited immediately after the write, so this looks like a flush/visibility
artifact of the qemu + bind-mount setup, not a netMHCpan behaviour. It is also the reason the merge
asserts row counts against the manifest instead of trusting that each chunk's output exists and is
non-empty: a silently truncated chunk output must fail the run.

# E4: real-binary end to end, plain FASTA run vs dedupe + scatter + merge + expand (N4b Step 3)

Fixture `tests/fixtures/netmhc/dedupe/real_big.fa` (6 synthetic 25-aa records, 198 enumerated
9/10-mers, all distinct), alleles `HLA-A02:01,HLA-B07:02`, chunk size 50 -> 4 chunks of
50/50/50/48 peptides. Every netMHCpan call is the one the modules build; the chunk calls are exactly
`modules/local/netmhc/netmhcpanpep/main.nf`'s command line.

```bash
python3 bin/dedupe_peptides.py --fasta real_big.fa --out-pep real_big.unique.pep \
    --expansion real_big.expansion.tsv --metrics real_big.dedupe_metrics.tsv
#   -> 198 enumerated peptides -> 198 unique, n_short_records=0, n_ids_mangled=0
python3 bin/split_peplist.py --chunk-size 50 --prefix S.MUT real_big.unique.pep
#   -> chunks=4 peptides=198 blank_lines=0

# in netmhctools:1.1.1 (amd64 under qemu):
$N -s 0 -BA 1 -f real_big.fa -a $A -l 9,10 -inptype 0 -xls -xlsfile S.MUT.xls > S.MUT.netmhcpan.output
for k in 0000 0001 0002 0003; do
  $N -s 0 -BA 1 -p -f S.MUT.chunk_$k.pep -a $A -inptype 1 -xls -xlsfile S.chunk_$k.MUT.xls \
     > S.chunk_$k.MUT.netmhcpan.output
done
# in neoantigen-utils-base:1.6.1: format each with --id S / --id S.chunk_<k>, --type_MUT

# chunks handed to the merge in REVERSE order on purpose:
python3 bin/merge_netmhc_tsv.py --manifest ../S.MUT.chunk_manifest.tsv \
    $(ls ../S.chunk_*_netmhcpan.output.MUT.tsv | sort -r)        # -> 396 rows
python3 bin/expand_netmhc.py --results S_netmhcpan.output.MUT.tsv \
    --expansion ../real_big.expansion.tsv --alleles 'HLA-A02:01,HLA-B07:02' --out expanded.tsv
```

| check | result |
|---|---|
| fresh plain FASTA run vs the committed `dedupe/real_big.plain.tsv` | **byte-identical**, md5 `aca787306c89e676ece926794f90d354` (the formatted TSV is reproducible) |
| merged 4-chunk peptide-list TSV vs the committed single peptide-list run | same 396 rows, row sets EQUAL, order differs (expected: each chunk sorts within itself) |
| expanded rows vs plain rows | 396 vs 396, **row set equal on all 16 columns** |
| byte/row-order identical | **no** - first divergence at row 23 of 396, 66 rows in printed-score tie groups (17 of 24 (record, length, allele) groups carry a tie) |
| WTdict first-row affinity (generate_input 1.6.1 L576) | 24 keys, **all equal**, 0 mismatches |

md5s: chunk TSVs `fb4d0342844530309212b9b6002542aa`, `233f6fb8d13d2c9de4ad19735f8db361`,
`f372c0431cfa27ba4a0d86cec102ca0f`, `5c719b95491faae4a46de5a12ec0f610`; merged peptide-list TSV
`8cc56c76a93393f5df500e30326c871a`; expanded TSV `6c5546c1ea6a84088cd8138b50bdb8fc`.

The same chain is pinned in tree without Docker by
`tests/python/test_split_peplist.py::test_real_binary_dedupe_scatter_expand_equals_plain_values`
and `::test_real_binary_dedupe_scatter_keeps_the_wtdict_first_row_affinity`, which replay the
per-chunk runs by slicing the committed peptide-list TSV (sound because peptide-list mode scores
every line independently), and by `::test_one_chunk_per_peptide_still_equals_plain_values`
(198 chunks of 1).
