# Go write-results with two tumor samples (S=2): evidence (2026-12-15)

Spec §7 risk 2 ("Go write-results is untested for S>1"). **Verdict: correct for S=2.** No fix needed.

## What was run (synthetic fixture only)
- Input: `create_phylowgs_inputs.py` in the real `phylowgs:v1.5.2-msk` container on
  `tests/fixtures/multisample/{s1,s2}.maf` + cnvs gave 254 SSM rows and 43 CNVs, with every `a`/`d` 2-valued.
  md5: ssm 1eec31f5..., cnv 8941af9c...
- Go, run with the actual image `docker.io/orgeraj/phylowgs-go:go-native-3b381c0` (source commit 3b381c0 on
  `feat/go-native-results`, not `go-port`). Settings: `-B 50 -s 100 -i 500 -j 2 -r 42 -I inf`, then
  `write-results --include-ssm-names`. Run on Iris (singularity, slurm job 19590289): evolve 10 s, write-results <1 s.
  The same commit was built natively (darwin/arm64) and gave identical structure and counts; values match to ~1e-15.
- Python oracle: `multievolve.py` + `write_results.py --include-ssm-names` in `phylowgs:v1.5.2-msk`, same settings
  (amd64 emulation, 20 min).

## Observed
| Output | Go | Python |
|---|---|---|
| summ `populations[*].cellular_prevalence` | length 2 for 2076/2076 pops (200 trees); 2070 have s0 != s1 | length 2 for 2124/2124 pops |
| summ keys / tree keys / pop keys | identical shape (structure, llh, 3 indices, num_ssms, num_cnvs) | same |
| `tree_densities` | 200 floats, 2-D KDE mode | 200 floats |
| `params` | `{}` (Go writer hardcodes an empty struct, results_writer.go:37) | `{}` on this run (no params.json in merged trees.zip) |
| muts.json ssms | ref_reads/total_reads length 2 for 254/254; s0 = [439,411]/[445,418] | identical vectors for all 254 |
| muts.json cnvs | ref/total length 2 for 43/43; physical_cnvs cell_prev length 2 | same; only the order of `ssms` within a cnv differs (Python set order) |
| mutass.zip | 200 `<tidx>.json`, {mut_assignments, dataset_name}, names == summ tree ids | same shape |

The recursive JSON shape comparison of Go vs Python reports IDENTICAL for summ, muts and mutass.

## Downstream
- `bin/select_sample_view.py --index 0/1` on the Go summ: exit 0, and every pop equals `[joint[idx]]` with the other fields
  unchanged. `--index 2`: IndexError (expected). A corrupted summ (one cp truncated to length 1) fails loudly.
- neoantigen-utils tag 1.6.1 (pip-installed from the local tag; the container segfaults under local qemu):
  `select_top_trees` + `compute_purity` + `build_topology` on each Go view, with joint muts and mutass staged as the
  module does. 5 trees built per view. Purity is 0.6089 for view 0 and 0.6073 for view 1 (= joint cp[0]/cp[1]).
  Root-children X sums = 1.0. In view 1, mutations private to s1 are dropped with a log line, not an error.
  The full generate_input.py run (netMHCpan, GTF/cDNA, HLA inputs) was NOT run.

## Source (3b381c0)
Write-results never indexes a sample: `CellPrev` is passed through as a slice (results_model.go:100,
results_writer.go:87). Superclone merge is element-wise with a length check (results_munger_tree.go:167-180). Node
ordering, small-node and best-node logic use the mean over samples, like Python's `np.mean`
(results_munger.go:118, results_munger_tree.go:70,82). Densities and indices use num_ssms only. The evolve side writes
`node.Params` (one phi per sample) (main.go:3465-3476). Go's test fixtures have no S>1 case.

## Caveats
- Python found a better mode in 1 of 2 chains (best llh -87455 vs -237k). Python's other chain and both Go chains sit
  near -235k to -237k. This is short-run mixing, not an S-dependent scale bug; both engines include the binomial
  normalising constant.
- The amd64 Go image segfaults in `runtime.netpoll` under local Rosetta/qemu (5/5 attempts; `-h` works), so use Iris
  or native builds for Go checks on Apple silicon.
