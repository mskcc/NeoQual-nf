# ALIGNTOIEDB `command not found` on the Go path: diagnosis (2026-12-15)

> **Status (2026-12-18):** historical evidence. NeoantigenEditing steps 3-4 (`NEOEDIT_PAIR`, `bin/neoedit_pair.py`, `*.step4.json`, `neoedit_step4.tsv`, `neoedit_pairs.tsv`, `*.step3_clones.tsv`, `tilde_x`) and the imputed-sites counter were removed by `docs/superpowers/specs/2026-12-17-gbcms-genotyped-maf-amendment.md` (Rulings 1, 2, 7); references to them below describe the code as it was when this note was written.

Status: cause is NOT in the pipeline config; most likely a stale locally cached
`neoantigen-editing:1.1` image. No code change made. Real runs (docker) were not possible.

## Evidence (static / registry, no container run)
1. `nextflow config -flat` for `-profile test,docker` vs `-profile test_go,docker`
   (and `-c conf/test_go.config`): the only differences are params (`netmhc3`,
   `run_phylowgs`, `phylowgs_engine`, profile name) and timestamps. No `withName`/
   `withLabel` selector, container, containerOptions, beforeScript, ext.* or env
   differs for NEOANTIGENEDITING_ALIGNTOIEDB. Both use the module's hardcoded
   `ghcr.io/mskcc-omics-workflows/neoantigen-editing:1.1`.
2. The script is not shipped by the pipeline (`bin/` has only neoedit_pair.py,
   select_sample_view.py; module has no resources/). It must be on PATH in the image
   (`/usr/bin/NeoantigenEditing`, set via image ENV PATH).
3. Git history: commit 0df7184 (Aug 24) pinned `:1.1-amd64` because the plain `:1.1`
   tag was a stale pre-fix image producing exactly this error; commit 9caa649 (Sep 2)
   reverted it once the manifest was re-stitched.
4. Registry check today (anonymous ghcr pull-token, manifest/config only): `:1.1` is an
   OCI index containing amd64 (c5ae2a18...) and arm64 (dd20e327...); the amd64 entry is
   identical to `:1.1-amd64`. Both image configs (built 2026-08-27) have
   `PATH=/usr/bin/NeoantigenEditing:...`. So the registry's `:1.1` is currently good.

## Ranked hypotheses
1. (most likely) The machine that ran the Go e2e has a local `:1.1` image pulled before
   2026-08-27 (the stale one). Docker/Nextflow does not re-pull an existing tag. The
   Python run worked because it ran elsewhere/after a pull, or in a stub run
   (`conf/test.config` is described as a stub-path profile; stubs never call the script).
2. Go and Python runs resolved different platforms (arm64 vs amd64) with different cached
   images. Registry shows both archs now fixed, so only a stale cache would differ.
3. A task-level env difference (e.g. `-u`/runOptions altering PATH). No evidence in config.

## Command to run once docker/Iris is available
    docker image inspect ghcr.io/mskcc-omics-workflows/neoantigen-editing:1.1 \
      --format '{{.Id}} {{.Created}} {{.Config.Env}}'
    # expect Created >= 2026-08-27 and PATH starting /usr/bin/NeoantigenEditing
    docker run --rm ghcr.io/mskcc-omics-workflows/neoantigen-editing:1.1 \
      which align_neoantigens_to_IEDB.py
    # if stale/missing: docker rmi that image (or docker pull) and re-run
    nextflow run . -profile test,docker -c conf/test_go.config --phylowgs_engine go --outdir /tmp/t0
    # and compare the container digest in .command.run of both engines
    # On Iris/singularity: clear the cached .sif for this image.
