process MAF_NORMALISE_CHROM {
    tag "$meta.id"
    label 'process_single'
    container "ghcr.io/mskcc-omics-workflows/neoantigen-utils-base:1.6.1"

    // Patient-level mode only: PhyloWGS drops chr-prefixed MAF rows and names ssms bare, so each
    // per-tumor MAF gets bare chromosome names (bin/normalise_maf_chrom.py). The input is staged
    // under maf_in/ and the output name differs from any input name, so equal basenames cannot collide.
    input:
    tuple val(meta), path(maf, stageAs: 'maf_in/*')

    output:
    tuple val(meta), path("${meta.id}.bare_chrom.maf")     , emit: maf
    tuple val(meta), path("${meta.id}.chrom_metrics.tsv")  , emit: metrics
    path "versions.yml"                                    , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    normalise_maf_chrom.py \\
        --maf ${maf} \\
        --out ${meta.id}.bare_chrom.maf \\
        --metrics ${meta.id}.chrom_metrics.tsv

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """

    stub:
    """
    cp ${maf} ${meta.id}.bare_chrom.maf
    printf 'metric\\tvalue\\n' > ${meta.id}.chrom_metrics.tsv

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """
}
