process PATIENT_UNION_MAF {
    tag "$pmeta.id"
    label 'process_single'
    container "ghcr.io/mskcc-omics-workflows/neoantigen-utils-base:1.6.1"

    // INTERFACE CONTRACT: sample_ids and mafs are parallel lists built from ONE rank-sorted
    // stream (same rule as PHYLOWGS_CREATEINPUTMULTI). The FIRST maf is the primary tumor:
    // its row is the representative of every shared variant. Files are staged into maf<k>/
    // so identical basenames cannot collide.
    input:
    tuple val(pmeta), val(sample_ids), path(mafs, stageAs: 'maf?/*')

    output:
    tuple val(pmeta), path("${pmeta.id}.union.maf")        , emit: maf
    tuple val(pmeta), path("${pmeta.id}.union_metrics.tsv"), emit: metrics
    path "versions.yml"                                    , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def maf_list = mafs instanceof List ? mafs : [mafs]
    def id_list  = sample_ids instanceof List ? sample_ids : [sample_ids]
    if (maf_list.size() != id_list.size()) {
        error "PATIENT_UNION_MAF (${pmeta.id}): sample_ids=${id_list.size()} mafs=${maf_list.size()} differ in length"
    }
    def maf_args = maf_list.collect { "${it}" }.join(' ')
    """
    union_maf.py \\
        --mafs ${maf_args} \\
        --patient ${pmeta.id} \\
        --out ${pmeta.id}.union.maf \\
        --metrics ${pmeta.id}.union_metrics.tsv

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """

    stub:
    """
    touch ${pmeta.id}.union.maf
    printf 'metric\\tvalue\\n' > ${pmeta.id}.union_metrics.tsv

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """
}
