process PHYLOWGS_SELECTVIEW {
    tag "$meta.id"
    label 'process_single'
    container "ghcr.io/mskcc-omics-workflows/neoantigen-utils-base:1.6.1"

    input:
    tuple val(meta), path(summ)

    output:
    tuple val(meta), path("*.summ.json.gz"), emit: summ
    path "versions.yml"                    , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    select_sample_view.py \\
        --summ ${summ} \\
        --index ${meta.idx} \\
        --out ${meta.id}.summ.json.gz

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """

    stub:
    """
    echo '{"trees": {}}' | gzip > ${meta.id}.summ.json.gz

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: stub
	END_VERSIONS
    """
}
