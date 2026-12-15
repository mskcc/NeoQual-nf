process PHYLOWGS_WRITERESULTSGO {
    tag "$meta.id"
    label 'process_medium'
    // Native Go `phylowgs-go write-results` (same CLI/output as Python write_results.py), shipped in the
    // phylowgs-go image. Needs the explicit docker.io/ host (see PHYLOWGS_MULTIEVOLVEGO).
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://docker.io/orgeraj/phylowgs-go:go-native-3b381c0':
        'docker.io/orgeraj/phylowgs-go:go-native-3b381c0' }"

    input:
    tuple val(meta), path(trees), path(mutlist)

    output:
    tuple val(meta), path("*.summ.json.gz")     , emit: summ
    tuple val(meta), path("*.muts.json.gz")     , emit: muts
    tuple val(meta), path("*.mutass.zip")       , emit: mutass
    path "versions.yml"                         , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    phylowgs-go write-results \\
        ${args} \\
        --include-ssm-names \\
        ${prefix} \\
        ${trees} \\
        ${mutlist} \\
        ${prefix}.summ.json.gz \\
        ${prefix}.muts.json.gz \\
        ${prefix}.mutass.zip
    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    phylowgs_go: \$PHYLOWGS_GO_TAG
	END_VERSIONS
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.summ.json.gz
    touch ${prefix}.muts.json.gz
    touch ${prefix}.mutass.zip

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    phylowgs_go: \${PHYLOWGS_GO_TAG:-stub}
	END_VERSIONS
    """
}
