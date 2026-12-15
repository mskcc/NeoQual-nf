process PHYLOWGS_MULTIEVOLVEGO {
    tag "$meta.id"
    label 'process_high'
    // Image built from the go-port branch Dockerfile at mskcc/phylowgs (PhyloWGS_refactor/Dockerfile).
    // Not yet published to ghcr — temporarily published to orgeraj/phylowgs-go on Docker Hub
    // (multi-arch: linux/amd64 + linux/arm64) for cohort testing until the ghcr image lands.
    // Needs the explicit docker.io/ host, or nextflow.config's `docker.registry = 'quay.io'`
    // default gets prepended to this bare `user/repo` reference.
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://docker.io/orgeraj/phylowgs-go:go-native-3b381c0':
        'docker.io/orgeraj/phylowgs-go:go-native-3b381c0' }"

    input:
    tuple val(meta), path(cnv_data), path(ssm_data)

    output:
    tuple val(meta), path("chains/trees.zip"), path("chains/mutlist.json"), emit: trees
    tuple val(meta), path("chains/best_tree.json"), emit: best_tree
    tuple val(meta), path("chains/mutlist.json")  , emit: mutlist
    tuple val(meta), path("chains/summary.json")  , emit: summary
    path "versions.yml"                           , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // params.phylowgs_go_bin: optional absolute path to a phylowgs-go binary to use instead of the one baked into
    // the container (testing a build without publishing an image; the path must be visible inside the container)
    def go_bin = params.phylowgs_go_bin ?: 'phylowgs-go'

    """
    ${go_bin} \\
        ${args} \\
        -O chains \\
        -D ${prefix} \\
        ${ssm_data} \\
        ${cnv_data}

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    phylowgs_go: \$PHYLOWGS_GO_TAG
	END_VERSIONS
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir chains
    touch chains/trees.zip chains/best_tree.json chains/mutlist.json chains/summary.json

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    phylowgs_go: \${PHYLOWGS_GO_TAG:-stub}
	END_VERSIONS
    """
}
