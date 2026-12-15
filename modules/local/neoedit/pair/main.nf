process NEOEDIT_PAIR {
    tag "$meta.id"
    label 'process_low'
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://ghcr.io/mskcc-omics-workflows/neoantigen-editing:1.1':
        'ghcr.io/mskcc-omics-workflows/neoantigen-editing:1.1' }"

    // Needs python3 with numpy/scipy/pandas (neoantigen-editing:1.1 installs them via apt;
    // UNVERIFIED by a real container run) and bin/neoedit_pair.py on PATH (pipeline bin/).
    input:
    tuple val(meta), path(primary_json), path(later_json)

    output:
    tuple val(meta), path("*.step4.json")       , emit: step4
    tuple val(meta), path("*.step3_clones.tsv") , emit: step3
    tuple val(meta), path("*.tilde.json")       , emit: annotated
    path "versions.yml"                         , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    neoedit_pair.py \\
        --primary ${primary_json} \\
        --later ${later_json} \\
        --engine ${meta.engine} \\
        --prefix ${meta.id} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	    pandas: \$(python3 -c 'import pandas; print(pandas.__version__)')
	    scipy: \$(python3 -c 'import scipy; print(scipy.__version__)')
	END_VERSIONS
    """

    stub:
    """
    echo '{}' > ${meta.id}.step4.json
    touch ${meta.id}.step3_clones.tsv
    echo '{}' > ${meta.id}.primary.tilde.json
    echo '{}' > ${meta.id}.later.tilde.json

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: stub
	    pandas: stub
	    scipy: stub
	END_VERSIONS
    """
}
