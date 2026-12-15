process PHYLOWGS_SELECTVIEW {
    tag "$meta.id"
    label 'process_single'
    // Stdlib-only python script (bin/select_sample_view.py); no python image exists elsewhere in the repo.
    // Explicit docker.io/ host: see PHYLOWGS_MULTIEVOLVEGO.
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://docker.io/library/python:3.11-slim':
        'docker.io/library/python:3.11-slim' }"

    input:
    tuple val(meta), path(summ)

    output:
    tuple val(meta), path("*.summ.json.gz"), emit: summ

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    select_sample_view.py \\
        --summ ${summ} \\
        --index ${meta.idx} \\
        --out ${meta.id}.summ.json.gz
    """

    stub:
    """
    echo '{"trees": {}}' | gzip > ${meta.id}.summ.json.gz
    """
}
