// One single-quoted shell word (defence in depth: ids are also restricted by the samplesheet schema).
def viewmetricsShellQuote(s) {
    return "'" + s.toString().replace("'", "'\\''") + "'"
}

process NEOEDIT_VIEWMETRICS {
    tag "$meta.id"
    label 'process_single'
    container "ghcr.io/mskcc-omics-workflows/neoantigen-utils-base:1.6.4"

    // INTERFACE CONTRACT: view_input is the view's *_input.json straight from
    // NEOANTIGENUTILS_NEOANTIGENINPUT (generate_input.py output, BEFORE compute_fitness deletes
    // clone_mutations); summ is that same view's summ.json from PHYLOWGS_SELECTVIEW. They must
    // come from one join on the view meta, never from separate channels.
    // ext.args: '--fail-on-drop' exits non-zero when any joint SSM was dropped in this view.
    input:
    tuple val(meta), path(summ), path(view_input)

    output:
    tuple val(meta), path("*.ssm_metrics.tsv"), emit: metrics
    path "versions.yml"                       , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    view_ssm_metrics.py \\
        --summ ${summ} \\
        --input ${view_input} \\
        --out ${viewmetricsShellQuote("${meta.id}.ssm_metrics.tsv")} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """

    // The stub cannot compute the metric (the stubbed upstream *_input.json is empty), so it
    // writes a fixed, plausible row (a view that lost 3 of 27 joint SSMs, 1 partial clone) so
    // downstream column plumbing is exercised with real numbers rather than NA.
    stub:
    """
    printf 'n_ssm_joint\\tn_ssm_kept\\tn_ssm_dropped\\tfrac_ssm_dropped\\tn_clones_emptied\\tn_clones_partial\\n27\\t24\\t3\\t0.1111\\t0\\t1\\n' > ${meta.id}.ssm_metrics.tsv

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: stub
	END_VERSIONS
    """
}
