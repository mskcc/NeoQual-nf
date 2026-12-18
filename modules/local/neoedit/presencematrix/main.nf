// One single-quoted shell word (defence in depth: ids are also restricted by the samplesheet schema).
def presenceShellQuote(s) {
    return "'" + s.toString().replace("'", "'\\''") + "'"
}

process NEOEDIT_PRESENCEMATRIX {
    tag "$pmeta.id"
    label 'process_single'
    container "ghcr.io/mskcc-omics-workflows/neoantigen-utils-base:1.6.1"

    // INTERFACE CONTRACT: one task per PATIENT (per engine, if both engines run), not per view.
    // `neoantigens_tsv` is ONE view's union neoantigen table of that patient -- every view of a
    // patient/engine has the same neoantigens[] (invariant I6), so any one of them is the
    // patient's union; pick it deterministically (the primary tumor's view) so the task hash is
    // stable. `tumor_ids`/`tumor_mafs` are parallel lists of every tumor of the patient, the
    // post-MAF_NORMALISECHROM MAFs the union was built from.
    // Inputs are staged under subdirectories and the output is `<patient>.neoantigen_presence.tsv`
    // in the task dir, so it can never resolve to an input symlink.
    input:
    tuple val(pmeta), val(tumor_ids), path(tumor_mafs, stageAs: 'maf?/*'),
          path(neoantigens_tsv, stageAs: 'tsv/*')

    output:
    tuple val(pmeta), path("*.neoantigen_presence.tsv"), emit: presence
    path "versions.yml"                                , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${pmeta.id}"
    def maf_list = tumor_mafs instanceof List ? tumor_mafs : [tumor_mafs]
    def id_list = tumor_ids instanceof List ? tumor_ids : [tumor_ids]
    if (maf_list.size() != id_list.size()) {
        error "NEOEDIT_PRESENCEMATRIX (${pmeta.id}): tumor_ids=${id_list.size()} tumor_mafs=${maf_list.size()} differ in length"
    }
    def maf_specs = [id_list, maf_list].transpose().collect { t, m -> presenceShellQuote("${t}=${m}") }.join(' ')
    """
    presence_matrix.py \\
        --neoantigens-tsv ${neoantigens_tsv} \\
        --all-tumors-mafs ${maf_specs} \\
        --out ${presenceShellQuote("${prefix}.neoantigen_presence.tsv")} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """

    // Stub: the real header for two tumors with one plausible shared row.
    stub:
    def prefix = task.ext.prefix ?: "${pmeta.id}"
    def id_list = tumor_ids instanceof List ? tumor_ids : [tumor_ids]
    def cols = id_list.sort(false).join('\\t')
    def flags = id_list.collect { 'TRUE' }.join('\\t')
    """
    printf 'id\\tmutation_id\\tGene\\tHLA_gene_id\\tsequence\\t${cols}\\tn_tumors\\nNEO1\\t1_1000000_C_T\\tGENEA\\tHLA-A*02:01\\tAVAAAAAAA\\t${flags}\\t${id_list.size()}\\n' > ${prefix}.neoantigen_presence.tsv

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: stub
	END_VERSIONS
    """
}
