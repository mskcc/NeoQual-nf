process NEOEDIT_PERTUMORCOUNTS {
    tag "$meta.id"
    label 'process_single'
    container "ghcr.io/mskcc-omics-workflows/neoantigen-utils-base:1.6.1"

    // INTERFACE CONTRACT: one task per VIEW (patient x tumor x engine) in patient-level mode.
    // `neoantigens_tsv`, `view_input` and `annotated_json` must come from ONE join on the view
    // meta: view_input is NEOANTIGENUTILS_NEOANTIGENINPUT's *_input.json (the only file that
    // still has clone_mutations), annotated_json is NEOANTIGEN_EDITING's *_annotated.json of the
    // SAME view, and neoantigens_tsv is that view's union table from
    // NEOANTIGENUTILS_CONVERTANNOTJSON. The script cross-checks the pair by rebuilding
    // neoantigen_load and failing on a mismatch.
    // `tumor_ids` and `tumor_mafs` are parallel lists of EVERY tumor of the patient, built from
    // one rank-sorted stream (same rule as PATIENT_UNION_MAF); meta.sample_id must be one of
    // tumor_ids, and the MAFs must be the per-tumor MAFs AFTER MAF_NORMALISECHROM, i.e. the same
    // spelling the union MAF was built from -- otherwise every neoantigen is unresolvable and the
    // task fails rather than reporting 0.
    // Inputs are staged under subdirectories and the outputs are `<prefix>.*` in the task dir, so
    // no output path can resolve to an input symlink (the union table is `<id>_neoantigens.tsv`,
    // the output `<id>.neoantigens.tsv`).
    input:
    tuple val(meta), val(tumor_ids), path(tumor_mafs, stageAs: 'maf?/*'),
          path(neoantigens_tsv, stageAs: 'tsv/*'), path(view_input, stageAs: 'json/*'),
          path(annotated_json, stageAs: 'json_annot/*')

    output:
    tuple val(meta), path("*.neoantigens.tsv")      , emit: neoantigens
    tuple val(meta), path("*.per_tumor_counts.tsv") , emit: counts
    tuple val(meta), path("*.tree_nodes.tsv")       , emit: tree_nodes
    path "versions.yml"                             , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def tumor = meta.sample_id ?: meta.id
    def maf_list = tumor_mafs instanceof List ? tumor_mafs : [tumor_mafs]
    def id_list = tumor_ids instanceof List ? tumor_ids : [tumor_ids]
    if (maf_list.size() != id_list.size()) {
        error "NEOEDIT_PERTUMORCOUNTS (${meta.id}): tumor_ids=${id_list.size()} tumor_mafs=${maf_list.size()} differ in length"
    }
    if (!id_list.contains(tumor)) {
        error "NEOEDIT_PERTUMORCOUNTS (${meta.id}): tumor '${tumor}' is not among tumor_ids ${id_list}"
    }
    def own_maf = maf_list[id_list.indexOf(tumor)]
    def maf_specs = [id_list, maf_list].transpose().collect { t, m -> "${t}=${m}" }.join(' ')
    """
    per_tumor_counts.py \\
        --tumor ${tumor} \\
        --maf ${own_maf} \\
        --all-tumors-mafs ${maf_specs} \\
        --neoantigens-tsv ${neoantigens_tsv} \\
        --input-json ${view_input} \\
        --annotated-json ${annotated_json} \\
        --out-prefix ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """

    // The stub cannot compute anything (the stubbed upstream JSONs are empty), so it writes the
    // real column layouts with one plausible row each, so downstream column plumbing and the
    // collectFile header are exercised with real numbers rather than NA.
    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def tumor = meta.sample_id ?: meta.id
    """
    printf 'id\\tmutation_id\\tGene\\tHLA_gene_id\\tsequence\\tWT_sequence\\tmutated_position\\tKd\\tKdWT\\tR\\tlogC\\tlogA\\tquality\\tNMD\\tgit_branch\\n' > ${prefix}.neoantigens.tsv
    printf 'view\\ttumor\\tn_variants_union\\tn_variants_called_in_tumor\\tn_variants_private_to_tumor\\tn_neoantigens_union\\tn_neoantigens_called_in_tumor\\tn_mut_with_neoantigen_called_in_tumor\\n%s\\t%s\\t27\\t24\\t3\\t27\\t24\\t24\\n' '${prefix}' '${tumor}' > ${prefix}.per_tumor_counts.tsv
    printf 'sample_id\\ttree_idx\\tclone_id\\tparent\\tX\\tx\\tTMB\\tneoantigen_load\\tNA_Mut\\tF_I\\tF_P\\tneoantigen_load_called\\tNA_Mut_called\\n%s\\t1\\t0\\t-1\\t1.0\\t0.0\\t0\\t0\\t0\\t0.0\\t0\\t0\\t0\\n' '${tumor}' > ${prefix}.tree_nodes.tsv

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: stub
	END_VERSIONS
    """
}
