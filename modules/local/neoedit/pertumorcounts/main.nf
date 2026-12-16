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
    // Outputs: `<prefix>_neoantigens.tsv` (Option B, convertannotjson columns, filtered rows),
    // `<prefix>.annotated.json` + `<prefix>.input.json` (the view's JSONs restricted to this tumor:
    // what neoantigen-utils' cbioportal_export takes as annotated_json / tree_json -- tree fields
    // untouched, per-node neoantigen_load_called/NA_Mut_called appended), `<prefix>.per_tumor_counts.tsv`
    // and `<prefix>.clone_called_counts.tsv` (no frequency columns: X/x live in the annotated JSON).
    // Inputs are staged under subdirectories and the outputs are written in the task dir, so no
    // output path can resolve to an input symlink (the union table is also `<id>_neoantigens.tsv`).
    input:
    tuple val(meta), val(tumor_ids), path(tumor_mafs, stageAs: 'maf?/*'),
          path(neoantigens_tsv, stageAs: 'tsv/*'), path(view_input, stageAs: 'json/*'),
          path(annotated_json, stageAs: 'json_annot/*')

    output:
    tuple val(meta), path("*_neoantigens.tsv")        , emit: neoantigens
    tuple val(meta), path("*.annotated.json")         , emit: annotated_json
    tuple val(meta), path("*.input.json")             , emit: tree_json
    tuple val(meta), path("*.per_tumor_counts.tsv")   , emit: counts
    tuple val(meta), path("*.clone_called_counts.tsv"), emit: clone_counts
    path "versions.yml"                               , emit: versions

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

    // Stub: the real column layouts; every count is NA and the view is tagged STUB, so a stub row
    // can never be mistaken for a computed one.
    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def tumor = meta.sample_id ?: meta.id
    """
    printf 'id\\tmutation_id\\tGene\\tHLA_gene_id\\tsequence\\tWT_sequence\\tmutated_position\\tKd\\tKdWT\\tR\\tlogC\\tlogA\\tquality\\tNMD\\tgit_branch' > ${prefix}_neoantigens.tsv
    printf 'view\\ttumor\\tn_variants_union\\tn_variants_called_in_tumor\\tn_variants_private_to_tumor\\tn_missense_called_in_tumor\\tn_neoantigens_union\\tn_neoantigens_called_in_tumor\\tn_neoantigens_eligible_called_in_tumor\\tn_mut_with_neoantigen_called_in_tumor\\tn_mutations_removed\\tn_neoantigens_removed\\nSTUB_%s\\t%s\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\n' '${prefix}' '${tumor}' > ${prefix}.per_tumor_counts.tsv
    printf 'tree_rank\\ttree_key\\tscore\\tclone_id\\tneoantigen_load\\tNA_Mut\\tneoantigen_load_called\\tNA_Mut_called\\n' > ${prefix}.clone_called_counts.tsv
    echo '{}' > ${prefix}.annotated.json
    echo '{}' > ${prefix}.input.json

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: stub
	END_VERSIONS
    """
}
