process PEPTIDE_DEDUPE {
    tag "$meta.id"
    label 'process_single'
    container "ghcr.io/mskcc-omics-workflows/neoantigen-utils-base:1.6.1"

    // INTERFACE CONTRACT: fasta is ONE renamed peptide FASTA (PEPTIDE_RENAME_IDS output, ids
    // V<idx36>_<M|W>) and sidecar is that rename's peptide_ids.tsv (optional, used only to check
    // that every record id is known). Emits the unique 9/10-mer list for a netMHCpan peptide-list
    // run (-p -inptype 1) and the expansion table PEPTIDE_EXPAND joins back on. Inputs are staged
    // into subdirectories so no output path can resolve to an input symlink.
    input:
    tuple val(meta), path(fasta, stageAs: 'renamed/*'), path(sidecar, stageAs: 'sidecar/*')

    output:
    tuple val(meta), path("*.unique.pep")         , emit: pep
    tuple val(meta), path("*.expansion.tsv")      , emit: expansion
    tuple val(meta), path("*.dedupe_metrics.tsv") , emit: metrics
    path "versions.yml"                           , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def fa_list = fasta instanceof List ? fasta : [fasta]
    if (fa_list.size() != 1) {
        error "PEPTIDE_DEDUPE (${meta.id}): expected exactly one FASTA, got ${fa_list.size()}"
    }
    def side_list = sidecar == null ? [] : (sidecar instanceof List ? sidecar : [sidecar])
    if (side_list.size() > 1) {
        error "PEPTIDE_DEDUPE (${meta.id}): expected at most one sidecar, got ${side_list.size()}"
    }
    def side_arg = side_list ? "--sidecar ${side_list[0]}" : ''
    def base = fasta.name.tokenize('/')[-1].replaceAll(/\.(fa|fasta)$/, '')
    """
    dedupe_peptides.py \\
        --fasta ${fasta} \\
        ${side_arg} \\
        --out-pep ${base}.unique.pep \\
        --expansion ${base}.expansion.tsv \\
        --metrics ${base}.dedupe_metrics.tsv \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """

    stub:
    def base = fasta.name.tokenize('/')[-1].replaceAll(/\.(fa|fasta)$/, '')
    """
    touch ${base}.unique.pep
    printf 'new_id\\tpos\\tk\\tseq\\n' > ${base}.expansion.tsv
    printf 'n_records\\tn_short_records\\tn_records_with_nonstandard\\tn_nonstandard_residues\\tn_ids_mangled\\tn_expansion_rows\\tn_unique_peptides\\n0\\t0\\t0\\t0\\t0\\t0\\t0\\n' > ${base}.dedupe_metrics.tsv

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """
}
