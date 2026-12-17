process SPLIT_PEPLIST {
    tag "$meta.id"
    label 'process_single'
    container "ghcr.io/mskcc-omics-workflows/neoantigen-utils-base:1.6.1"

    // INTERFACE CONTRACT: pep is ONE peptide list (PEPTIDE_DEDUPE's `unique.pep`: one peptide per
    // line, sorted, deduplicated) and chunkSize is the number of peptides per chunk - a VALUE input,
    // not ext.args, so the scatter subworkflow can pass params.netmhc_chunk_size without a
    // conf/modules.config entry. Chunk k is `<prefix>.chunk_<k zero-padded>.pep` (0-based; lexical
    // order == numeric order) and the manifest has exactly SPLIT_PEPTIDES' columns, so
    // MERGE_NETMHC_TSV merges peptide-list chunks unchanged. An empty list yields one empty chunk
    // (the real binary then prints no data row and the formatted TSV is header-only).
    // The script refuses a duplicated peptide and any character that is not an uppercase residue.
    // Inputs are staged under in/, so an output can never resolve to an input.
    input:
    tuple val(meta), path(pep, stageAs: 'in/*'), val(chunkSize)

    output:
    tuple val(meta), path("*.chunk_[0-9]*.pep")     , emit: chunks
    tuple val(meta), path("*.chunk_manifest.tsv")   , emit: manifest
    tuple val(meta), path("*.peplist_metrics.tsv")  , emit: metrics
    path "versions.yml"                             , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def size   = chunkSize as int
    if (size < 1) {
        error "SPLIT_PEPLIST (${meta.id}): chunk size must be >= 1, got ${chunkSize}"
    }
    """
    split_peplist.py \\
        --chunk-size ${size} \\
        --prefix ${prefix} \\
        --metrics ${prefix}.peplist_metrics.tsv \\
        ${args} \\
        ${pep}

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.chunk_0000.pep
    printf 'chunk_index\\tfile\\tn_records\\tn_peptides\\n0\\t${prefix}.chunk_0000.pep\\t0\\t0\\n' > ${prefix}.chunk_manifest.tsv
    printf 'n_peptides\\tn_blank_lines\\tn_chunks\\n0\\t0\\t1\\n' > ${prefix}.peplist_metrics.tsv

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """
}
