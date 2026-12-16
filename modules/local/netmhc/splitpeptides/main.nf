process SPLIT_PEPTIDES {
    tag "$meta.id"
    label 'process_single'
    container "ghcr.io/mskcc-omics-workflows/neoantigen-utils-base:1.6.1"

    // INTERFACE CONTRACT: fasta is one or more peptide FASTAs that ONE netMHCpan run would read,
    // in the order it would read them (NETMHCPAN4 runs `cat inputFasta inputSVFasta`). Chunks
    // are sized by ENUMERATED 9/10-mer count (NETMHCPAN4 runs `-l 9,10`), a record is never split,
    // and chunk k is `<prefix>.chunk_<k zero-padded>.fa` (0-based; lexical order == numeric
    // order). The chunk size comes from ext.args (`--chunk-size N`, set from
    // params.netmhc_chunk_size in conf/modules.config); the script fails without it.
    // Outputs are new names in the task dir; inputs are staged under in<k>/, so an output can never
    // resolve to an input.
    input:
    tuple val(meta), path(fasta, stageAs: 'in?/*')

    output:
    tuple val(meta), path("*.chunk_[0-9]*.fa")      , emit: chunks
    tuple val(meta), path("*.chunk_manifest.tsv")   , emit: manifest
    path "versions.yml"                             , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def fa_list = fasta instanceof List ? fasta : [fasta]
    """
    split_peptides.py \\
        ${args} \\
        --prefix ${prefix} \\
        ${fa_list.join(' ')}

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.chunk_0000.fa
    printf 'chunk_index\\tfile\\tn_records\\tn_peptides\\n0\\t${prefix}.chunk_0000.fa\\t0\\t0\\n' > ${prefix}.chunk_manifest.tsv

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """
}
