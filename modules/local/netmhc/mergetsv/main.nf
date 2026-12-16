process MERGE_NETMHC_TSV {
    tag "$meta.id"
    label 'process_single'
    container "ghcr.io/mskcc-omics-workflows/neoantigen-utils-base:1.6.1"

    // INTERFACE CONTRACT: tsvs are the FORMATNETMHCPAN outputs of ONE (sample, MUT|WT) scatter,
    // named `<id>.chunk_<k>_<rest>.tsv`, in ANY order; manifest is the SPLIT_PEPTIDES manifest of
    // that scatter. `chunk?/*` numbering is staging order and is NOT zero-padded: the script
    // orders by the chunk index parsed from each FILE name, never by staging order or dir name.
    // Output `<id>_<rest>.tsv` (the `.chunk_<k>` token removed) is written in the task dir, so it
    // never resolves to a staged input. Fails on a missing/duplicate/unknown chunk, a header or
    // allele-order mismatch, a closed-form row-count violation, and on any staged multi-transcript
    // file (*.altMUT.fa, *.altWT.fa, *transcript_map.tsv: not supported yet).
    input:
    tuple val(meta), path(tsvs, stageAs: 'chunk?/*'), path(manifest, stageAs: 'manifest/*')

    output:
    tuple val(meta), path("*.tsv")      , emit: tsv
    path "versions.yml"                 , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def tsv_list = tsvs instanceof List ? tsvs : [tsvs]
    """
    merge_netmhc_tsv.py \\
        ${args} \\
        --manifest ${manifest} \\
        ${tsv_list.join(' ')}

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """

    stub:
    def tsv_list = tsvs instanceof List ? tsvs : [tsvs]
    def out_name = tsv_list[0].name.tokenize('/')[-1].replaceFirst(/\.chunk_\d+/, '')
    """
    printf 'pos\\tMHC\\tpeptide\\tcore\\tOF\\tGp\\tGl\\tIp\\tIl\\ticore\\tIdentity\\tscore_el\\trank_el\\tscore_ba\\trank_ba\\taffinity\\n' > ${out_name}

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """
}
