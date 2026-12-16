process PEPTIDE_RESTORE_IDS {
    tag "$meta.id"
    label 'process_single'
    container "ghcr.io/mskcc-omics-workflows/neoantigen-utils-base:1.6.1"

    // INTERFACE CONTRACT: tsv is ONE formatted netMHCpan/netMHCstabpan TSV (Identity column)
    // from a run on a PEPTIDE_RENAME_IDS FASTA; sidecar is that rename's peptide_ids.tsv (same
    // MUT/WT side). Any Identity absent from the sidecar fails the task (never dropped). The
    // restored TSV keeps the input's file name (input staged into renamed/), so it is a drop-in
    // for the legacy TSV.
    input:
    tuple val(meta), path(tsv, stageAs: 'renamed/*'), path(sidecar, stageAs: 'sidecar/*')

    output:
    tuple val(meta), path("${tsv.name.tokenize('/')[-1]}"), emit: tsv
    path "versions.yml"                                  , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def tsv_list  = tsv instanceof List ? tsv : [tsv]
    def side_list = sidecar instanceof List ? sidecar : [sidecar]
    if (tsv_list.size() != 1 || side_list.size() != 1) {
        error "PEPTIDE_RESTORE_IDS (${meta.id}): expected exactly one TSV and one sidecar, got tsv=${tsv_list.size()} sidecar=${side_list.size()}"
    }
    // tsv.name is the STAGED name (renamed/<file>); write to the bare file name so the output
    // never goes through the input symlink.
    def out_name = tsv.name.tokenize('/')[-1]
    """
    restore_peptide_ids.py \\
        --tsv ${tsv} \\
        --sidecar ${sidecar} \\
        --out ${out_name}

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """

    stub:
    """
    touch ${tsv.name.tokenize('/')[-1]}

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """
}
