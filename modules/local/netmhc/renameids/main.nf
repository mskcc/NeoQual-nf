process PEPTIDE_RENAME_IDS {
    tag "$meta.id"
    label 'process_single'
    container "ghcr.io/mskcc-omics-workflows/neoantigen-utils-base:1.6.1"

    // INTERFACE CONTRACT: fasta is ONE generateMutFasta primary FASTA (*.MUT.sequences.fa or
    // *.WT.sequences.fa, never *.altMUT.fa/*.altWT.fa) and maf is the MAF generateMutFasta was
    // run on: the legacy header does not carry the variant, so collisions can only be detected
    // against the MAF. The renamed FASTA keeps the input's file name (input staged into legacy/).
    // A non-empty collision report FAILS the task (John, 2026-12-16).
    input:
    tuple val(meta), path(fasta, stageAs: 'legacy/*'), path(maf, stageAs: 'maf/*')

    output:
    tuple val(meta), path("${fasta.name.tokenize('/')[-1]}")                , emit: fasta
    tuple val(meta), path("${fasta.baseName}.peptide_ids.tsv")             , emit: sidecar
    tuple val(meta), path("${fasta.baseName}.peptide_id_collisions.tsv")   , emit: collisions
    path "versions.yml"                                                    , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def fa_list  = fasta instanceof List ? fasta : [fasta]
    def maf_list = maf instanceof List ? maf : [maf]
    if (fa_list.size() != 1 || maf_list.size() != 1) {
        error "PEPTIDE_RENAME_IDS (${meta.id}): expected exactly one FASTA and one MAF, got fasta=${fa_list.size()} maf=${maf_list.size()}"
    }
    // fasta.name is the STAGED name (legacy/<file>); write to the bare file name so the output
    // never goes through the input symlink.
    def out_name = fasta.name.tokenize('/')[-1]
    """
    rename_peptide_ids.py \\
        --fasta ${fasta} \\
        --maf ${maf} \\
        --out-fasta ${out_name} \\
        --sidecar ${fasta.baseName}.peptide_ids.tsv \\
        --collisions ${fasta.baseName}.peptide_id_collisions.tsv \\
        --fail-on-collision

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """

    stub:
    """
    touch ${fasta.name.tokenize('/')[-1]}
    printf 'new_id\\tlegacy_id\\twt_or_mut\\twindow_len\\n' > ${fasta.baseName}.peptide_ids.tsv
    printf 'legacy_id\\treason\\tn_variants\\tn_records\\tnew_ids\\tmutation_keys\\thugo_symbols\\tmaf_row_indices\\n' > ${fasta.baseName}.peptide_id_collisions.tsv

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """
}
