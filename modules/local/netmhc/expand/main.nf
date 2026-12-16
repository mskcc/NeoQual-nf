process PEPTIDE_EXPAND {
    tag "$meta.id"
    label 'process_single'
    container "ghcr.io/mskcc-omics-workflows/neoantigen-utils-base:1.6.1"

    // INTERFACE CONTRACT: results is the FORMATTED TSV of a netMHCpan peptide-list run
    // (-p -inptype 1, after NEOANTIGENUTILS_FORMATNETMHCPAN and, when scattered, after the chunk
    // merge: Identity is PEPLIST and pos is 1 in every row); expansion is the PEPTIDE_DEDUPE table
    // of the same run. hlaString is the SAME value the netMHCpan task was given (either spelling):
    // the results must carry exactly those alleles, so a merge that lost a whole allele block
    // fails here instead of producing a short, self-consistent TSV. The emitted TSV keeps the
    // results file NAME (what generate_input consumes) with pos and Identity restored; inputs are
    // staged into subdirectories so the output never resolves to an input symlink. Any missing or
    // unused (allele, sequence) fails the task.
    input:
    tuple val(meta), path(results, stageAs: 'results/*'), path(expansion, stageAs: 'expansion/*'), val(hlaString)

    output:
    tuple val(meta), path("${results.name.tokenize('/')[-1]}") , emit: tsv
    path "versions.yml"                                        , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def res_list = results instanceof List ? results : [results]
    def exp_list = expansion instanceof List ? expansion : [expansion]
    if (res_list.size() != 1 || exp_list.size() != 1) {
        error "PEPTIDE_EXPAND (${meta.id}): expected one results TSV and one expansion TSV, got results=${res_list.size()} expansion=${exp_list.size()}"
    }
    def out_name = results.name.tokenize('/')[-1]
    def hla = hlaString.toString().trim()
    if (!hla) {
        error "PEPTIDE_EXPAND (${meta.id}): the HLA string is empty; the expected alleles are required"
    }
    """
    expand_netmhc.py \\
        --results ${results} \\
        --expansion ${expansion} \\
        --alleles '${hla}' \\
        --out ${out_name} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """

    stub:
    def out_name = results.name.tokenize('/')[-1]
    """
    printf 'pos\\tMHC\\tpeptide\\tcore\\tOF\\tGp\\tGl\\tIp\\tIl\\ticore\\tIdentity\\tscore_el\\trank_el\\tscore_ba\\trank_ba\\taffinity\\n' > ${out_name}

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """
}
