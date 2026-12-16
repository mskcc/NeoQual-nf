process HLA_CHECK {
    tag "$pmeta.id"
    label 'process_single'
    container "ghcr.io/mskcc-omics-workflows/neoantigen-utils-base:1.6.1"

    // INTERFACE CONTRACT: sample_ids, hla_strings and raw_hla are parallel lists built from
    // ONE rank-sorted stream (primary first). raw_hla are the POLYSOLVER files (staged as
    // raw<k>/ so equal basenames cannot collide); a raw-only difference WARNS, never fails. hla_strings are the values GENERATEHLASTRING
    // emits (the exact alleles netMHC is run with). Any difference between the tumors'
    // allele SETS fails the task (and so the run): possible contamination or sample mismatch.
    input:
    tuple val(pmeta), val(sample_ids), val(hla_strings), path(raw_hla, stageAs: 'raw?/*')

    output:
    tuple val(pmeta), path("${pmeta.id}.hla_check.txt"), emit: ok
    tuple val(pmeta), path("${pmeta.id}.hla_check_metrics.tsv"), emit: metrics
    path "versions.yml"                                , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def hla_list = hla_strings instanceof List ? hla_strings : [hla_strings]
    def id_list  = sample_ids instanceof List ? sample_ids : [sample_ids]
    def raw_list = raw_hla instanceof List ? raw_hla : [raw_hla]
    if (hla_list.size() != id_list.size() || raw_list.size() != id_list.size()) {
        error "HLA_CHECK (${pmeta.id}): sample_ids=${id_list.size()} hla_strings=${hla_list.size()} raw_hla=${raw_list.size()} differ in length"
    }
    def raw_args = raw_list.collect { "${it}" }.join(' ')
    def id_args  = id_list.collect { "'${it}'" }.join(' ')
    def writes = hla_list.withIndex().collect { s, k ->
        "printf '%s\\n' '${s.toString().replace("'", "'\\\\''")}' > hla_${k}.txt"
    }.join('\n    ')
    def files = (0..<hla_list.size()).collect { "hla_${it}.txt" }.join(' ')
    """
    ${writes}

    check_hla_equal.py --hla ${files} --raw ${raw_args} --sample-ids ${id_args} --metrics ${pmeta.id}.hla_check_metrics.tsv || { echo "HLA_CHECK failed for patient '${pmeta.id}': tumors have different HLA (tumor index 0 = primary)" >&2; exit 1; }
    echo "patient=${pmeta.id} n_tumors=${hla_list.size()} hla_equal=true" > ${pmeta.id}.hla_check.txt

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """

    stub:
    def hla_list = hla_strings instanceof List ? hla_strings : [hla_strings]
    def writes = hla_list.withIndex().collect { s, k ->
        "printf '%s\\n' '${s.toString().replace("'", "'\\\\''")}' > hla_${k}.txt"
    }.join('\n    ')
    def files = (0..<hla_list.size()).collect { "hla_${it}.txt" }.join(' ')
    def raw_list = raw_hla instanceof List ? raw_hla : [raw_hla]
    def id_list  = sample_ids instanceof List ? sample_ids : [sample_ids]
    def raw_args = raw_list.collect { "${it}" }.join(' ')
    def id_args  = id_list.collect { "'${it}'" }.join(' ')
    // The check itself is cheap stdlib python, so stub runs it for real.
    """
    ${writes}

    check_hla_equal.py --hla ${files} --raw ${raw_args} --sample-ids ${id_args} --metrics ${pmeta.id}.hla_check_metrics.tsv || { echo "HLA_CHECK failed for patient '${pmeta.id}': tumors have different HLA (tumor index 0 = primary)" >&2; exit 1; }
    echo "patient=${pmeta.id} n_tumors=${hla_list.size()} hla_equal=true" > ${pmeta.id}.hla_check.txt

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """
}
