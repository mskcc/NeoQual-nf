// One single-quoted shell word (a patient id may hold any character the samplesheet allows).
def unionShellQuote(s) {
    return "'" + s.toString().replace("'", "'\\''") + "'"
}

process PATIENT_UNION_MAF {
    tag "$pmeta.id"
    label 'process_single'
    container "ghcr.io/mskcc-omics-workflows/neoantigen-utils-base:1.6.1"

    // INTERFACE CONTRACT: sample_ids and mafs are parallel lists built from ONE rank-sorted
    // stream (same rule as PHYLOWGS_CREATEINPUTMULTI). The FIRST maf is the primary tumor:
    // its row is the representative of every shared variant. Files are staged into maf<k>/
    // so identical basenames cannot collide.
    // fai: the .fai of params.gbcms_fasta (the FASTA GBCMS genotypes against). The GBCMS site
    // list is written in its contig style (`chr1` or `1`), from the same representative rows
    // as the union MAF, so the two can never drift (amendment 2026-12-17, Rulings 3-4).
    // The .fai's contig lengths also bound every site position, and fasta (params.gbcms_fasta,
    // plain text) is read through the .fai's offsets for a reference-allele spot check of up to
    // 200 SNP sites (Ruling 21; threshold via ext.args --max-ref-mismatch-frac). `[]` skips the
    // spot check (ref_check = skipped_no_fasta in the metrics); the pipeline always passes it.
    input:
    tuple val(pmeta), val(sample_ids), path(mafs, stageAs: 'maf?/*')
    path fai
    path fasta

    output:
    tuple val(pmeta), path("${pmeta.id}.union.maf")        , emit: maf
    tuple val(pmeta), path("${pmeta.id}.union_metrics.tsv"), emit: metrics
    tuple val(pmeta), path("${pmeta.id}.gbcms_sites.maf")  , emit: sites
    path "versions.yml"                                    , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def maf_list = mafs instanceof List ? mafs : [mafs]
    def id_list  = sample_ids instanceof List ? sample_ids : [sample_ids]
    if (maf_list.size() != id_list.size()) {
        error "PATIENT_UNION_MAF (${pmeta.id}): sample_ids=${id_list.size()} mafs=${maf_list.size()} differ in length"
    }
    def maf_args = maf_list.collect { "${it}" }.join(' ')
    def args = task.ext.args ?: ''
    def fasta_arg = fasta ? "--fasta ${fasta}" : ''
    """
    union_maf.py \\
        --mafs ${maf_args} \\
        --patient ${unionShellQuote(pmeta.id)} \\
        --out ${unionShellQuote("${pmeta.id}.union.maf")} \\
        --metrics ${unionShellQuote("${pmeta.id}.union_metrics.tsv")} \\
        --fai ${fai} \\
        --gbcms-sites ${unionShellQuote("${pmeta.id}.gbcms_sites.maf")} \\
        ${fasta_arg} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """

    stub:
    def args = task.ext.args ?: ''
    """
    # the resolved ext.args, for tests (stub-only, not an output)
    printf '%s\\n' '${args}' > .stub_ext_args
    touch ${unionShellQuote("${pmeta.id}.union.maf")}
    touch ${unionShellQuote("${pmeta.id}.gbcms_sites.maf")}
    printf 'metric\\tvalue\\n' > ${unionShellQuote("${pmeta.id}.union_metrics.tsv")}

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """
}
