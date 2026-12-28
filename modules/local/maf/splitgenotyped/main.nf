// Split one patient's GBCMS genotyped MAF (S rows per variant) into S per-sample MAFs carrying
// the union MAF's full annotation, the sample's real counts and a `called` TRUE/FALSE column
// (spec amendment 2026-12-17, Ruling 6; bin/split_genotyped_maf.py).

// The output names, in sample_ids (rank) order. Fails on what would make `--called id=path` or a
// file name ambiguous: lists of different length, a repeated id, an id that is empty or holds
// '=', '/' or whitespace.
def splitGenotypedNames(pmeta, sample_ids, called_mafs) {
    def ids    = sample_ids instanceof List ? sample_ids : [sample_ids]
    def called = called_mafs instanceof List ? called_mafs : [called_mafs]
    if (ids.size() != called.size()) {
        error "MAF_SPLITGENOTYPED (${pmeta.id}): sample_ids=${ids.size()} called_mafs=${called.size()} differ in length"
    }
    def dups = ids.countBy { it.toString() }.findAll { it.value > 1 }.keySet()
    if (dups) {
        error "MAF_SPLITGENOTYPED (${pmeta.id}): sample id(s) ${dups} repeated"
    }
    def bad = ids.findAll { !it.toString() || it.toString() =~ /[=\/\s]/ }
    if (bad) {
        error "MAF_SPLITGENOTYPED (${pmeta.id}): sample id(s) ${bad.collect { "'${it}'" }} empty or containing '=', '/' or whitespace"
    }
    return ids.collect { "split/${it}.genotyped.maf".toString() }
}

// One single-quoted shell word (ids are checked for '=', '/' and whitespace, not for shell syntax).
def splitShellQuote(s) {
    return "'" + s.toString().replace("'", "'\\''") + "'"
}

process MAF_SPLITGENOTYPED {
    tag "$pmeta.id"
    label 'process_single'
    container "ghcr.io/mskcc-omics-workflows/neoantigen-utils-base:1.6.1"

    // INTERFACE CONTRACT (as GBCMS_MULTI / PHYLOWGS_CREATEINPUTMULTI): sample_ids and called_mafs
    // are parallel lists built from ONE rank-sorted stream; called_mafs[k] is tumor k's own
    // pre-genotyping (MAF_NORMALISE_CHROM) MAF, which defines `called` for that tumor. Staged
    // into called<k>/ so identical basenames cannot collide.
    input:
    tuple val(pmeta), val(sample_ids), path(genotyped), path(union_maf), path(called_mafs, stageAs: 'called?/*')

    output:
    // Explicit names, not a glob: the list is in sample_ids (rank) order, and a missing file
    // fails the task (the module's check that what was written matches sample_ids).
    // Written under split/: the GBCMS input is itself `<patient>.genotyped.maf` in the task dir.
    tuple val(pmeta), path { splitGenotypedNames(pmeta, sample_ids, called_mafs) }, emit: mafs
    tuple val(pmeta), path("${pmeta.id}.genotype_metrics.tsv")                  , emit: metrics
    path "versions.yml"                                                          , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    splitGenotypedNames(pmeta, sample_ids, called_mafs)   // the input gates, before any work
    def ids    = sample_ids instanceof List ? sample_ids : [sample_ids]
    def called = called_mafs instanceof List ? called_mafs : [called_mafs]
    def called_args = ids.indexed().collect { i, id -> splitShellQuote("${id}=${called[i]}") }.join(' ')
    """
    mkdir split
    split_genotyped_maf.py \\
        --genotyped ${genotyped} \\
        --union ${union_maf} \\
        --samples ${ids.collect { splitShellQuote(it) }.join(' ')} \\
        --called ${called_args} \\
        --out-dir split \\
        --metrics ${splitShellQuote("${pmeta.id}.genotype_metrics.tsv")} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """

    stub:
    def args  = task.ext.args ?: ''
    def names = splitGenotypedNames(pmeta, sample_ids, called_mafs)
    """
    # the resolved ext.args, for tests (stub-only, not an output)
    printf '%s\\n' '${args}' > .stub_ext_args
    mkdir split
    touch ${names.join(' ')}
    printf 'metric\\tvalue\\n' > ${splitShellQuote("${pmeta.id}.genotype_metrics.tsv")}

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    python: \$(python3 --version | sed 's/Python //')
	END_VERSIONS
    """
}
