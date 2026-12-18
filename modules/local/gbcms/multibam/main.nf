// GetBaseCountsMultiSample over S BAMs of one patient against one site list (spec amendment
// 2026-12-17, Ruling 10). The msk `gbcms` module takes one BAM; this one takes S. Written so it can
// move upstream (mskcc-omics-workflows/modules) with only its include path changing.

// The `--omaf` header GBCMS 1.2.5 writes with its defaults (39 fixed columns + the three
// `--positive_count` columns). Used by the stub only; G7 checks it against the real binary.
def gbcmsOmafHeader() {
    return ('Hugo_Symbol Entrez_Gene_Id Center NCBI_Build Chromosome Start_Position End_Position Strand ' +
        'Variant_Classification Variant_Type Reference_Allele Tumor_Seq_Allele1 Tumor_Seq_Allele2 ' +
        'dbSNP_RS dbSNP_Val_Status Tumor_Sample_Barcode Matched_Norm_Sample_Barcode ' +
        'Match_Norm_Seq_Allele1 Match_Norm_Seq_Allele2 Tumor_Validation_Allele1 ' +
        'Tumor_Validation_Allele2 Match_Norm_Validation_Allele1 Match_Norm_Validation_Allele2 ' +
        'Verification_Status Validation_Status Mutation_Status Sequencing_Phase Sequence_Source ' +
        'Validation_Method Score BAM_File Sequencer t_ref_count t_alt_count n_ref_count n_alt_count ' +
        'Caller t_total_count t_variant_frequency ' +
        't_total_count_forward t_ref_count_forward t_alt_count_forward').split(' ').join('\t')
}

// One single-quoted shell word (ids are checked for ':' and whitespace, not for shell syntax).
def gbcmsShellQuote(s) {
    return "'" + s.toString().replace("'", "'\\''") + "'"
}

def gbcmsBaseName(f) {
    return f.toString().tokenize('/').last()
}

// One `--bam <id>:<bam>` per element, in list order. Fails before the task script runs on what
// GBCMS would reject or mis-parse: lists of different length, a repeated id (GBCMS exits on a
// duplicate sample), an id that is empty or holds `:` or whitespace, a BAM name holding `:`
// (GBCMS splits `--bam` on `:` and requires exactly two pieces), or an index that is not named
// for its BAM (bai[k] must be `<bam>.bai` or `<stem>.bai`, the two names GBCMS looks for; a
// transposed bais list would otherwise make GBCMS read a foreign index).
def gbcmsBamArgs(pmeta, sample_ids, bams, bais) {
    def ids      = sample_ids instanceof List ? sample_ids : [sample_ids]
    def bam_list = bams instanceof List ? bams : [bams]
    def bai_list = bais instanceof List ? bais : [bais]
    if (!(ids.size() == bam_list.size() && ids.size() == bai_list.size())) {
        error "GBCMS_MULTI (${pmeta.id}): sample_ids=${ids.size()} bams=${bam_list.size()} bais=${bai_list.size()} differ in length"
    }
    def dups = ids.countBy { it.toString() }.findAll { it.value > 1 }.keySet()
    if (dups) {
        error "GBCMS_MULTI (${pmeta.id}): sample id(s) ${dups} repeated; GBCMS needs one BAM per unique sample name"
    }
    def bad = ids.findAll { !it.toString() || it.toString() =~ /[:\s]/ }
    if (bad) {
        error "GBCMS_MULTI (${pmeta.id}): sample id(s) ${bad.collect { "'${it}'" }} empty or containing ':' or whitespace (GBCMS splits --bam on ':')"
    }
    def bad_bams = bam_list.findAll { it.toString().contains(':') }
    if (bad_bams) {
        error "GBCMS_MULTI (${pmeta.id}): BAM name(s) ${bad_bams} contain ':' (GBCMS splits --bam on ':')"
    }
    def unpaired = bam_list.indexed().findAll { i, b ->
        def bam = gbcmsBaseName(b)
        def bai = gbcmsBaseName(bai_list[i])
        !(bai == "${bam}.bai" || (bam.endsWith('.bam') && bai == bam[0..-5] + '.bai'))
    }
    if (unpaired) {
        error "GBCMS_MULTI (${pmeta.id}): index not named for its BAM at position(s) " +
            unpaired.collect { i, b -> "${i}: ${gbcmsBaseName(b)} vs ${gbcmsBaseName(bai_list[i])}" }.join('; ') +
            " (expected <bam>.bai or <stem>.bai)"
    }
    return ids.indexed().collect { i, id -> "--bam ${gbcmsShellQuote("${id}:${bam_list[i]}")}" }.join(' ')
}

process GBCMS_MULTI {
    tag "$pmeta.id"
    label 'process_medium'
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://ghcr.io/msk-access/gbcms:1.2.5':
        'ghcr.io/msk-access/gbcms:1.2.5' }"

    // INTERFACE CONTRACT (copied from PHYLOWGS_CREATEINPUTMULTI): sample_ids, bams and bais are
    // three parallel lists and MUST be built from ONE rank-sorted stream of per-tumor tuples
    // (the same stream the union MAF and the joint PhyloWGS input use: sort by idx, then collect
    // each column), never from separately joined or separately sorted channels. Element k is
    // tumor idx k; its BAM and index are staged together into bam<k+1>/, so identical basenames
    // cannot collide and GBCMS finds `<name>.bai` or `<name>.bam.bai` next to the BAM.
    input:
    tuple val(pmeta), val(sample_ids), path(bams, stageAs: 'bam?/*'), path(bais, stageAs: 'bam?/*'), path(sites_maf)
    path fasta
    path fai

    output:
    tuple val(pmeta), path("${pmeta.id}.genotyped.maf"), emit: maf
    path "versions.yml"                                , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args     = task.ext.args ?: ''
    def bam_args = gbcmsBamArgs(pmeta, sample_ids, bams, bais)
    def n_bams   = (sample_ids instanceof List ? sample_ids : [sample_ids]).size()
    // --omaf is not an ext.arg: the output format is a contract with MAF_SPLITGENOTYPED.
    """
    GetBaseCountsMultiSample \\
        --fasta ${fasta} \\
        --maf ${sites_maf} \\
        --omaf \\
        --output ${gbcmsShellQuote("${pmeta.id}.genotyped.maf")} \\
        ${bam_args} \\
        ${args}

    # Post-run gate: GBCMS must have written rows for every one of the ${n_bams} --bam sample(s).
    # A header-only or partial table is a failure, never an output.
    awk -F'\\t' -v s=${n_bams} -v f=${gbcmsShellQuote("${pmeta.id}.genotyped.maf")} '
        NR == 1 { for (i = 1; i <= NF; i++) if (\$i == "Tumor_Sample_Barcode") c = i; next }
        { n++; if (c) seen[\$c] = 1 }
        END {
            k = 0; for (x in seen) k++
            if (!c)     { print "GBCMS_MULTI: no Tumor_Sample_Barcode column in " f > "/dev/stderr"; exit 1 }
            if (n == 0) { print "GBCMS_MULTI: " f " has 0 data rows" > "/dev/stderr"; exit 1 }
            if (k != s) { print "GBCMS_MULTI: " f " has " k " distinct Tumor_Sample_Barcode value(s), expected " s > "/dev/stderr"; exit 1 }
        }' ${gbcmsShellQuote("${pmeta.id}.genotyped.maf")}

    # --help exits 1, so the pipeline is guarded; an empty version is an error, never recorded
    gbcms_version=\$( { GetBaseCountsMultiSample --help 2>&1 || true; } | sed -n 's/^GetBaseCountsMultiSample //p' | head -n 1)
    if [ -z "\$gbcms_version" ]; then
        echo "GBCMS_MULTI: could not read the GetBaseCountsMultiSample version from --help" >&2; exit 1
    fi

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    gbcms: \$gbcms_version
	END_VERSIONS
    """

    stub:
    def args = task.ext.args ?: ''
    gbcmsBamArgs(pmeta, sample_ids, bams, bais)
    """
    # the resolved ext.args, for tests (stub-only, not an output)
    printf '%s\\n' '${args}' > .stub_ext_args
    printf '%s\\n' '${gbcmsOmafHeader()}' > ${gbcmsShellQuote("${pmeta.id}.genotyped.maf")}

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    gbcms: 1.2.5
	END_VERSIONS
    """
}
