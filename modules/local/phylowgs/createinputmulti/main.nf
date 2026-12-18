process PHYLOWGS_CREATEINPUTMULTI {
    tag "$pmeta.id"
    label 'process_low'
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://ghcr.io/mskcc-omics-workflows/phylowgs:v1.5.2-msk':
        'ghcr.io/mskcc-omics-workflows/phylowgs:v1.5.2-msk' }"

    // INTERFACE CONTRACT (Task 6 must honour this): sample_ids, mafs and cnvs are three
    // parallel lists and MUST be built from ONE rank-sorted stream of [idx, id, maf, cnv]
    // tuples (e.g. sort by idx, then collect each column), never from separately joined or
    // separately sorted channels. Element k is tumor idx k, labelled S<k+1> inside the script,
    // and sample_order.tsv maps k -> sample_ids[k]. Files are staged into maf<k>/ and cnv<k>/
    // so identical basenames (e.g. every PARSECNVS output is cnvs.txt) cannot collide.
    input:
    tuple val(pmeta), val(sample_ids), path(mafs, stageAs: 'maf?/*'), path(cnvs, stageAs: 'cnv?/*')

    output:
    tuple val(pmeta), path("cnv_data.txt"), path("ssm_data.txt"), emit: phylowgsinput
    tuple val(pmeta), path("sample_order.tsv")                   , emit: order
    path "versions.yml"                                          , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args      = task.ext.args ?: ''
    def maf_list  = mafs instanceof List ? mafs : [mafs]
    def cnv_list  = cnvs instanceof List ? cnvs : [cnvs]
    def id_list   = sample_ids instanceof List ? sample_ids : [sample_ids]
    if (!(maf_list.size() == cnv_list.size() && maf_list.size() == id_list.size())) {
        error "PHYLOWGS_CREATEINPUTMULTI (${pmeta.id}): sample_ids=${id_list.size()} mafs=${maf_list.size()} cnvs=${cnv_list.size()} differ in length"
    }
    def cnv_args  = cnv_list.indexed().collect { i, f -> "--cnvs S${i + 1}=${f}" }.join(' ')
    def type_args = maf_list.indexed().collect { i, f -> "--vcf-type S${i + 1}=maf" }.join(' ')
    def maf_args  = maf_list.indexed().collect { i, f -> "S${i + 1}=${f}" }.join(' ')
    def order_cmds = id_list.indexed().collect { i, id -> "printf '%s\\t%s\\n' ${i} '${id.toString().replace("'", "'\\''")}'" }.join('\n    ')
    """
    create_phylowgs_inputs.py \\
        ${cnv_args} \\
        ${args} \\
        ${type_args} \\
        ${maf_args} 1>&2

    { ${order_cmds}
    } > sample_order.tsv

    # Every ssm row must carry exactly ${maf_list.size()} comma-separated a and d values (one per sample)
    # and the file must have rows: a short row or a header-only file fails the task, never
    # reaches PhyloWGS (spec amendment 2026-12-17, Ruling 7).
    awk -F'\\t' -v s=${maf_list.size()} '
        NR == 1 { for (i = 1; i <= NF; i++) c[\$i] = i
                  if (!("a" in c) || !("d" in c)) { print "PHYLOWGS_CREATEINPUTMULTI: ssm_data.txt has no a/d column: " \$0 > "/dev/stderr"; nohdr = 1; exit 1 }
                  next }
        { n++
          na = split(\$c["a"], av, ","); nd = split(\$c["d"], dv, ",")
          if (na != s || nd != s) { bad++; if (!ex) ex = \$0 } }
        END {
            if (nohdr)   exit 1
            if (NR == 0) { print "PHYLOWGS_CREATEINPUTMULTI: ssm_data.txt is empty" > "/dev/stderr"; exit 1 }
            if (n == 0)  { print "PHYLOWGS_CREATEINPUTMULTI: ssm_data.txt has 0 ssm rows" > "/dev/stderr"; exit 1 }
            if (bad)     { print "PHYLOWGS_CREATEINPUTMULTI: " bad " of " n " ssm row(s) do not have exactly " s " a/d values, e.g. " ex > "/dev/stderr"; exit 1 }
        }' ssm_data.txt

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    phylowgs: \$PHYLOWGS_TAG
	END_VERSIONS
    """

    stub:
    def id_list   = sample_ids instanceof List ? sample_ids : [sample_ids]
    def order_cmds = id_list.indexed().collect { i, id -> "printf '%s\\t%s\\n' ${i} '${id.toString().replace("'", "'\\''")}'" }.join('\n    ')
    """
    touch cnv_data.txt
    touch ssm_data.txt
    { ${order_cmds}
    } > sample_order.tsv

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    phylowgs: \$PHYLOWGS_TAG
	END_VERSIONS
    """
}
