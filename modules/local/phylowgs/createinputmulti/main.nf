process PHYLOWGS_CREATEINPUTMULTI {
    tag "$pmeta.id"
    label 'process_low'
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://ghcr.io/mskcc-omics-workflows/phylowgs:v1.5.2-msk':
        'ghcr.io/mskcc-omics-workflows/phylowgs:v1.5.2-msk' }"

    input:
    // mafs and cnvs are lists in `order` rank: element k is tumor idx k (labelled S<k+1>)
    tuple val(pmeta), path(mafs), path(cnvs)

    output:
    tuple val(pmeta), path("cnv_data.txt"), path("ssm_data.txt"), emit: phylowgsinput
    tuple val(pmeta), path("sample_order.tsv")                   , emit: order
    tuple val(pmeta), stdout                                     , emit: imputed
    path "versions.yml"                                          , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args      = task.ext.args ?: ''
    def maf_list  = mafs instanceof List ? mafs : [mafs]
    def cnv_list  = cnvs instanceof List ? cnvs : [cnvs]
    assert maf_list.size() == cnv_list.size() : "PHYLOWGS_CREATEINPUTMULTI: ${maf_list.size()} MAFs vs ${cnv_list.size()} CNV files"
    def cnv_args  = cnv_list.indexed().collect { i, f -> "--cnvs S${i + 1}=${f}" }.join(' ')
    def type_args = maf_list.indexed().collect { i, f -> "--vcf-type S${i + 1}=maf" }.join(' ')
    def maf_args  = maf_list.indexed().collect { i, f -> "S${i + 1}=${f}" }.join(' ')
    def order_tsv = maf_list.indexed().collect { i, f -> "${i}\t${f.baseName}" }.join('\n')
    def maf_files = maf_list.collect { "${it}" }.join(' ')
    """
    create_phylowgs_inputs.py \\
        ${cnv_args} \\
        ${args} \\
        ${type_args} \\
        ${maf_args} 1>&2

    printf '${order_tsv}\\n' > sample_order.tsv

    # Imputed sites: ssm rows whose key (chrom_pos_ref_alt, as written in ssm_data.txt
    # column 'gene') is absent from >=1 MAF after the script's chrom/FILTER rules.
    for maf in ${maf_files}; do
        awk -F'\\t' '
            /^#/ { next }
            !h { for (i = 1; i <= NF; i++) c[\$i] = i; h = 1; next }
            {
                chr = \$c["Chromosome"]
                if (chr !~ /^([1-9]|1[0-9]|2[0-2]|X|Y)\$/) next
                if (\$c["FILTER"] == "TRUE") next
                pos = \$c["Start_Position"] + 0
                if (\$c["Variant_Type"] == "DEL") pos--
                ref = \$c["Reference_Allele"]; alt = \$c["Tumor_Seq_Allele2"]
                if (ref == "-") ref = "I"
                if (alt == "-") alt = "D"
                print chr "_" pos "_" ref "_" alt
            }' \$maf | sort -u > \$maf.keys
    done
    cat *.keys | sort | uniq -c | awk -v n=${maf_list.size()} '\$1 < n { print \$2 }' | sort > partial.keys
    tail -n +2 ssm_data.txt | cut -f2 | sort | comm -12 - partial.keys | wc -l | tr -d ' \\n'
    rm -f *.keys

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    phylowgs: \$PHYLOWGS_TAG
	END_VERSIONS
    """

    stub:
    def maf_list  = mafs instanceof List ? mafs : [mafs]
    def order_tsv = maf_list.indexed().collect { i, f -> "${i}\t${f.baseName}" }.join('\n')
    """
    touch cnv_data.txt
    touch ssm_data.txt
    printf '${order_tsv}\\n' > sample_order.tsv
    printf 0

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    phylowgs: \$PHYLOWGS_TAG
	END_VERSIONS
    """
}
