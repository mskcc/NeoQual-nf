process NETMHCPANPEP {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://ghcr.io/mskcc-omics-workflows/netmhctools:1.1.1':
        'ghcr.io/mskcc-omics-workflows/netmhctools:1.1.1' }"

    // netMHCpan 4.1 in PEPTIDE-LIST mode (`-p -inptype 1`), the mode the dedupe route needs.
    //
    // This is a LOCAL mirror of modules/msk/netmhcpan4/main.nf, which hard-codes FASTA mode
    // (`-f combined_input.fa -l 9,10 -inptype 0`, built from `cat inputFasta inputSVFasta`) and
    // appends ext.args AFTER those flags, so `-p -inptype 1` cannot be passed to it. Nothing under
    // modules/msk is edited; the upstream change goes through the proper release path later. Same
    // container, same conda environment, same `-s 0 -BA 1`, same `-a ${hla}`, same TMPDIR dance,
    // same output names (`<prefix>.<TYPE>.netmhcpan.output`, `<prefix>.<TYPE>.xls`) and the same
    // output meta, so NEOANTIGENUTILS_FORMATNETMHCPAN consumes it unchanged.
    //
    // `-l` is deliberately NOT passed: probed against the real binary (N4b Step 1, recorded in
    // docs/superpowers/notes/2026-12-16-netmhc-scatter-evidence.md), `-l` is IGNORED in
    // peptide-list mode - the length of each LINE decides, and an 8-, 11- or 12-mer in the list is
    // scored. The list must therefore already hold exactly the k-mers the FASTA run would have
    // enumerated, which is what bin/dedupe_peptides.py writes. Probed too: `X` peptides are scored
    // with values identical to FASTA mode, blank lines are skipped, a duplicate line is scored
    // twice (bin/split_peplist.py refuses duplicates) and an empty list exits 0 with no data rows.
    input:
    tuple val(meta), path(inputPep), val(hlaString), val(inputType)

    output:
    tuple val(output_meta),       path("*.xls"),               emit: xls
    tuple val(output_meta),       path("*.netmhcpan.output"),  emit: netmhcpanoutput
    path "versions.yml",                                       emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def hla = hlaString.trim()
    output_meta = meta.clone()
    output_meta.typeMut = inputType == "MUT" ? true : false
    output_meta.fromStab = false
    output_meta.fromPan = true
    def NETMHCPAN_VERSION = "4.1"
    def tmpDir = "netmhc-tmp"
    def tmpDirFullPath = "\$PWD/${tmpDir}/"  // as upstream: netMHCpan needs a writable full-path TMPDIR

    """
    export TMPDIR=${tmpDirFullPath}
    mkdir -p ${tmpDir}
    chmod 777 ${tmpDir}

    /usr/local/bin/netMHCpan-${NETMHCPAN_VERSION}/netMHCpan \\
    -s 0 \\
    -BA 1 \\
    -p \\
    -f ${inputPep} \\
    -a ${hla} \\
    -inptype 1 \\
    -xls \\
    ${args} \\
    -xlsfile \\
    ${prefix}.${inputType}.xls > ${prefix}.${inputType}.netmhcpan.output


    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    netmhcpan: v${NETMHCPAN_VERSION}
	END_VERSIONS

    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def NETMHCPAN_VERSION = "4.1"
    output_meta = meta.clone()
    output_meta.typeMut = inputType == "MUT" ? true : false
    output_meta.fromStab = false
    output_meta.fromPan = true    // upstream's stub sets `typePan` instead; this one matches its script
    """
    touch ${prefix}.${inputType}.xls
    touch ${prefix}.${inputType}.netmhcpan.output

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    netmhcpan: v${NETMHCPAN_VERSION}
	END_VERSIONS
    """
}
