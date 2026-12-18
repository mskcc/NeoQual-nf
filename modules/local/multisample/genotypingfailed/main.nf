process MULTISAMPLE_GENOTYPING_FAILED {
    tag "$patient"

    // <patient>/genotyping_FAILED.tsv for a patient whose GBCMS_MULTI or MAF_SPLITGENOTYPED task
    // failed and was ignored (spec amendment 2026-12-17, Ruling 16). The same row is in
    // multisample_failed_patients.tsv, which is authoritative. A native (exec) task: it only
    // writes the row the subworkflow built, so it needs no container.
    input:
    tuple val(patient), val(check), val(reason)

    output:
    tuple val(patient), path("genotyping_FAILED.tsv"), emit: report

    exec:
    task.workDir.resolve('genotyping_FAILED.tsv').text =
        "patient\tcheck\treason\n${patient}\t${check}\t${reason}\n"
}
