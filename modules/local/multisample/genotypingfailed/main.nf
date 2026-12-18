process MULTISAMPLE_GENOTYPING_FAILED {
    tag "$patient"

    // <patient>/<report_name> (genotyping_FAILED.tsv, Ruling 16; ssm_drop_FAILED.tsv, Ruling 18;
    // union_FAILED.tsv and per_tumor_counts_FAILED.tsv, Ruling 19)
    // for a patient whose per-patient-failure task failed and was ignored. The same row is in
    // multisample_failed_patients.tsv, which is authoritative. A native (exec) task: it only
    // writes the row the subworkflow built, so it needs no container.
    input:
    tuple val(patient), val(check), val(reason), val(report_name)

    output:
    tuple val(patient), path("${report_name}"), emit: report

    exec:
    if (!(report_name ==~ /[A-Za-z0-9_]+_FAILED\.tsv/)) {
        error "MULTISAMPLE_GENOTYPING_FAILED (${patient}): unexpected report name '${report_name}'"
    }
    task.workDir.resolve(report_name).text =
        "patient\tcheck\treason\n${patient}\t${check}\t${reason}\n"
}
