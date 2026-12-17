process MULTISAMPLE_FAILED_PATIENTS {
    tag "multisample_failed_patients"
    label 'process_single'
    container "ghcr.io/mskcc-omics-workflows/neoantigen-utils-base:1.6.1"

    // The run-level exit status of patient-level mode. The caller hands it the published
    // multisample_failed_patients.tsv (header + one row per failed patient) ONLY after every
    // other patient's terminal work has finished, so failing here stops nothing that would
    // otherwise run. A file with >= 1 row fails this task (exit 1), and so the run exits
    // non-zero; a header-only file passes. Always 'finish', never retried: the outcome is
    // deterministic and every other patient's work is already done.
    errorStrategy 'finish'

    input:
    path failed_tsv

    output:
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    if [ "\$(head -n 1 ${failed_tsv})" != "\$(printf 'patient\\tcheck\\treason')" ]; then
        echo "MULTISAMPLE_FAILED_PATIENTS: unexpected header in ${failed_tsv}" >&2; exit 1
    fi
    n=\$(tail -n +2 ${failed_tsv} | grep -c . || true)
    if [ "\$n" -gt 0 ]; then
        echo "MULTISAMPLE: \$n patient(s) FAILED and produced no patient-level outputs (all other patients completed):" >&2
        tail -n +2 ${failed_tsv} >&2
        exit 1
    fi

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    bash: \$(echo \$BASH_VERSION)
	END_VERSIONS
    """

    stub:
    // cheap and deterministic, so the stub runs the real check
    """
    if [ "\$(head -n 1 ${failed_tsv})" != "\$(printf 'patient\\tcheck\\treason')" ]; then
        echo "MULTISAMPLE_FAILED_PATIENTS: unexpected header in ${failed_tsv}" >&2; exit 1
    fi
    n=\$(tail -n +2 ${failed_tsv} | grep -c . || true)
    if [ "\$n" -gt 0 ]; then
        echo "MULTISAMPLE: \$n patient(s) FAILED and produced no patient-level outputs (all other patients completed):" >&2
        tail -n +2 ${failed_tsv} >&2
        exit 1
    fi

    cat <<-END_VERSIONS > versions.yml
	"${task.process}":
	    bash: \$(echo \$BASH_VERSION)
	END_VERSIONS
    """
}
