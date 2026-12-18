// Test wrappers. PARSE_MULTISAMPLE_SHEET: parse a samplesheet with the multisample schema (the
// pipeline's samplesheetChannel), then group. PARSE_SHEET_FOR_MODE: the pipeline's own mode-aware samplesheetChannel (the call
// PIPELINE_INITIALISATION makes), selected by params.multisample.
include { MULTISAMPLE_INPUT } from '../main'
include { samplesheetChannel } from '../../utils_nfcore_neoqual-nf_pipeline/main'

workflow PARSE_MULTISAMPLE_SHEET {
    take:
    sheet // path string
    main:
    // nf-schema resolves relative paths against the launch dir, so write a sheet with absolute fixture paths
    def fx    = "${projectDir}/tests/fixtures/multisample"
    def lines = file(sheet).readLines().collect { it.replace('FIXTURES', fx) }
    def tmp   = file("${workDir}/samplesheet_abs.csv")
    tmp.text  = lines.join('\n') + '\n'
    MULTISAMPLE_INPUT(samplesheetChannel(tmp.toString(), true))
    emit:
    tumors = MULTISAMPLE_INPUT.out.tumors
}

workflow PARSE_SHEET_FOR_MODE {
    take:
    sheet // path string
    main:
    def fx    = "${projectDir}/tests/fixtures/multisample"
    def tmp   = file("${workDir}/samplesheet_mode.csv")
    tmp.text  = file(sheet).readLines().collect { it.replace('FIXTURES', fx) }.join('\n') + '\n'
    rows = samplesheetChannel(tmp.toString(), params.multisample)
    emit:
    rows
}
