// Test wrapper: parse a samplesheet with the multisample schema (same call as PIPELINE_INITIALISATION), then group.
include { samplesheetToList } from 'plugin/nf-schema'
include { MULTISAMPLE_INPUT } from '../main'

workflow PARSE_MULTISAMPLE_SHEET {
    take:
    sheet // path string
    main:
    // nf-schema resolves relative paths against the launch dir, so write a sheet with absolute fixture paths
    def fx    = "${projectDir}/tests/fixtures/multisample"
    def lines = file(sheet).readLines().collect { it.replace('FIXTURES', fx) }
    def tmp   = file("${workDir}/samplesheet_abs.csv")
    tmp.text  = lines.join('\n') + '\n'
    ch_rows = channel
        .fromList(samplesheetToList(tmp.toString(), "${projectDir}/assets/schema_input_multisample.json"))
        .map { meta, maf, facets, hla -> [meta, maf, facets, hla] }
    MULTISAMPLE_INPUT(ch_rows)
    emit:
    tumors = MULTISAMPLE_INPUT.out.tumors
}
