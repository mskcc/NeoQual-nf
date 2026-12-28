//
// Subworkflow with functionality specific to the mskcc/neoqual-nf pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { samplesheetToList         } from 'plugin/nf-schema'
include { paramsHelp                } from 'plugin/nf-schema'
include { completionEmail           } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs   // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    input             //  string: Path to input samplesheet
    help              // boolean: Display help message and exit
    help_full         // boolean: Show the full help message
    show_hidden       // boolean: Show hidden parameters in the help message

    main:

    ch_versions = channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    // nf-schema 2.7.3's parameter summary (in UTILS_NFSCHEMA_PLUGIN below) crashes on a param set
    // to null before validateInputParameters() can report it, so the unset multisample numbers
    // are rejected here with their own message.
    multisampleNumberParamsSet()

    //
    // Validate parameters and generate parameter summary to stdout
    //

    def before_text = ""
    def after_text = ""
    if (monochrome_logs) {
        before_text = before_text.replaceAll(/\033\[[0-9;]*m/, '')
    }

    command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/.../institute> --input samplesheet.csv --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        before_text,
        after_text,
        command,
        null
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // Custom validation for pipeline parameters
    //
    validateInputParameters()

    //
    // Create channel from input file provided through params.input
    //

    samplesheetChannel(input, params.multisample)
        .set { ch_samplesheet }





    emit:
    samplesheet = ch_samplesheet
    versions    = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    email           //  string: email address
    email_on_fail   //  string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir          //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    multiqc_report  //  string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    //
    // Completion email and summary
    //
    workflow.onComplete {
        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                monochrome_logs,
                multiqc_reports.isBound() ? multiqc_reports.getVal() : [],
            )
        }

        completionSummary(monochrome_logs)

    }

    workflow.onError {
        log.error "Pipeline failed. Please refer to troubleshooting docs for common issues: https://nf-co.re/docs/running/troubleshooting"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
//
// The samplesheet as a channel, mode-aware (spec amendment 2026-12-17, Ruling 11):
//   --multisample: assets/schema_input_multisample.json -> [meta, maf, facets, hla, bam, bai]
//   otherwise:     assets/schema_input.json             -> [meta, maf, facets, hla] (unchanged)
// The sample-level schema has no bam/bai, so a sample-level run never asks for BAMs.
//
def samplesheetChannel(input, multisample) {
    if (multisample) {
        return channel
            .fromList(samplesheetToList(input, "${projectDir}/assets/schema_input_multisample.json"))
            .map { meta, maf, facets_gene, hla_file, bam, bai -> [meta, maf, facets_gene, hla_file, bam, bai] }
    }
    return channel
        .fromList(samplesheetToList(input, "${projectDir}/assets/schema_input.json"))
        .map { meta, maf, facets_gene, hla_file -> [meta, maf, facets_gene, hla_file] }
}

//
// An unset (null) multisample number is an error, never a disabled check. Same messages as
// validateInputParameters(), which still checks type and range.
//
def multisampleNumberParamsSet() {
    def expected = [
        gbcms_max_zero_depth_frac        : 'a finite number in [0, 1]',
        multisample_min_genotyped_alt    : 'an integer >= 0',
        gbcms_min_base_quality           : 'an integer >= 0',
        multisample_max_ref_mismatch_frac: 'a finite number in [0, 1]',
    ]
    expected.each { name, what ->
        if (params[name] == null) {
            error("--${name} must be ${what}; got null")
        }
    }
}

//
// Check and validate pipeline parameters
//
def validateInputParameters() {
    genomeExistsError()
    // Patient-level mode genotypes every union site in every BAM with GBCMS, which needs an
    // uncompressed FASTA matching the BAMs (params.reference_fasta is bgzipped).
    if (params.multisample && (!params.gbcms_fasta || !params.gbcms_fasta_fai)) {
        error("--multisample requires --gbcms_fasta and --gbcms_fasta_fai (uncompressed reference FASTA matching the BAMs' contig names, and its .fai); got gbcms_fasta=${params.gbcms_fasta}, gbcms_fasta_fai=${params.gbcms_fasta_fai}")
    }
    // NaN or a value outside [0, 1] would silently disable (or always trip) the zero-depth gate
    def zf = params.gbcms_max_zero_depth_frac
    if (!(zf instanceof Number) || !(zf >= 0 && zf <= 1)) {
        error("--gbcms_max_zero_depth_frac must be a finite number in [0, 1]; got ${zf}")
    }
    def ma = params.multisample_min_genotyped_alt
    if (!(ma instanceof Integer || ma instanceof Long) || ma < 0) {
        error("--multisample_min_genotyped_alt must be an integer >= 0; got ${ma}")
    }
    def bq = params.gbcms_min_base_quality
    if (!(bq instanceof Integer || bq instanceof Long) || bq < 0) {
        error("--gbcms_min_base_quality must be an integer >= 0; got ${bq}")
    }
    def rf = params.multisample_max_ref_mismatch_frac
    if (!(rf instanceof Number) || !(rf >= 0 && rf <= 1)) {
        error("--multisample_max_ref_mismatch_frac must be a finite number in [0, 1]; got ${rf}")
    }
    if (params.multisample) {
        def msg = gbcmsReferenceError(params.gbcms_fasta.toString(), params.gbcms_fasta_fai.toString())
        if (msg) {
            error(msg)
        }
    }
}

//
// GBCMS reads its FASTA as plain text through the .fai (Ruling 21): a gzip/bgzip name, a missing
// file, a malformed .fai line or a .fai contig ending past the end of the FASTA (the .fai of
// another file) is a startup error. Returns the message, or null when the pair is usable.
//
def gbcmsReferenceError(String fasta, String fai) {
    if (fasta ==~ /(?i).*\.b?gz$/) {
        return "--gbcms_fasta must be an uncompressed FASTA (GBCMS reads it as plain text); got ${fasta}"
    }
    def fa = file(fasta)
    def fx = file(fai)
    if (!fa.exists() || !fx.exists()) {
        return "--gbcms_fasta / --gbcms_fasta_fai: file not found (gbcms_fasta exists: ${fa.exists()}, gbcms_fasta_fai exists: ${fx.exists()})"
    }
    def size = fa.size()
    def lines = fx.readLines().findAll { ln -> ln.trim() }
    if (!lines) {
        return "--gbcms_fasta_fai ${fai} is empty"
    }
    def errors = lines.withIndex().collect { ln, i -> gbcmsFaiLineError(ln, i + 1, size, fasta, fai) }.findAll { e -> e }
    return errors ? errors[0] : null
}

// One .fai line: malformed (fewer than 5 columns, non-integer or negative, length < 1, linebases < 1, linewidth <=
// linebases), or its contig's last base past the end of the FASTA. Returns the message or null.
def gbcmsFaiLineError(String line, int n, long size, String fasta, String fai) {
    def f = line.split('\t')
    if (f.size() < 5 || !f[1..4].every { c -> c ==~ /\d+/ } || (f[1] as long) < 1 || (f[3] as long) < 1 || (f[4] as long) <= (f[3] as long)) {
        return "--gbcms_fasta_fai ${fai}: line ${n} is not a .fai line (name, length, offset, linebases, linewidth): ${line.take(80)}"
    }
    def v = f[1..4].collect { c -> c as long }
    def end = v[1] + ((v[0] - 1).intdiv(v[2])) * v[3] + (v[0] - 1) % v[2] + 1
    if (end > size) {
        return "--gbcms_fasta_fai ${fai} does not fit --gbcms_fasta ${fasta}: contig ${f[0]} ends at byte ${end}, the FASTA has ${size} bytes (a .fai of another FASTA?)"
    }
    return null
}

//
// Validate channels from input samplesheet
//
def validateInputSamplesheet(input) {
    def (metas, fastqs) = input[1..2]

    // Check that multiple runs of the same sample are of the same datatype i.e. single-end / paired-end
    def endedness_ok = metas.collect{ meta -> meta.single_end }.unique().size == 1
    if (!endedness_ok) {
        error("Please check input samplesheet -> Multiple runs of a sample must be of the same datatype i.e. single-end or paired-end: ${metas[0].id}")
    }

    return [ metas[0], fastqs ]
}
//
// Get attribute from genome config file e.g. fasta
//
def getGenomeAttribute(attribute) {
    if (params.genomes && params.genome && params.genomes.containsKey(params.genome)) {
        if (params.genomes[ params.genome ].containsKey(attribute)) {
            return params.genomes[ params.genome ][ attribute ]
        }
    }
    return null
}

//
// Exit pipeline if incorrect --genome key provided
//
def genomeExistsError() {
    if (params.genomes && params.genome && !params.genomes.containsKey(params.genome)) {
        def error_string = "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n" +
            "  Genome '${params.genome}' not found in any config files provided to the pipeline.\n" +
            "  Currently, the available genome keys are:\n" +
            "  ${params.genomes.keySet().join(", ")}\n" +
            "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
        error(error_string)
    }
}
//
// Generate methods description for MultiQC
//
def toolCitationText() {
    // TODO nf-core: Optionally add in-text citation tools to this list.
    // Can use ternary operators to dynamically construct based conditions, e.g. params["run_xyz"] ? "Tool (Foo et al. 2023)" : "",
    // Uncomment function in methodsDescriptionText to render in MultiQC report
    def citation_text = [
            "Tools used in the workflow included:",
            "FastQC (Andrews 2010),",
            "MultiQC (Ewels et al. 2016)",
            "."
        ].join(' ').trim()

    return citation_text
}

def toolBibliographyText() {
    // TODO nf-core: Optionally add bibliographic entries to this list.
    // Can use ternary operators to dynamically construct based conditions, e.g. params["run_xyz"] ? "<li>Author (2023) Pub name, Journal, DOI</li>" : "",
    // Uncomment function in methodsDescriptionText to render in MultiQC report
    def reference_text = [
            "<li>Andrews S, (2010) FastQC, URL: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/).</li>",
            "<li>Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics , 32(19), 3047–3048. doi: /10.1093/bioinformatics/btw354</li>"
        ].join(' ').trim()

    return reference_text
}

def methodsDescriptionText(mqc_methods_yaml) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = ""
    meta["tool_bibliography"] = ""

    // TODO nf-core: Only uncomment below if logic in toolCitationText/toolBibliographyText has been filled!
    // meta["tool_citations"] = toolCitationText().replaceAll(", \\.", ".").replaceAll("\\. \\.", ".").replaceAll(", \\.", ".")
    // meta["tool_bibliography"] = toolBibliographyText()


    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}
