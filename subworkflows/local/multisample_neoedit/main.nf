include { PHYLOWGS_PARSECNVS              } from '../../../modules/msk/phylowgs/parsecnvs/main'
include { PHYLOWGS_JOINT                  } from '../phylowgs_joint/main'
include { PHYLOWGS_SELECTVIEW             } from '../../../modules/local/phylowgs/selectview/main'
include { NEOANTIGENUTILS_NEOANTIGENINPUT } from '../../../modules/msk/neoantigenutils/neoantigeninput/main'
include { NEOANTIGEN_EDITING              } from '../../msk/neoantigen_editing/main'
include { MAF_NORMALISE_CHROM            } from '../../../modules/local/maf/normalisechrom/main'
include { HLA_CHECK                       } from '../../../modules/local/hla/check/main'
include { NEOEDIT_VIEWMETRICS             } from '../../../modules/local/neoedit/viewmetrics/main'
include { PATIENT_UNION_MAF               } from '../../../modules/local/maf/union/main'
include { GBCMS_MULTI                     } from '../../../modules/local/gbcms/multibam/main'
include { MAF_SPLITGENOTYPED              } from '../../../modules/local/maf/splitgenotyped/main'
include { MULTISAMPLE_PEPTIDES            } from '../multisample_peptides/main'
include { NEOANTIGENUTILS_CONVERTANNOTJSON } from '../../../modules/msk/neoantigenutils/convertannotjson/main'
include { NEOEDIT_PERTUMORCOUNTS          } from '../../../modules/local/neoedit/pertumorcounts/main'
include { NEOEDIT_PRESENCEMATRIX          } from '../../../modules/local/neoedit/presencematrix/main'
include { MULTISAMPLE_FAILED_PATIENTS     } from '../../../modules/local/multisample/failedpatients/main'
include { MULTISAMPLE_GENOTYPING_FAILED   } from '../../../modules/local/multisample/genotypingfailed/main'
include { MULTISAMPLE_GENOTYPING_FAILED as MULTISAMPLE_SSM_DROP_FAILED } from '../../../modules/local/multisample/genotypingfailed/main'
include { MULTISAMPLE_GENOTYPING_FAILED as MULTISAMPLE_UNION_FAILED } from '../../../modules/local/multisample/genotypingfailed/main'
include { MULTISAMPLE_GENOTYPING_FAILED as MULTISAMPLE_PERTUMOR_FAILED } from '../../../modules/local/multisample/genotypingfailed/main'

// Columns of <view>.ssm_metrics.tsv (same order the script writes them).
def viewMetricColumns() {
    return ['n_ssm_joint', 'n_ssm_kept', 'n_ssm_dropped', 'frac_ssm_dropped',
            'n_clones_emptied', 'n_clones_partial']
}

// Metric values of one view, in viewMetricColumns() order. Fails on a header that is not the
// expected one or a row of the wrong width: never pads or defaults a number.
def readViewMetrics(java.nio.file.Path tsv) {
    def lines = tsv.readLines()
    if (lines.size() != 2 || lines[0].split('\t').toList() != viewMetricColumns() || lines[1].split('\t', -1).size() != viewMetricColumns().size()) {
        error "NEOEDIT_VIEWMETRICS: unexpected metrics file ${tsv}: ${lines}"
    }
    return lines[1].split('\t', -1).toList()
}

/*
 * MULTISAMPLE_NEOEDIT: HLA check -> per-patient union MAF -> ONE peptide/netMHC run per
 * patient on that union MAF (MULTISAMPLE_PEPTIDES); GBCMS genotyping of every union site in
 * every tumor's BAM -> per-sample genotyped MAFs -> per-patient joint PhyloWGS fit ->
 * per-tumor summ.json view -> generate_input per view on the UNION inputs ->
 * NeoantigenEditing per view, plus the per-tumor Option B outputs (NEOEDIT_PERTUMORCOUNTS /
 * NEOEDIT_PRESENCEMATRIX). NeoantigenEditing steps 3-4 (the primary/later pair step) are not
 * run (amendment 2026-12-17, Ruling 1).
 *
 * Patient-level mode runs NO per-tumor GENERATE_MUTATED_PEPTIDES / netMHC: peptides and
 * netMHCpan run once per patient here, on the union MAF, so every view of a patient sees the
 * same neoantigens (the joint trees carry the union of the tumors' SSMs). The single-sample
 * path in workflows/neoqual-nf.nf is untouched.
 *
 * take:
 *   ch_tumors_in     [ meta(id, patient, order, idx), maf, facets_hisens_cncf, hla, bam, bai ]  (MULTISAMPLE_INPUT.out.tumors;
 *                    bam/bai are carried through the gate and the chrom normalisation to GBCMS_MULTI)
 *   ch_patients      [ pmeta(id=patient, n_samples), [tumor metas sorted by order] ]  (MULTISAMPLE_INPUT.out.patients)
 *   ch_hla_string    [ meta(id=tumor), HLA string ]  (NEOANTIGENUTILS_GENERATEHLASTRING per tumor; the alleles netMHC runs with)
 *   ch_reference_fasta  value: reference genome FASTA   (GENERATE_MUTATED_PEPTIDES)
 *   ch_reference_gff3   value: reference GFF3           (GENERATE_MUTATED_PEPTIDES)
 *   ch_gtf_and_cdna  value: [ gtf, cdna ]
 *   iedbfasta        file
 */
workflow MULTISAMPLE_NEOEDIT {

    take:
    ch_tumors_in
    ch_patients
    ch_hla_string
    ch_reference_fasta
    ch_reference_gff3
    ch_gtf_and_cdna
    iedbfasta

    main:

    ch_versions = channel.empty()

    //
    // Per patient, before anything else: all tumors must carry the same HLA alleles (as per-locus
    // multisets). Compared on the GENERATEHLASTRING strings, i.e. exactly what netMHC is run
    // with; there is no fallback to the primary's HLA.
    //
    // A mismatch (possible contamination or sample mismatch) fails THAT PATIENT ONLY: HLA_CHECK
    // exits 0 and emits `failed` (<patient>.hla_check_FAILED.tsv, published as
    // <outdir>/<patient>/hla_check_FAILED.tsv) instead of `ok`. ch_tumors is released per
    // patient only from `ok`, so a failed patient starts NO downstream work (no CNVs, union MAF,
    // peptides/netMHC or joint fit); every other patient proceeds unchanged. The failed
    // patient is listed in <outdir>/multisample_failed_patients.tsv and, once every other
    // patient has finished, MULTISAMPLE_FAILED_PATIENTS makes the run exit non-zero.
    ch_hla_grouped = ch_tumors_in
        .map { meta, _maf, _facets, hla, _bam, _bai -> [meta.id, meta, hla] }
        .join(ch_hla_string.map { meta, hla_str -> [meta.id, hla_str] }, failOnDuplicate: true)
        .map { _id, meta, raw, hla_str -> [meta.patient, [meta.idx, meta.id, hla_str, raw]] }
        .groupTuple()

    // remainder: a patient present on only one side is an error, never a silent inner-join drop
    ch_hla_in = ch_patients
        .map { pmeta, _metas -> [pmeta.id, pmeta] }
        .join(ch_hla_grouped, remainder: true)
        .map { patient, pmeta, recs ->
            if (pmeta == null || recs == null) {
                error "MULTISAMPLE_NEOEDIT (${patient}): patient has no HLA_CHECK input (in ch_patients: ${pmeta != null}, tumors with an HLA string: ${recs != null})"
            }
            def ranked = recs.sort(false) { it[0] }
            if (ranked.size() != pmeta.n_samples) {
                error "MULTISAMPLE_NEOEDIT (${patient}): ${ranked.size()} tumors have an HLA string but MULTISAMPLE_INPUT grouped ${pmeta.n_samples}"
            }
            [pmeta, ranked.collect { it[1] }, ranked.collect { it[2].toString().trim() }, ranked.collect { it[3] }]
        }

    HLA_CHECK(ch_hla_in)
    ch_versions = ch_versions.mix(HLA_CHECK.out.versions.first())

    // Exactly one HLA outcome per patient of ch_patients: a patient with neither (or both) is a
    // wiring error, never a silent drop.
    ch_hla_status = ch_patients
        .map { pmeta, _metas -> [pmeta.id] }
        .join(HLA_CHECK.out.ok.map { pmeta, _ok -> [pmeta.id, pmeta, 'ok', []] }
                .mix(HLA_CHECK.out.failed.map { pmeta, report -> [pmeta.id, pmeta, 'failed', report] }),
              failOnMismatch: true, failOnDuplicate: true)
        .branch { _patient, _pmeta, status, _report ->
            ok:     status == 'ok'
            failed: true
        }

    ch_patients_ok = ch_hla_status.ok.map { patient, pmeta, _status, _report -> [patient, pmeta] }

    ch_hla_failed = ch_hla_status.failed.map { patient, _pmeta, _status, report ->
        [patient, 'HLA_CHECK', hlaFailureReason(patient, report)]
    }
    ch_hla_failed.subscribe { patient, _check, reason ->
        log.warn "multisample: ${patient}: HLA_CHECK FAILED, patient dropped (other patients continue): ${reason}"
    }

    ch_tumors_gated = ch_tumors_in
        .map { meta, maf, facets, hla, bam, bai -> [meta.patient, meta, maf, facets, hla, bam, bai] }
        .combine(ch_patients_ok.map { patient, _pmeta -> patient }, by: 0)
        .map { _patient, meta, maf, facets, hla, bam, bai -> [meta, maf, facets, hla, bam, bai] }

    //
    // Bare chromosome names per tumor MAF: PhyloWGS drops chr-prefixed rows and names its ssms
    // bare, so every consumer below (joint input AND generate_input's ssm lookup) gets the
    // normalised MAF. Patient-level mode only; the single-sample path never reaches here.
    //
    MAF_NORMALISE_CHROM(ch_tumors_gated.map { meta, maf, _facets, _hla, _bam, _bai -> [meta, maf] })
    ch_versions = ch_versions.mix(MAF_NORMALISE_CHROM.out.versions.first())

    ch_tumors = ch_tumors_gated
        .map { meta, _maf, facets, hla, bam, bai -> [meta.id, meta, facets, hla, bam, bai] }
        .join(MAF_NORMALISE_CHROM.out.maf.map { meta, maf -> [meta.id, maf] }, failOnDuplicate: true)
        .map { _id, meta, facets, hla, bam, bai, maf -> [meta, maf, facets, hla, bam, bai] }

    //
    // Per tumor: CNVs (unchanged module, unchanged ext.args)
    //
    PHYLOWGS_PARSECNVS(ch_tumors.map { meta, _maf, facets, _hla, _bam, _bai -> [meta, facets] })
    ch_versions = ch_versions.mix(PHYLOWGS_PARSECNVS.out.versions)

    //
    // Per patient: ONE rank-sorted [idx, id, maf, cnv, bam, bai] stream. Every per-patient list
    // below (union MAF, GBCMS BAMs/indexes, splitter `called` MAFs, joint MAFs/CNVs) is a column
    // of it, never a separate join: GBCMS_MULTI's index-pairing check cannot see a swap between
    // two same-named BAMs, and PhyloWGS labels samples by position (see the contracts in
    // createinputmulti/main.nf and gbcms/multibam/main.nf).
    //
    ch_patient_stream = ch_tumors
        .map { meta, maf, _facets, _hla, bam, bai -> [meta.id, meta, maf, bam, bai] }
        .join(PHYLOWGS_PARSECNVS.out.cnv.map { meta, cnv -> [meta.id, cnv] }, failOnDuplicate: true)
        .map { _id, meta, maf, bam, bai, cnv -> [meta.patient, [meta.idx, meta.id, maf, cnv, bam, bai]] }
        .groupTuple()
        // only HLA-passed patients; failOnMismatch: a passed patient that lost all its tumors
        // on the way here is an error, not a silent drop
        .join(ch_patients_ok, failOnMismatch: true, failOnDuplicate: true)
        .map { patient, recs, pmeta ->
            def ranked = recs.sort(false) { it[0] }
            if (ranked.size() != pmeta.n_samples) {
                error "MULTISAMPLE_NEOEDIT (${patient}): ${ranked.size()} tumors reached the joint input but MULTISAMPLE_INPUT grouped ${pmeta.n_samples}"
            }
            if (ranked.collect { it[0] } != (0..<ranked.size()).toList()) {
                error "MULTISAMPLE_NEOEDIT (${patient}): tumor idx values are not a 0-based dense rank: ${ranked.collect { it[0] }}"
            }
            // [pmeta, ids, mafs, cnvs, bams, bais]
            [pmeta] + (1..5).collect { c -> ranked.collect { it[c] } }
        }

    //
    // Per patient: the union MAF (annotation, one row per variant; peptides, netMHC and every
    // view's generate_input read it -- Ruling 9) and the GBCMS site list derived from it, in
    // the contig style of params.gbcms_fasta_fai (Rulings 3-4). The per-tumor MAFs here are
    // the PRE-genotyping (MAF_NORMALISE_CHROM) ones; they also define `called` for the splitter
    // and the per-tumor post-steps (NEOEDIT_PERTUMORCOUNTS / NEOEDIT_PRESENCEMATRIX).
    //
    ch_patient_mafs = ch_patient_stream.map { pmeta, ids, mafs, _cnvs, _bams, _bais -> [pmeta, ids, mafs] }

    ch_gbcms_fai   = channel.value(file(params.gbcms_fasta_fai, checkIfExists: true))
    ch_gbcms_fasta = channel.value(file(params.gbcms_fasta, checkIfExists: true))
    PATIENT_UNION_MAF(ch_patient_mafs, ch_gbcms_fai, ch_gbcms_fasta)
    ch_versions = ch_versions.mix(PATIENT_UNION_MAF.out.versions.first())

    // Ruling 19: a PATIENT_UNION_MAF failure (annotation conflict, duplicate key, contig /
    // position / reference-allele check, any union_maf.py error) fails THAT PATIENT ONLY: the
    // task is ignored (conf/modules.config), so the patient has no union outputs and everything
    // below is gated on the patients that have them; unionFailures() names the others.
    ch_union_ok_ids = PATIENT_UNION_MAF.out.sites.map { pmeta, _sites -> pmeta.id }

    //
    // Per patient: genotype every union site in every tumor's BAM (GBCMS_MULTI, one job per
    // patient), then split the S-rows-per-variant table into one MAF per tumor carrying real
    // counts (MAF_SPLITGENOTYPED). Replaces the pooled per-tumor MAFs as the PhyloWGS input: a
    // variant a tumor did not call now gets its own read counts there instead of an imputed
    // depth.
    //
    // A GBCMS_MULTI or MAF_SPLITGENOTYPED task that fails after its retries fails THAT PATIENT
    // ONLY (Ruling 16): conf/modules.config makes both processes 'ignore' the final failure, so
    // the patient simply has no output there. Everything after the split is gated on the
    // patients whose split succeeded (ch_split_ok), so a failed patient gets no joint fit,
    // peptides/netMHC or per-view outputs; genotypingFailures() names it by the missing output
    // and it joins the failed-patients accounting below.
    //
    ch_gbcms_in = ch_patient_stream
        .map { pmeta, ids, _mafs, _cnvs, bams, bais -> [pmeta.id, pmeta, ids, bams, bais] }
        .combine(ch_union_ok_ids, by: 0)
        .join(PATIENT_UNION_MAF.out.sites.map { pmeta, sites -> [pmeta.id, sites] },
              failOnMismatch: true, failOnDuplicate: true)
        .map { _patient, pmeta, ids, bams, bais, sites -> [pmeta, ids, bams, bais, sites] }

    GBCMS_MULTI(
        ch_gbcms_in,
        ch_gbcms_fasta,
        ch_gbcms_fai
    )
    ch_versions = ch_versions.mix(GBCMS_MULTI.out.versions.first())

    // patients with a GBCMS table; both sides of every join below are gated on it, so the
    // strict joins still catch a passed patient that lost an input
    ch_gbcms_ok = GBCMS_MULTI.out.maf.map { pmeta, _gt -> pmeta.id }

    ch_split_in = ch_patient_stream
        .map { pmeta, ids, mafs, _cnvs, _bams, _bais -> [pmeta.id, pmeta, ids, mafs] }
        .combine(ch_gbcms_ok, by: 0)
        .join(GBCMS_MULTI.out.maf.map { pmeta, gt -> [pmeta.id, gt] },
              failOnMismatch: true, failOnDuplicate: true)
        .join(PATIENT_UNION_MAF.out.maf.map { pmeta, union -> [pmeta.id, union] }.combine(ch_gbcms_ok, by: 0),
              failOnMismatch: true, failOnDuplicate: true)
        .map { _patient, pmeta, ids, mafs, gt, union -> [pmeta, ids, gt, union, mafs] }

    MAF_SPLITGENOTYPED(ch_split_in)
    ch_versions = ch_versions.mix(MAF_SPLITGENOTYPED.out.versions.first())

    // patients whose genotyping fully succeeded: the only ones that go on
    ch_split_ok = MAF_SPLITGENOTYPED.out.mafs.map { pmeta, _gmafs -> pmeta.id }

    //
    // Per patient: the joint PhyloWGS input [pmeta, ids, genotyped per-sample MAFs, cnvs].
    // The genotyped MAFs come back from MAF_SPLITGENOTYPED in sample_ids order; checkGenotypedOrder
    // asserts that by name before they are paired with the stream's ids and CNVs.
    //
    ch_joint_in = ch_patient_stream
        .map { pmeta, ids, _mafs, cnvs, _bams, _bais -> [pmeta.id, pmeta, ids, cnvs] }
        .combine(ch_split_ok, by: 0)
        .join(MAF_SPLITGENOTYPED.out.mafs.map { pmeta, gmafs -> [pmeta.id, gmafs] },
              failOnMismatch: true, failOnDuplicate: true)
        .map { _patient, pmeta, ids, cnvs, gmafs ->
            checkGenotypedOrder(pmeta, ids, gmafs)
            [pmeta, ids, gmafs, cnvs]
        }

    // The patient's HLA is the PRIMARY tumor's (idx == 0), released only after HLA_CHECK
    // passed, so netMHC runs with alleles every tumor of the patient shares. generate_input
    // gets that same file for every view, i.e. exactly the alleles netMHC was run with.
    // (plain join: ch_tumors is the gated side, so a tumor of a patient whose HLA_CHECK failed
    // is dropped here on purpose -- that patient is already in ch_hla_failed.)
    // Gated on ch_split_ok (Ruling 16): peptides/netMHC start only for a patient whose
    // genotyping succeeded, so they now run after the split, in parallel with the joint fit.
    ch_primary_hla = ch_tumors
        .map { meta, _maf, _facets, hla, _bam, _bai -> [meta.id, meta, hla] }
        .join(ch_hla_string.map { meta, hla_str -> [meta.id, hla_str.toString().trim()] }, failOnDuplicate: true)
        .filter { _id, meta, _hla_file, _hla_str -> meta.idx == 0 }
        .map { _id, meta, hla_file, hla_str -> [meta.patient, hla_file, hla_str] }
        .combine(ch_split_ok, by: 0)

    // [patient, pmeta, union maf] of the genotyped patients only
    ch_union_ok = PATIENT_UNION_MAF.out.maf
        .map { pmeta, maf -> [pmeta.id, pmeta, maf] }
        .combine(ch_split_ok, by: 0)

    MULTISAMPLE_PEPTIDES(
        ch_union_ok
            .join(ch_primary_hla, failOnMismatch: true, failOnDuplicate: true)
            .map { _patient, pmeta, maf, hla_file, hla_str -> [pmeta, maf, hla_file, hla_str] },
        ch_reference_fasta,
        ch_reference_gff3,
        ch_gtf_and_cdna.map { gtf, _cdna -> gtf },
        ch_gtf_and_cdna.map { _gtf, cdna -> cdna }
    )
    ch_versions = ch_versions.mix(MULTISAMPLE_PEPTIDES.out.versions)

    PHYLOWGS_JOINT(ch_joint_in)
    ch_versions = ch_versions.mix(PHYLOWGS_JOINT.out.versions)

    //
    // Joint outputs per (patient, engine). meta.engine is added here and keys every join
    // from this point on; muts.json / mutass.zip are passed through unchanged.
    //
    ch_joint = tagJointOutputs(PHYLOWGS_JOINT.out.summ, PHYLOWGS_JOINT.out.muts, PHYLOWGS_JOINT.out.mutass, 'python')
        .mix(tagJointOutputs(PHYLOWGS_JOINT.out.go_summ, PHYLOWGS_JOINT.out.go_muts, PHYLOWGS_JOINT.out.go_mutass, 'go'))

    //
    // Per (patient, tumor, engine): one summ.json view. meta.id is the view key and is
    // deliberately distinct from the joint prefix (the patient), so the written
    // <id>.summ.json.gz cannot collide with the staged joint <patient>.summ.json.gz.
    //
    ch_view_in = ch_joint
        .map { patient, engine, summ, _muts, _mutass -> [patient, engine, summ] }
        .combine(ch_tumors.map { meta, _maf, _facets, _hla, _bam, _bai -> [meta.patient, meta] }, by: 0)
        .map { patient, engine, summ, meta ->
            [meta + [id: "${patient}__${meta.id}__${engine}".toString(), sample_id: meta.id, engine: engine], summ]
        }

    PHYLOWGS_SELECTVIEW(ch_view_in)
    ch_versions = ch_versions.mix(PHYLOWGS_SELECTVIEW.out.versions.first())

    //
    // Per view: generate_input.py inputs are the PATIENT's union inputs -- the union MAF, the
    // patient's netMHC MUT/WT TSVs (restored to legacy ids) and the primary's HLA file -- plus
    // the view's own summ and the patient's shared muts/mutass. Union inputs are why no joint
    // SSM can be dropped from a view any more (a tree mutation private to another tumor is in
    // the union MAF and in the union netMHC output), which is what lets
    // params.multisample_fail_on_drop default to true.
    //
    ch_patient_inputs = ch_union_ok
        .map { patient, _pmeta, maf -> [patient, maf] }
        .join(ch_primary_hla.map { patient, hla_file, _hla_str -> [patient, hla_file] },
              failOnMismatch: true, failOnDuplicate: true)
        .join(MULTISAMPLE_PEPTIDES.out.mut_tsv.map { meta, tsv -> [meta.id, tsv] },
              failOnMismatch: true, failOnDuplicate: true)
        .join(MULTISAMPLE_PEPTIDES.out.wt_tsv.map { meta, tsv -> [meta.id, tsv] },
              failOnMismatch: true, failOnDuplicate: true)

    ch_input_assembled = PHYLOWGS_SELECTVIEW.out.summ
        .map { vmeta, view -> [vmeta.patient, vmeta, view] }
        .combine(ch_patient_inputs, by: 0)
        .map { _patient, vmeta, view, maf, hla, mut_tsv, wt_tsv ->
            checkViewInputs(vmeta, maf.name, view.name)
            ["${vmeta.patient}::${vmeta.engine}".toString(), vmeta, view, maf, hla, mut_tsv, wt_tsv]
        }
        .combine(ch_joint.map { patient, engine, _summ, muts, mutass -> ["${patient}::${engine}".toString(), muts, mutass] }, by: 0)

    // multiMap, not three independent maps of the same channel: generate_input's three input
    // channels are zipped POSITIONALLY by Nextflow and the module does not cross-check
    // meta/meta2/meta3, so the three parts must visibly come from one channel in one pass.
    ch_input_parts = ch_input_assembled.multiMap { _k, vmeta, view, maf, hla, mut, wt, muts, mutass ->
        maf_hla: [vmeta, maf, [], hla]
        phylo:   [vmeta, view, muts, mutass]
        netmhc:  [vmeta, mut, wt]
    }

    NEOANTIGENUTILS_NEOANTIGENINPUT(
        ch_input_parts.maf_hla,
        ch_input_parts.phylo,
        ch_input_parts.netmhc,
        ch_gtf_and_cdna
    )
    ch_versions = ch_versions.mix(NEOANTIGENUTILS_NEOANTIGENINPUT.out.versions.first())

    //
    // Per view: dropped-SSM metric. Runs on the *_input.json written here (BEFORE
    // NeoantigenEditing's compute_fitness deletes clone_mutations) against the view's summ.json,
    // joined on the view id so a summ can never meet another view's input.
    //
    ch_view_metrics_in = PHYLOWGS_SELECTVIEW.out.summ
        .map { vmeta, summ -> [vmeta.id, vmeta, summ] }
        .join(NEOANTIGENUTILS_NEOANTIGENINPUT.out.json.map { vmeta, json -> [vmeta.id, json] })
        .map { _id, vmeta, summ, json -> [vmeta, summ, json] }

    NEOEDIT_VIEWMETRICS(ch_view_metrics_in)
    ch_versions = ch_versions.mix(NEOEDIT_VIEWMETRICS.out.versions.first())

    // One row per view: patient, tumor, engine, then the view's metrics (Ruling 2).
    ch_view_metrics_tsv = NEOEDIT_VIEWMETRICS.out.metrics
        .map { vmeta, tsv -> ([vmeta.patient, vmeta.sample_id, vmeta.engine] + readViewMetrics(tsv.toRealPath())).join('\t') + '\n' }
        .collectFile(
            name: 'multisample_view_metrics.tsv',
            storeDir: "${params.outdir}",
            seed: (['patient', 'tumor', 'engine'] + viewMetricColumns()).join('\t') + '\n',
            sort: true
        )

    //
    // Ruling 18: a failed view (dropped joint SSM under multisample_fail_on_drop, or any other
    // error of the check) fails only its PATIENT. NEOEDIT_VIEWMETRICS is 'ignore'd
    // (conf/modules.config), so a patient goes on to NeoantigenEditing only once EVERY one of its
    // views (n_samples x engines) has metrics; a patient with a missing view never does and is
    // listed by viewMetricsFailures() below. groupTuple(remainder) releases complete patients as
    // soon as they are complete; an incomplete one only at the end, where it is dropped.
    //
    def n_engines = ['python', 'go'].count { e -> params.phylowgs_engine in [e, 'both'] }
    ch_views_per_patient = ch_joint_in.map { pmeta, ids, _gmafs, _cnvs -> [pmeta.id, ids.size() * n_engines] }
    ch_views_ok = NEOEDIT_VIEWMETRICS.out.metrics
        .map { vmeta, _tsv -> [vmeta.patient, vmeta.id] }
        .combine(ch_views_per_patient, by: 0)
        .map { patient, view, n -> [groupKey(patient, n), view] }
        .groupTuple(remainder: true)
        .filter { key, views -> views.size() == key.getGroupSize() }
        .map { key, _views -> key.toString() }

    ch_neoedit_in = NEOANTIGENUTILS_NEOANTIGENINPUT.out.json
        .map { vmeta, json -> [vmeta.patient, vmeta, json] }
        .combine(ch_views_ok, by: 0)
        .map { _patient, vmeta, json -> [vmeta, json] }

    NEOANTIGEN_EDITING(ch_neoedit_in, iedbfasta)
    ch_versions = ch_versions.mix(NEOANTIGEN_EDITING.out.versions)

    ch_annotated = NEOANTIGEN_EDITING.out.annotated_output

    //
    // Per-tumor (Option B) outputs. The view's neoantigens are the PATIENT's union set, so a
    // per-tumor view of them is built here: NEOANTIGENUTILS_CONVERTANNOTJSON turns the view's
    // annotated JSON into the union table (not published in patient-level mode -- the
    // per-tumor <prefix>_neoantigens.tsv replaces it), and NEOEDIT_PERTUMORCOUNTS filters it,
    // the *_input.json and the annotated JSON of the SAME view down to the variants that tumor
    // itself called. The cBioPortal manifest row for a tumor must use those per-tumor
    // <prefix>.annotated.json / <prefix>.input.json, never the union files.
    //
    NEOANTIGENUTILS_CONVERTANNOTJSON(ch_annotated)
    ch_versions = ch_versions.mix(NEOANTIGENUTILS_CONVERTANNOTJSON.out.versions.first())

    // ONE join on the view id for the three view artifacts (the module cross-checks the
    // input/annotated pair and fails if they are not the same view).
    ch_pertumor_in = NEOANTIGENUTILS_CONVERTANNOTJSON.out.neoantigenTSV
        .map { vmeta, tsv -> [vmeta.id, vmeta, tsv] }
        .join(ch_neoedit_in.map { vmeta, json -> [vmeta.id, json] },
              failOnMismatch: true, failOnDuplicate: true)
        .join(ch_annotated.map { vmeta, json -> [vmeta.id, json] },
              failOnMismatch: true, failOnDuplicate: true)
        .map { _id, vmeta, tsv, view_input, annotated -> [vmeta.patient, vmeta, tsv, view_input, annotated] }
        .combine(ch_patient_mafs.map { pmeta, ids, mafs -> [pmeta.id, ids, mafs] }, by: 0)
        // the patient's genotyped MAFs, in the same id order (ch_joint_in checked it by name):
        // only for the descriptive n_variants_genotyped_support; `called` stays the bare_chrom MAFs
        .combine(ch_joint_in.map { pmeta, ids, gmafs, _cnvs -> [pmeta.id, ids, gmafs] }, by: 0)
        .map { _patient, vmeta, tsv, view_input, annotated, ids, mafs, gids, gmafs ->
            if (gids != ids) {
                error "MULTISAMPLE_NEOEDIT (${vmeta.patient}): genotyped MAF ids ${gids} differ from the tumor MAF ids ${ids}"
            }
            [vmeta, ids, mafs, tsv, view_input, annotated, gmafs]
        }

    NEOEDIT_PERTUMORCOUNTS(ch_pertumor_in)
    ch_versions = ch_versions.mix(NEOEDIT_PERTUMORCOUNTS.out.versions.first())

    // Ruling 19: a NEOEDIT_PERTUMORCOUNTS failure (any per_tumor_counts.py check) fails THAT
    // PATIENT ONLY. The task is ignored (conf/modules.config); a patient's presence matrix, its
    // rows of neoedit_per_tumor_counts.tsv and the per-tumor emits are released only once every
    // one of its views (n_samples x engines, as for the view check) has counts.
    ch_counts_ok = NEOEDIT_PERTUMORCOUNTS.out.counts
        .map { vmeta, _tsv -> [vmeta.patient, vmeta.id] }
        .combine(ch_views_per_patient, by: 0)
        .map { patient, view, n -> [groupKey(patient, n), view] }
        .groupTuple(remainder: true)
        .filter { key, views -> views.size() == key.getGroupSize() }
        .map { key, _views -> key.toString() }

    // [vmeta, file] of the patients whose every view has per-tumor counts
    ch_pertumor_neoantigens = gateViewsOnPatients(NEOEDIT_PERTUMORCOUNTS.out.neoantigens, ch_counts_ok)
    ch_pertumor_annotated   = gateViewsOnPatients(NEOEDIT_PERTUMORCOUNTS.out.annotated_json, ch_counts_ok)
    ch_pertumor_tree        = gateViewsOnPatients(NEOEDIT_PERTUMORCOUNTS.out.tree_json, ch_counts_ok)
    ch_pertumor_counts      = gateViewsOnPatients(NEOEDIT_PERTUMORCOUNTS.out.counts, ch_counts_ok)

    // One presence matrix per (patient, engine), from the PRIMARY view's union table: every
    // view of a patient/engine carries the same neoantigens, and picking the primary keeps the
    // task hash stable.
    ch_presence_in = NEOANTIGENUTILS_CONVERTANNOTJSON.out.neoantigenTSV
        .filter { vmeta, _tsv -> vmeta.idx == 0 }
        .map { vmeta, tsv -> [vmeta.patient, vmeta.engine, tsv] }
        .combine(ch_counts_ok, by: 0)
        .combine(ch_patient_mafs.map { pmeta, ids, mafs -> [pmeta.id, pmeta, ids, mafs] }, by: 0)
        .map { patient, engine, tsv, pmeta, ids, mafs ->
            [pmeta + [id: "${patient}__${engine}".toString(), patient: patient, engine: engine], ids, mafs, tsv]
        }

    NEOEDIT_PRESENCEMATRIX(ch_presence_in)
    ch_versions = ch_versions.mix(NEOEDIT_PRESENCEMATRIX.out.versions.first())

    // One row per view (= per patient x tumor x engine), next to multisample_view_metrics.tsv.
    ch_per_tumor_counts_tsv = ch_pertumor_counts
        .map { _meta, tsv -> tsv }
        .collectFile(
            name: 'neoedit_per_tumor_counts.tsv',
            storeDir: "${params.outdir}",
            keepHeader: true,
            skip: 1,
            sort: true
        )

    //
    // Failed-patient accounting. Every patient of ch_patients must end EITHER with a presence
    // matrix (its last patient-level output) OR in the failure list; a patient in neither, or
    // in both, fails the run here. The table is written even when empty (header only), so its
    // presence affirms "no patient failed" rather than "never written".
    //
    // Genotyping failures (Ruling 16): an ignored GBCMS_MULTI / MAF_SPLITGENOTYPED task leaves
    // no output, so the failed patients are those that entered a stage and left nothing. Known
    // only once both processes are done (collect).
    ch_genotyping_failed = ch_gbcms_in.map { pmeta, _ids, _bams, _bais, _sites -> ['in', pmeta.id] }
        .mix(ch_gbcms_ok.map { patient -> ['gbcms', patient] })
        .mix(ch_split_ok.map { patient -> ['split', patient] })
        .collect(flat: false)
        .flatMap { recs -> genotypingFailures(recs) }
    ch_genotyping_failed.subscribe { patient, check, reason ->
        log.warn "multisample: ${patient}: ${check} FAILED, patient dropped (other patients continue): ${reason}"
    }
    // Every patient that entered GBCMS failed there: most likely a run-wide cause, not the patients
    ch_gbcms_in.map { pmeta, _ids, _bams, _bais, _sites -> ['in', pmeta.id] }
        .mix(ch_gbcms_ok.map { patient -> ['gbcms', patient] })
        .collect(flat: false)
        .subscribe { recs ->
            if (allGenotypingFailedAtGbcms(recs)) {
                log.error "multisample: GBCMS_MULTI failed for EVERY patient (${taggedIds(recs, 'in').size()}): likely a run-wide cause -- check params.gbcms_fasta / gbcms_fasta_fai (build and contig style vs the BAMs), BAM/index access from the compute nodes, and the GBCMS container"
            }
        }

    MULTISAMPLE_GENOTYPING_FAILED(ch_genotyping_failed.map { patient, check, reason -> [patient, check, reason, 'genotyping_FAILED.tsv'] })

    // View-metrics failures (Ruling 18): every view handed to NEOEDIT_VIEWMETRICS vs every view
    // with metrics, once the process is done.
    ch_view_failed = ch_view_metrics_in.map { vmeta, _summ, _json -> ['view', vmeta.patient, vmeta.id] }
        .mix(NEOEDIT_VIEWMETRICS.out.metrics.map { vmeta, _tsv -> ['metrics', vmeta.patient, vmeta.id] })
        .collect(flat: false)
        .flatMap { recs -> viewMetricsFailures(recs, params.multisample_fail_on_drop) }
    ch_view_failed.subscribe { patient, check, reason ->
        log.warn "multisample: ${patient}: ${check} FAILED, patient dropped (other patients continue): ${reason}"
    }

    MULTISAMPLE_SSM_DROP_FAILED(ch_view_failed.map { patient, check, reason -> [patient, check, reason, 'ssm_drop_FAILED.tsv'] })

    // Union failures (Ruling 19): every patient handed to PATIENT_UNION_MAF vs every patient with
    // union outputs, once the process is done.
    ch_union_failed = ch_patient_mafs.map { pmeta, _ids, _mafs -> ['in', pmeta.id] }
        .mix(ch_union_ok_ids.map { patient -> ['out', patient] })
        .collect(flat: false)
        .flatMap { recs -> unionFailures(recs) }
    // Per-tumor-count failures (Ruling 19): every view handed to NEOEDIT_PERTUMORCOUNTS vs every
    // view with counts.
    ch_pertumor_failed = ch_pertumor_in.map { vmeta, _ids, _mafs, _tsv, _vin, _ann, _gmafs -> ['view', vmeta.patient, vmeta.id] }
        .mix(NEOEDIT_PERTUMORCOUNTS.out.counts.map { vmeta, _tsv -> ['counts', vmeta.patient, vmeta.id] })
        .collect(flat: false)
        .flatMap { recs -> perTumorCountsFailures(recs) }
    // Every patient handed to the union failed there: most likely a run-wide cause (reference build)
    ch_patient_mafs.map { pmeta, _ids, _mafs -> ['in', pmeta.id] }
        .mix(ch_union_ok_ids.map { patient -> ['out', patient] })
        .collect(flat: false)
        .subscribe { recs ->
            if (allFailedAtUnion(recs)) {
                log.error "multisample: PATIENT_UNION_MAF failed for EVERY patient (${taggedIds(recs, 'in').size()}): likely a run-wide cause -- check that params.gbcms_fasta / gbcms_fasta_fai are the genome build the MAFs were called on (positions past contig ends, reference-allele mismatches), and the MAF annotation source"
            }
        }
    ch_union_failed.mix(ch_pertumor_failed).subscribe { patient, check, reason ->
        log.warn "multisample: ${patient}: ${check} FAILED, patient dropped (other patients continue): ${reason}"
    }

    MULTISAMPLE_UNION_FAILED(ch_union_failed.map { patient, check, reason -> [patient, check, reason, 'union_FAILED.tsv'] })
    MULTISAMPLE_PERTUMOR_FAILED(ch_pertumor_failed.map { patient, check, reason -> [patient, check, reason, 'per_tumor_counts_FAILED.tsv'] })

    ch_failed_tsv = ch_patients.map { pmeta, _metas -> ['all', pmeta.id, []] }
        .mix(NEOEDIT_PRESENCEMATRIX.out.presence.map { pmeta, _tsv -> ['done', pmeta.patient, []] })
        .mix(ch_hla_failed.map { patient, check, reason -> ['failed', patient, [check, reason]] })
        .mix(ch_genotyping_failed.map { patient, check, reason -> ['failed', patient, [check, reason]] })
        .mix(ch_view_failed.map { patient, check, reason -> ['failed', patient, [check, reason]] })
        .mix(ch_union_failed.map { patient, check, reason -> ['failed', patient, [check, reason]] })
        .mix(ch_pertumor_failed.map { patient, check, reason -> ['failed', patient, [check, reason]] })
        .collect(flat: false)
        .map { recs -> failedPatientsTable(recs) }
        .collectFile(name: 'multisample_failed_patients.tsv', storeDir: "${params.outdir}")

    ch_failed_tsv.subscribe { tsv ->
        def rows = tsv.readLines().drop(1)
        rows.each { row -> log.error "multisample: patient FAILED (no patient-level outputs): ${row.replace('\t', ' | ')}" }
        if (rows) {
            log.error "multisample: ${rows.size()} patient(s) failed, see ${params.outdir}/multisample_failed_patients.tsv; the run exits non-zero"
        }
    }

    // Run exit status: MULTISAMPLE_FAILED_PATIENTS fails (exit 1) on a non-empty table. It is
    // released only after every terminal output of every other patient (view metrics, per-tumor
    // counts, presence via ch_failed_tsv, and every restored netMHC TSV -- the netMHCstabpan ones
    // are published leaves nothing else waits on, and every genotyping_FAILED.tsv) has been
    // written, so failing it stops nothing.
    ch_terminal_done = ch_view_metrics_tsv
        .mix(ch_per_tumor_counts_tsv, MULTISAMPLE_PEPTIDES.out.restored.map { _meta, tsv -> tsv },
             MULTISAMPLE_GENOTYPING_FAILED.out.report.map { _patient, tsv -> tsv },
             MULTISAMPLE_SSM_DROP_FAILED.out.report.map { _patient, tsv -> tsv },
             MULTISAMPLE_UNION_FAILED.out.report.map { _patient, tsv -> tsv },
             MULTISAMPLE_PERTUMOR_FAILED.out.report.map { _patient, tsv -> tsv })
        .collect()
        .ifEmpty([])
        .map { _files -> true }

    MULTISAMPLE_FAILED_PATIENTS(ch_failed_tsv.combine(ch_terminal_done).map { tsv, _done -> tsv })
    ch_versions = ch_versions.mix(MULTISAMPLE_FAILED_PATIENTS.out.versions)

    emit:
    failed_patients_tsv = ch_failed_tsv      // channel: multisample_failed_patients.tsv (header-only when none failed)
    annotated = ch_annotated                 // channel: [ val(vmeta), annotated json ]  (one per patient x tumor x engine)
    view_metrics_tsv = ch_view_metrics_tsv   // channel: multisample_view_metrics.tsv (one row per view)
    per_tumor_counts_tsv = ch_per_tumor_counts_tsv            // channel: neoedit_per_tumor_counts.tsv
    per_tumor_neoantigens = ch_pertumor_neoantigens  // channel: [ val(vmeta), <prefix>_neoantigens.tsv ] (patients with every view's counts)
    per_tumor_annotated   = ch_pertumor_annotated    // channel: [ val(vmeta), <prefix>.annotated.json ]
    per_tumor_tree_json   = ch_pertumor_tree         // channel: [ val(vmeta), <prefix>.input.json ]
    presence  = NEOEDIT_PRESENCEMATRIX.out.presence  // channel: [ val(pmeta), <patient>__<engine>.neoantigen_presence.tsv ]
    union_maf = ch_union_ok.map { _patient, pmeta, maf -> [pmeta, maf] }  // channel: [ val(pmeta), <patient>.union.maf ] (genotyped patients only)
    versions  = ch_versions                  // channel: [ versions.yml ]
}

// The two symmetric guards on what one view's generate_input is handed, as hard errors rather
// than as something a later metric would notice (Ruling 9):
//   - the MAF must be the PATIENT's union MAF (`<patient>.union.maf`). A view fed its own tumor's
//     MAF is exactly the defect this task removed -- it would drop every joint SSM private to
//     another tumor -- and that would only show up as a dropped-SSM count after generate_input
//     had already run.
//   - the summ must be THIS view's (`PHYLOWGS_SELECTVIEW` writes `<view id>.summ.json.gz`). A
//     swapped summ would give the view another tumor's clone frequencies and would surface only
//     later, as a clone-set mismatch.
// Both are name-based, so no `ext.prefix` may be set on PATIENT_UNION_MAF or PHYLOWGS_SELECTVIEW
// (noted in conf/modules.config next to those selectors).
def checkViewInputs(Map vmeta, String maf_name, String summ_name) {
    if (maf_name != "${vmeta.patient}.union.maf") {
        error "MULTISAMPLE_NEOEDIT (${vmeta.id}): generate_input must be given the patient's union MAF (${vmeta.patient}.union.maf), got ${maf_name}"
    }
    if (summ_name != "${vmeta.id}.summ.json.gz") {
        error "MULTISAMPLE_NEOEDIT (${vmeta.id}): generate_input must be given this view's own summ (${vmeta.id}.summ.json.gz), got ${summ_name}"
    }
    return true
}

// The genotyped per-sample MAFs handed to PHYLOWGS_CREATEINPUTMULTI must be `<id>.genotyped.maf`
// for the stream's ids, in that order: CREATEINPUTMULTI labels samples by position only, so a
// reordered list would silently give one tumor another's counts.
def checkGenotypedOrder(Map pmeta, List ids, gmafs) {
    def names = (gmafs instanceof List ? gmafs : [gmafs]).collect { it.name }
    def expected = ids.collect { "${it}.genotyped.maf".toString() }
    if (names != expected) {
        error "MULTISAMPLE_NEOEDIT (${pmeta.id}): genotyped MAFs ${names} do not match the rank-ordered sample ids (expected ${expected})"
    }
    return true
}

// Joint per-patient outputs of one engine, keyed by patient and tagged with the engine:
// [ patient, engine, summ, muts, mutass ].
def tagJointOutputs(ch_summ, ch_muts, ch_mutass, engine) {
    return ch_summ
        .join(ch_muts)
        .join(ch_mutass)
        .map { pmeta, summ, muts, mutass -> [pmeta.id, engine, summ, muts, mutass] }
}

// One line of multisample_failed_patients.tsv's `reason` column for a patient whose HLA_CHECK
// failed: every differing locus per tumor vs the primary, read from the per-patient report.
def hlaFailureReason(String patient, report) {
    def lines = report.readLines()
    if (lines.size() < 2) {
        error "MULTISAMPLE_NEOEDIT (${patient}): HLA_CHECK emitted a failure report with no difference rows: ${report}"
    }
    def diffs = lines.drop(1).collect { ln ->
        def c = ln.split('\t', -1)
        "${c[1]} ${c[3]}: primary ${c[4]} vs ${c[5]}".toString()
    }
    return "HLA mismatch between tumors (${diffs.join('; ')}); see ${patient}/hla_check_FAILED.tsv".toString()
}

// Patients whose genotyping failed (Ruling 16), as [patient, check, reason], from tagged records:
// ['in', patient] per patient handed to GBCMS_MULTI, ['gbcms', patient] per GBCMS table,
// ['split', patient] per split. An ignored task leaves no output, so a patient that entered a
// stage and left nothing failed there. The task's exit status and work dir are not available
// here: the reason points at Nextflow's own 'Error is ignored' line for that task. Fails on an
// output for a patient that never entered the stage (a wiring error, never a failure).
def genotypingFailures(List recs) {
    def entered = taggedIds(recs, 'in')
    def gbcms   = taggedIds(recs, 'gbcms')
    def split   = taggedIds(recs, 'split')
    if (!entered.containsAll(gbcms) || !gbcms.containsAll(split)) {
        error "MULTISAMPLE_NEOEDIT: genotyping outputs for patient(s) that never entered the stage: GBCMS_MULTI ${(gbcms - entered).sort()}, MAF_SPLITGENOTYPED ${(split - gbcms).sort()}"
    }
    return (entered - gbcms).sort().collect { p ->
        [p, 'GBCMS_MULTI', genotypingFailureReason('GBCMS_MULTI', p, 'non-zero exit, or output gate: no rows / barcode count != samples')]
    } + (gbcms - split).sort().collect { p ->
        [p, 'MAF_SPLITGENOTYPED', genotypingFailureReason('MAF_SPLITGENOTYPED', p, 'one-sided variants, unexpected barcode or zero-depth gate')]
    }
}

// Patients with at least one view that has no metrics (Ruling 18), as [patient, 'view_metrics',
// reason], from ['view', patient, view_id] per view handed to NEOEDIT_VIEWMETRICS and
// ['metrics', patient, view_id] per view with metrics. Fails on metrics for a view that was never
// handed in (a wiring error).
def viewMetricsFailures(List recs, fail_on_drop) {
    def why = fail_on_drop ? 'a dropped joint SSM (multisample_fail_on_drop) or another error of view_ssm_metrics.py' : 'an error of view_ssm_metrics.py'
    return failedViews(recs, 'metrics', 'view metrics', 'NEOEDIT_VIEWMETRICS').collect { p, bad, n ->
        [p, 'view_metrics', ("NEOEDIT_VIEWMETRICS failed for ${bad.size()} of ${n} view(s) (${bad.join(', ')}): ${why}; " +
            "task ignored, patient dropped. The counts (n_ssm_joint, n_ssm_dropped, ...) are in each failed view's .command.err; work dir: the 'Error is ignored' line for NEOEDIT_VIEWMETRICS (<view>) in .nextflow.log").toString()]
    }
}

// Patients with at least one view that has no per-tumor counts (Ruling 19), as [patient,
// 'per_tumor_counts', reason], from ['view', patient, view_id] per view handed to
// NEOEDIT_PERTUMORCOUNTS and ['counts', patient, view_id] per view with counts. Fails on counts
// for a view that was never handed in (a wiring error).
def perTumorCountsFailures(List recs) {
    return failedViews(recs, 'counts', 'per-tumor counts', 'NEOEDIT_PERTUMORCOUNTS').collect { p, bad, n ->
        [p, 'per_tumor_counts', ("NEOEDIT_PERTUMORCOUNTS failed for ${bad.size()} of ${n} view(s) (${bad.join(', ')}): a per_tumor_counts.py check " +
            "(called variants vs the union/genotyped MAFs, DEL neoantigen-key spelling, duplicate variant, input/annotated JSON mismatch) or another error; " +
            "task ignored, patient dropped. The script's message is in each failed view's .command.err; work dir: the 'Error is ignored' line for NEOEDIT_PERTUMORCOUNTS (<view>) in .nextflow.log").toString()]
    }
}

// [patient, sorted failed view ids, number of views] per patient with a view handed in (['view',
// patient, view_id]) but without an output (['<outTag>', patient, view_id]), sorted by patient.
// Fails on an output for a view that was never handed to `proc` (a wiring error).
def failedViews(List recs, String outTag, String what, String proc) {
    def views = recs.findAll { r -> r[0] == 'view' }.collect { r -> [r[1].toString(), r[2].toString()] }
    def outs  = recs.findAll { r -> r[0] == outTag }.collect { r -> [r[1].toString(), r[2].toString()] } as Set
    def unknown = outs - (views as Set)
    if (unknown) {
        error "MULTISAMPLE_NEOEDIT: ${what} for view(s) never handed to ${proc}: ${unknown.collect { u -> u[1] }.sort()}"
    }
    return views.groupBy { v -> v[0] }.findAll { _p, vs -> vs.any { v -> !(v in outs) } }.collect { p, vs ->
        [p, vs.findAll { v -> !(v in outs) }.collect { v -> v[1] }.sort(), vs.size()]
    }.sort { r -> r[0] }
}

// [vmeta, file] items of a per-view channel whose patient (vmeta.patient) is in ch_patients_ok.
def gateViewsOnPatients(ch_views, ch_patients_ok) {
    return ch_views
        .map { vmeta, f -> [vmeta.patient, vmeta, f] }
        .combine(ch_patients_ok, by: 0)
        .map { _patient, vmeta, f -> [vmeta, f] }
}

// Patients whose PATIENT_UNION_MAF left no output (Ruling 19), as [patient, 'union_maf',
// reason], from ['in', patient] per patient handed to it and ['out', patient] per patient with
// union outputs. Fails on an output for a patient that never entered (a wiring error).
def unionFailures(List recs) {
    def entered = taggedIds(recs, 'in')
    def out     = taggedIds(recs, 'out')
    if (!entered.containsAll(out)) {
        error "MULTISAMPLE_NEOEDIT: union outputs for patient(s) that never entered PATIENT_UNION_MAF: ${(out - entered).sort()}"
    }
    return (entered - out).sort().collect { p ->
        [p, 'union_maf', ("PATIENT_UNION_MAF failed (annotation conflict across tumors, duplicate variant key, a site on a contig missing from " +
            "gbcms_fasta_fai or past its length, reference-allele mismatch above multisample_max_ref_mismatch_frac, or another union_maf.py error); " +
            "task ignored, patient dropped. The script's message (counts and first examples) is in the task's .command.err; work dir: the 'Error is ignored' line for PATIENT_UNION_MAF (${p}) in .nextflow.log").toString()]
    }
}

// True when at least one patient entered GBCMS_MULTI (['in', p]) and none got a GBCMS table
// (['gbcms', p]): the run-wide-cause hint.
def allGenotypingFailedAtGbcms(List recs) {
    return !taggedIds(recs, 'in').isEmpty() && taggedIds(recs, 'gbcms').isEmpty()
}

// True when at least one patient entered PATIENT_UNION_MAF (['in', p]) and none left union
// outputs (['out', p]): the run-wide-cause hint (fix wave 4).
def allFailedAtUnion(List recs) {
    return !taggedIds(recs, 'in').isEmpty() && taggedIds(recs, 'out').isEmpty()
}

// The patient keys (as String) of the records tagged `tag`.
def taggedIds(List recs, String tag) {
    return recs.findAll { it[0] == tag }.collect { it[1].toString() } as Set
}

def genotypingFailureReason(String proc, String patient, String gates) {
    return "${proc} failed after its retries (${gates}); task ignored, patient dropped. Exit status and work dir: the 'Error is ignored' line for ${proc} (${patient}) in .nextflow.log; the script's own message (for the zero-depth gate: per-sample zero-depth counts and median depth) is in that work dir's .command.err".toString()
}

// multisample_failed_patients.tsv from tagged records: ['all', patient, []] per input
// patient, ['done', patient, []] per presence matrix, ['failed', patient, [check, reason]] per
// failed patient. Fails on a patient that is neither done nor failed (a silent drop), on one
// that is both, and on a done/failed patient that was never an input.
def failedPatientsTable(List recs) {
    // keys as String: a GString key would never equal a String one inside a Set
    def all    = recs.findAll { it[0] == 'all' }.collect { it[1].toString() } as Set
    def done   = recs.findAll { it[0] == 'done' }.collect { it[1].toString() } as Set
    def failedIds = recs.findAll { it[0] == 'failed' }.collect { it[1].toString() }
    def repeated = failedIds.countBy { it }.findAll { it.value > 1 }.keySet()
    if (repeated) {
        error "MULTISAMPLE_NEOEDIT: patient(s) ${repeated.sort()} listed as failed more than once"
    }
    def failed = recs.findAll { it[0] == 'failed' }.collectEntries { [(it[1].toString()): it[2]] }
    def unaccounted = all - done - failed.keySet()
    if (unaccounted) {
        error "MULTISAMPLE_NEOEDIT: patient(s) ${unaccounted.sort()} produced no patient-level outputs and are not in the failure list (silent drop)"
    }
    def both = done.intersect(failed.keySet())
    if (both) {
        error "MULTISAMPLE_NEOEDIT: patient(s) ${both.sort()} both failed and produced outputs"
    }
    def unknown = (done + failed.keySet()) - all
    if (unknown) {
        error "MULTISAMPLE_NEOEDIT: patient(s) ${unknown.sort()} are not in ch_patients"
    }
    def rows = failed.keySet().sort().collect { p -> ([p] + failed[p]).join('\t') + '\n' }
    return 'patient\tcheck\treason\n' + rows.join('')
}
