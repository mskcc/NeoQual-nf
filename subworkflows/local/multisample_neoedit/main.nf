include { PHYLOWGS_PARSECNVS              } from '../../../modules/msk/phylowgs/parsecnvs/main'
include { PHYLOWGS_JOINT                  } from '../phylowgs_joint/main'
include { PHYLOWGS_SELECTVIEW             } from '../../../modules/local/phylowgs/selectview/main'
include { NEOANTIGENUTILS_NEOANTIGENINPUT } from '../../../modules/msk/neoantigenutils/neoantigeninput/main'
include { NEOANTIGEN_EDITING              } from '../../msk/neoantigen_editing/main'
include { NEOEDIT_PAIR                    } from '../../../modules/local/neoedit/pair/main'
include { MAF_NORMALISE_CHROM            } from '../../../modules/local/maf/normalisechrom/main'
include { HLA_CHECK                       } from '../../../modules/local/hla/check/main'
include { NEOEDIT_VIEWMETRICS             } from '../../../modules/local/neoedit/viewmetrics/main'
include { PATIENT_UNION_MAF               } from '../../../modules/local/maf/union/main'
include { MULTISAMPLE_PEPTIDES            } from '../multisample_peptides/main'
include { NEOANTIGENUTILS_CONVERTANNOTJSON } from '../../../modules/msk/neoantigenutils/convertannotjson/main'
include { NEOEDIT_PERTUMORCOUNTS          } from '../../../modules/local/neoedit/pertumorcounts/main'
include { NEOEDIT_PRESENCEMATRIX          } from '../../../modules/local/neoedit/presencematrix/main'
include { MULTISAMPLE_FAILED_PATIENTS     } from '../../../modules/local/multisample/failedpatients/main'

// Columns of neoedit_step4.tsv after (patient, later, engine): the keys fit_step4 writes
// into <prefix>.step4.json (bin/neoedit_pair.py), spec section 5.3. A key the JSON does not
// carry is written as NA, never as 0 (stub runs write an empty object).
// The step4 TSV then carries the per-view dropped-SSM metric (NEOEDIT_VIEWMETRICS,
// bin/view_ssm_metrics.py) of the pair's primary view and later view as primary_<col> and
// later_<col>, because a row is a pair and one number could not say which view it described.
def step4Columns() {
    return ['Sigma_I', 'Sigma_P', 'KL_prediction', 'KL_null', 'N_eff', 'delta_ll', 'n_trees',
            'n_clones_new']
}

// Columns of <view>.ssm_metrics.tsv (same order the script writes them).
def viewMetricColumns() {
    return ['n_ssm_joint', 'n_ssm_kept', 'n_ssm_dropped', 'frac_ssm_dropped',
            'n_clones_emptied', 'n_clones_partial']
}

def step4MetricColumns() {
    return ['primary', 'later'].collectMany { v -> viewMetricColumns().collect { c -> "${v}_${c}".toString() } }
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
 * patient on that union MAF (MULTISAMPLE_PEPTIDES) -> per-patient joint PhyloWGS fit ->
 * per-tumor summ.json view -> generate_input per view on the UNION inputs ->
 * NeoantigenEditing per view -> one NEOEDIT_PAIR per (patient, later tumor, engine), plus
 * the per-tumor Option B outputs (NEOEDIT_PERTUMORCOUNTS / NEOEDIT_PRESENCEMATRIX).
 *
 * Patient-level mode runs NO per-tumor GENERATE_MUTATED_PEPTIDES / netMHC: peptides and
 * netMHCpan run once per patient here, on the union MAF, so every view of a patient sees the
 * same neoantigens (the joint trees carry the union of the tumors' SSMs). The single-sample
 * path in workflows/neoqual-nf.nf is untouched.
 *
 * take:
 *   ch_tumors_in     [ meta(id, patient, order, idx), maf, facets_hisens_cncf, hla ]  (MULTISAMPLE_INPUT.out.tumors)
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
        .map { meta, _maf, _facets, hla -> [meta.id, meta, hla] }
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
        .map { meta, maf, facets, hla -> [meta.patient, meta, maf, facets, hla] }
        .combine(ch_patients_ok.map { patient, _pmeta -> patient }, by: 0)
        .map { _patient, meta, maf, facets, hla -> [meta, maf, facets, hla] }

    //
    // Bare chromosome names per tumor MAF: PhyloWGS drops chr-prefixed rows and names its ssms
    // bare, so every consumer below (joint input AND generate_input's ssm lookup) gets the
    // normalised MAF. Patient-level mode only; the single-sample path never reaches here.
    //
    MAF_NORMALISE_CHROM(ch_tumors_gated.map { meta, maf, _facets, _hla -> [meta, maf] })
    ch_versions = ch_versions.mix(MAF_NORMALISE_CHROM.out.versions.first())

    ch_tumors = ch_tumors_gated
        .map { meta, _maf, facets, hla -> [meta.id, meta, facets, hla] }
        .join(MAF_NORMALISE_CHROM.out.maf.map { meta, maf -> [meta.id, maf] }, failOnDuplicate: true)
        .map { _id, meta, facets, hla, maf -> [meta, maf, facets, hla] }

    //
    // Per tumor: CNVs (unchanged module, unchanged ext.args)
    //
    PHYLOWGS_PARSECNVS(ch_tumors.map { meta, _maf, facets, _hla -> [meta, facets] })
    ch_versions = ch_versions.mix(PHYLOWGS_PARSECNVS.out.versions)

    //
    // Per patient: ONE rank-sorted [idx, id, maf, cnv] stream -> the three parallel lists
    // PHYLOWGS_CREATEINPUTMULTI requires (building them from separate joins would let
    // samples swap silently; see the contract in createinputmulti/main.nf).
    //
    ch_maf_cnv = ch_tumors
        .map { meta, maf, _facets, _hla -> [meta.id, meta, maf] }
        .join(PHYLOWGS_PARSECNVS.out.cnv.map { meta, cnv -> [meta.id, cnv] }, failOnDuplicate: true)
        .map { _id, meta, maf, cnv -> [meta, maf, cnv] }

    ch_joint_in = ch_maf_cnv
        .map { meta, maf, cnv -> [meta.patient, [meta.idx, meta.id, maf, cnv]] }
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
            [pmeta, ranked.collect { it[1] }, ranked.collect { it[2] }, ranked.collect { it[3] }]
        }

    //
    // Per patient: the union MAF, and the peptide/netMHC stage on it. Both read the SAME
    // rank-sorted stream the joint input uses (primary first), so no join can reorder or swap
    // a tumor between PhyloWGS, the union MAF and the per-tumor post-step below.
    //
    ch_patient_mafs = ch_joint_in.map { pmeta, ids, mafs, _cnvs -> [pmeta, ids, mafs] }

    PATIENT_UNION_MAF(ch_patient_mafs)
    ch_versions = ch_versions.mix(PATIENT_UNION_MAF.out.versions.first())

    // The patient's HLA is the PRIMARY tumor's (idx == 0), released only after HLA_CHECK
    // passed, so netMHC runs with alleles every tumor of the patient shares. generate_input
    // gets that same file for every view, i.e. exactly the alleles netMHC was run with.
    // (plain join: ch_tumors is the gated side, so a tumor of a patient whose HLA_CHECK failed
    // is dropped here on purpose -- that patient is already in ch_hla_failed.)
    ch_primary_hla = ch_tumors
        .map { meta, _maf, _facets, hla -> [meta.id, meta, hla] }
        .join(ch_hla_string.map { meta, hla_str -> [meta.id, hla_str.toString().trim()] }, failOnDuplicate: true)
        .filter { _id, meta, _hla_file, _hla_str -> meta.idx == 0 }
        .map { _id, meta, hla_file, hla_str -> [meta.patient, hla_file, hla_str] }

    MULTISAMPLE_PEPTIDES(
        PATIENT_UNION_MAF.out.maf
            .map { pmeta, maf -> [pmeta.id, pmeta, maf] }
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

    PHYLOWGS_JOINT.out.imputed.subscribe { pmeta, count ->
        log.info "multisample: ${pmeta.id}: ${count} imputed ssm sites (absent from >=1 tumor MAF)"
    }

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
        .combine(ch_tumors.map { meta, _maf, _facets, _hla -> [meta.patient, meta] }, by: 0)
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
    ch_patient_inputs = PATIENT_UNION_MAF.out.maf
        .map { pmeta, maf -> [pmeta.id, maf] }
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

    ch_view_metrics = NEOEDIT_VIEWMETRICS.out.metrics
        .map { vmeta, tsv -> ["${vmeta.patient}::${vmeta.engine}::${vmeta.sample_id}".toString(), readViewMetrics(tsv.toRealPath())] }

    NEOANTIGEN_EDITING(NEOANTIGENUTILS_NEOANTIGENINPUT.out.json, iedbfasta)
    ch_versions = ch_versions.mix(NEOANTIGEN_EDITING.out.versions)

    //
    // Pairs: primary view (order == 1, i.e. idx == 0) x each later view of the same
    // (patient, engine). With 3+ tumors the primary annotated JSON is reused as-is
    // (the same file) across that patient's pairs.
    //
    ch_annotated = NEOANTIGEN_EDITING.out.annotated_output

    ch_primary = ch_annotated
        .filter { meta, _json -> meta.idx == 0 }
        .map { meta, json -> ["${meta.patient}::${meta.engine}".toString(), meta.sample_id, json] }

    ch_pairs = ch_annotated
        .filter { meta, _json -> meta.idx != 0 }
        .map { meta, json -> ["${meta.patient}::${meta.engine}".toString(), meta, json] }
        .combine(ch_primary, by: 0)
        .map { _key, lmeta, later_json, primary_sample, primary_json ->
            [
                [
                    id: "${lmeta.patient}__${lmeta.sample_id}__${lmeta.engine}".toString(),
                    patient: lmeta.patient,
                    primary: primary_sample,
                    later: lmeta.sample_id,
                    engine: lmeta.engine,
                ],
                primary_json,
                later_json,
            ]
        }

    NEOEDIT_PAIR(ch_pairs)
    ch_versions = ch_versions.mix(NEOEDIT_PAIR.out.versions.first())

    //
    // Collected tables. neoedit_pairs.tsv records which primary view each pair used, so
    // primary reuse (and a mis-wired join) is visible in the outputs, not only in a log.
    //
    ch_pairs_tsv = ch_pairs
        .map { meta, primary_json, later_json ->
            [meta.patient, meta.later, meta.engine, primary_json.name, later_json.name].join('\t') + '\n'
        }
        .collectFile(
            name: 'neoedit_pairs.tsv',
            storeDir: "${params.outdir}",
            seed: "patient\tlater\tengine\tprimary_view\tlater_view\n",
            sort: true
        )

    // One row per pair: step4 values, then the primary view's and the later view's metrics.
    // combine(by: 0) (not join) because a primary view is shared by all of a patient's pairs.
    ch_step4_tsv = NEOEDIT_PAIR.out.step4
        .map { meta, step4 -> ["${meta.patient}::${meta.engine}::${meta.primary}".toString(), meta, step4] }
        .combine(ch_view_metrics, by: 0)
        .map { _k, meta, step4, prim_metrics -> ["${meta.patient}::${meta.engine}::${meta.later}".toString(), meta, step4, prim_metrics] }
        .combine(ch_view_metrics, by: 0)
        .map { _k, meta, step4, prim_metrics, later_metrics ->
            def parsed = new groovy.json.JsonSlurper().parseText(step4.text)
            def values = step4Columns().collect { k -> parsed instanceof Map && parsed.containsKey(k) ? parsed[k] : 'NA' }
            ([meta.patient, meta.later, meta.engine] + values + prim_metrics + later_metrics).join('\t') + '\n'
        }
        .collectFile(
            name: 'neoedit_step4.tsv',
            storeDir: "${params.outdir}",
            seed: (['patient', 'later', 'engine'] + step4Columns() + step4MetricColumns()).join('\t') + '\n',
            sort: true
        )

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
        .join(NEOANTIGENUTILS_NEOANTIGENINPUT.out.json.map { vmeta, json -> [vmeta.id, json] },
              failOnMismatch: true, failOnDuplicate: true)
        .join(ch_annotated.map { vmeta, json -> [vmeta.id, json] },
              failOnMismatch: true, failOnDuplicate: true)
        .map { _id, vmeta, tsv, view_input, annotated -> [vmeta.patient, vmeta, tsv, view_input, annotated] }
        .combine(ch_patient_mafs.map { pmeta, ids, mafs -> [pmeta.id, ids, mafs] }, by: 0)
        .map { _patient, vmeta, tsv, view_input, annotated, ids, mafs ->
            [vmeta, ids, mafs, tsv, view_input, annotated]
        }

    NEOEDIT_PERTUMORCOUNTS(ch_pertumor_in)
    ch_versions = ch_versions.mix(NEOEDIT_PERTUMORCOUNTS.out.versions.first())

    // One presence matrix per (patient, engine), from the PRIMARY view's union table: every
    // view of a patient/engine carries the same neoantigens, and picking the primary keeps the
    // task hash stable.
    ch_presence_in = NEOANTIGENUTILS_CONVERTANNOTJSON.out.neoantigenTSV
        .filter { vmeta, _tsv -> vmeta.idx == 0 }
        .map { vmeta, tsv -> [vmeta.patient, vmeta.engine, tsv] }
        .combine(ch_patient_mafs.map { pmeta, ids, mafs -> [pmeta.id, pmeta, ids, mafs] }, by: 0)
        .map { patient, engine, tsv, pmeta, ids, mafs ->
            [pmeta + [id: "${patient}__${engine}".toString(), patient: patient, engine: engine], ids, mafs, tsv]
        }

    NEOEDIT_PRESENCEMATRIX(ch_presence_in)
    ch_versions = ch_versions.mix(NEOEDIT_PRESENCEMATRIX.out.versions.first())

    // One row per view (= per patient x tumor x engine), next to neoedit_step4.tsv.
    ch_per_tumor_counts_tsv = NEOEDIT_PERTUMORCOUNTS.out.counts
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
    ch_failed_tsv = ch_patients.map { pmeta, _metas -> ['all', pmeta.id, []] }
        .mix(NEOEDIT_PRESENCEMATRIX.out.presence.map { pmeta, _tsv -> ['done', pmeta.patient, []] })
        .mix(ch_hla_failed.map { patient, check, reason -> ['failed', patient, [check, reason]] })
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
    // released only after every terminal output of every other patient (pairs, step4, per-tumor
    // counts, presence via ch_failed_tsv, and every restored netMHC TSV -- the netMHCstabpan ones
    // are published leaves nothing else waits on) has been written, so failing it stops nothing.
    ch_terminal_done = ch_step4_tsv
        .mix(ch_pairs_tsv, ch_per_tumor_counts_tsv, MULTISAMPLE_PEPTIDES.out.restored.map { _meta, tsv -> tsv })
        .collect()
        .ifEmpty([])
        .map { _files -> true }

    MULTISAMPLE_FAILED_PATIENTS(ch_failed_tsv.combine(ch_terminal_done).map { tsv, _done -> tsv })
    ch_versions = ch_versions.mix(MULTISAMPLE_FAILED_PATIENTS.out.versions)

    emit:
    failed_patients_tsv = ch_failed_tsv      // channel: multisample_failed_patients.tsv (header-only when none failed)
    annotated = ch_annotated                 // channel: [ val(vmeta), annotated json ]  (one per patient x tumor x engine)
    step4     = NEOEDIT_PAIR.out.step4       // channel: [ val(meta), step4.json ]
    step3     = NEOEDIT_PAIR.out.step3       // channel: [ val(meta), step3_clones.tsv ]
    tilde     = NEOEDIT_PAIR.out.annotated   // channel: [ val(meta), [ *.tilde.json ] ]
    step4_tsv = ch_step4_tsv                 // channel: neoedit_step4.tsv
    pairs_tsv = ch_pairs_tsv                 // channel: neoedit_pairs.tsv
    per_tumor_counts_tsv = ch_per_tumor_counts_tsv            // channel: neoedit_per_tumor_counts.tsv
    per_tumor_neoantigens = NEOEDIT_PERTUMORCOUNTS.out.neoantigens      // channel: [ val(vmeta), <prefix>_neoantigens.tsv ]
    per_tumor_annotated   = NEOEDIT_PERTUMORCOUNTS.out.annotated_json   // channel: [ val(vmeta), <prefix>.annotated.json ]
    per_tumor_tree_json   = NEOEDIT_PERTUMORCOUNTS.out.tree_json        // channel: [ val(vmeta), <prefix>.input.json ]
    presence  = NEOEDIT_PRESENCEMATRIX.out.presence  // channel: [ val(pmeta), <patient>__<engine>.neoantigen_presence.tsv ]
    union_maf = PATIENT_UNION_MAF.out.maf    // channel: [ val(pmeta), <patient>.union.maf ]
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

// multisample_failed_patients.tsv from tagged records: ['all', patient, []] per input
// patient, ['done', patient, []] per presence matrix, ['failed', patient, [check, reason]] per
// failed patient. Fails on a patient that is neither done nor failed (a silent drop), on one
// that is both, and on a done/failed patient that was never an input.
def failedPatientsTable(List recs) {
    // keys as String: a GString key would never equal a String one inside a Set
    def all    = recs.findAll { it[0] == 'all' }.collect { it[1].toString() } as Set
    def done   = recs.findAll { it[0] == 'done' }.collect { it[1].toString() } as Set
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
