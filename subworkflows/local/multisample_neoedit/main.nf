include { PHYLOWGS_PARSECNVS              } from '../../../modules/msk/phylowgs/parsecnvs/main'
include { PHYLOWGS_JOINT                  } from '../phylowgs_joint/main'
include { PHYLOWGS_SELECTVIEW             } from '../../../modules/local/phylowgs/selectview/main'
include { NEOANTIGENUTILS_NEOANTIGENINPUT } from '../../../modules/msk/neoantigenutils/neoantigeninput/main'
include { NEOANTIGEN_EDITING              } from '../../msk/neoantigen_editing/main'
include { NEOEDIT_PAIR                    } from '../../../modules/local/neoedit/pair/main'
include { MAF_NORMALISE_CHROM            } from '../../../modules/local/maf/normalisechrom/main'
include { HLA_CHECK                       } from '../../../modules/local/hla/check/main'
include { NEOEDIT_VIEWMETRICS             } from '../../../modules/local/neoedit/viewmetrics/main'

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
 * MULTISAMPLE_NEOEDIT: per-patient joint PhyloWGS fit -> per-tumor summ.json view ->
 * NeoantigenEditing per view -> one NEOEDIT_PAIR per (patient, later tumor, engine).
 *
 * Per-tumor steps that already ran upstream (GENERATE_MUTATED_PEPTIDES, NETMHCSTABANDPAN)
 * are untouched; this subworkflow only consumes their TSVs.
 *
 * take:
 *   ch_tumors_in     [ meta(id, patient, order, idx), maf, facets_hisens_cncf, hla ]  (MULTISAMPLE_INPUT.out.tumors)
 *   ch_patients      [ pmeta(id=patient, n_samples), [tumor metas sorted by order] ]  (MULTISAMPLE_INPUT.out.patients)
 *   ch_hla_string    [ meta(id=tumor), HLA string ]  (GENERATE_MUTATED_PEPTIDES.out.hla_string; the alleles netMHC ran with)
 *   ch_netmhc_mut    [ meta(id=tumor), netMHC MUT tsv ]
 *   ch_netmhc_wt     [ meta(id=tumor), netMHC WT tsv ]
 *   ch_gtf_and_cdna  value: [ gtf, cdna ]
 *   iedbfasta        file
 */
workflow MULTISAMPLE_NEOEDIT {

    take:
    ch_tumors_in
    ch_patients
    ch_hla_string
    ch_netmhc_mut
    ch_netmhc_wt
    ch_gtf_and_cdna
    iedbfasta

    main:

    ch_versions = channel.empty()

    //
    // Per patient, before anything else: all tumors must carry the same HLA alleles (as per-locus
    // multisets). A mismatch (possible contamination or sample mismatch) fails HLA_CHECK and
    // so the run, naming the patient; there is no fallback to the primary's HLA. Compared
    // on the GENERATEHLASTRING strings, i.e. exactly what netMHC was run with. ch_tumors
    // is released per patient only after its check passed, so no downstream work starts
    // for a patient with different HLA.
    //
    // A mismatch aborts the WHOLE RUN (HLA_CHECK exits 1 -> errorStrategy finish: in-flight
    // tasks complete, nothing new is submitted for any patient), not only that patient.
    ch_hla_grouped = ch_tumors_in
        .map { meta, _maf, _facets, hla -> [meta.id, meta, hla] }
        .join(ch_hla_string.map { meta, hla_str -> [meta.id, hla_str] })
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

    ch_tumors_gated = ch_tumors_in
        .map { meta, maf, facets, hla -> [meta.patient, meta, maf, facets, hla] }
        .combine(HLA_CHECK.out.ok.map { pmeta, _ok -> pmeta.id }, by: 0)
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
        .join(MAF_NORMALISE_CHROM.out.maf.map { meta, maf -> [meta.id, maf] })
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
        .join(PHYLOWGS_PARSECNVS.out.cnv.map { meta, cnv -> [meta.id, cnv] })
        .map { _id, meta, maf, cnv -> [meta, maf, cnv] }

    ch_joint_in = ch_maf_cnv
        .map { meta, maf, cnv -> [meta.patient, [meta.idx, meta.id, maf, cnv]] }
        .groupTuple()
        .join(ch_patients.map { pmeta, _metas -> [pmeta.id, pmeta] })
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
    // Per view: generate_input.py inputs = that tumor's maf/hla/netMHC TSVs, the view's
    // summ, the patient's shared muts/mutass (passed through unchanged, so every view of a
    // patient sees the same joint mutation assignments). A joint tree therefore carries
    // mutations private to another tumor, absent from this view's MAF and netMHC output
    // (spec risk 6): generate_input.py must tolerate that. The fixture exercises it
    // structurally (s2/s3 drop ~10% of s1's variants); the real check needs the container.
    //
    ch_input_assembled = PHYLOWGS_SELECTVIEW.out.summ
        .map { vmeta, view -> [vmeta.sample_id, vmeta, view] }
        .combine(ch_tumors.map { meta, maf, _facets, hla -> [meta.id, maf, hla] }, by: 0)
        .combine(ch_netmhc_mut.map { meta, tsv -> [meta.id, tsv] }, by: 0)
        .combine(ch_netmhc_wt.map { meta, tsv -> [meta.id, tsv] }, by: 0)
        .map { _sid, vmeta, view, maf, hla, mut_tsv, wt_tsv ->
            ["${vmeta.patient}::${vmeta.engine}".toString(), vmeta, view, maf, hla, mut_tsv, wt_tsv]
        }
        .combine(ch_joint.map { patient, engine, _summ, muts, mutass -> ["${patient}::${engine}".toString(), muts, mutass] }, by: 0)

    NEOANTIGENUTILS_NEOANTIGENINPUT(
        ch_input_assembled.map { _k, vmeta, _view, maf, hla, _mut, _wt, _muts, _mutass -> [vmeta, maf, [], hla] },
        ch_input_assembled.map { _k, vmeta, view, _maf, _hla, _mut, _wt, muts, mutass -> [vmeta, view, muts, mutass] },
        ch_input_assembled.map { _k, vmeta, _view, _maf, _hla, mut, wt, _muts, _mutass -> [vmeta, mut, wt] },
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
            [meta.patient, meta.later, meta.engine, primary_json.toString(), later_json.toString()].join('\t') + '\n'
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

    emit:
    annotated = ch_annotated                 // channel: [ val(vmeta), annotated json ]  (one per patient x tumor x engine)
    step4     = NEOEDIT_PAIR.out.step4       // channel: [ val(meta), step4.json ]
    step3     = NEOEDIT_PAIR.out.step3       // channel: [ val(meta), step3_clones.tsv ]
    tilde     = NEOEDIT_PAIR.out.annotated   // channel: [ val(meta), [ *.tilde.json ] ]
    step4_tsv = ch_step4_tsv                 // channel: neoedit_step4.tsv
    pairs_tsv = ch_pairs_tsv                 // channel: neoedit_pairs.tsv
    versions  = ch_versions                  // channel: [ versions.yml ]
}

// Joint per-patient outputs of one engine, keyed by patient and tagged with the engine:
// [ patient, engine, summ, muts, mutass ].
def tagJointOutputs(ch_summ, ch_muts, ch_mutass, engine) {
    return ch_summ
        .join(ch_muts)
        .join(ch_mutass)
        .map { pmeta, summ, muts, mutass -> [pmeta.id, engine, summ, muts, mutass] }
}
