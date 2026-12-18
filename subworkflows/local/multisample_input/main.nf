/*
 * MULTISAMPLE_INPUT: group per-tumor samplesheet rows by patient, assign idx
 * (0-based rank of `order` within patient) and reject invalid patients with a
 * logged count (never a silent drop).
 *
 * take:  ch_rows  [ meta(id, patient, order), maf, facets, hla, bam, bai ]
 * emit:  tumors   [ meta(id, patient, order, idx), maf, facets, hla, bam, bai ]
 *        patients [ [id: patient, n_samples: S], [tumor metas sorted by order] ]
 *        rejected value channel: one summary string, also logged:
 *                 "multisample: rejected N patients (reason=count ...)"
 * Reasons: single_tumor, duplicate_order (any repeated order), no_primary (min(order) != 1).
 */
workflow MULTISAMPLE_INPUT {

    take:
    ch_rows // channel: [ meta(id, patient, order), maf, facets, hla, bam, bai ]

    main:

    ch_checked = ch_rows
        .map { row ->
            // never index past a short row: a missing bam/bai would become null and only fail
            // (or not) at the GBCMS stage
            if (row.size() != 6 || row.any { it == null }) {
                error "MULTISAMPLE_INPUT: row ${row[0]?.id} has ${row.size()} element(s) (${row.count { it == null }} null), expected 6 non-null [meta, maf, facets, hla, bam, bai]"
            }
            // the index must be named for ITS bam (<bam>.bai or <stem>.bai), as GBCMS looks it up
            def bam = row[4].getName()
            def bai = row[5].getName()
            if (!(bai == "${bam}.bai" || (bam.endsWith('.bam') && bai == bam[0..-5] + '.bai'))) {
                error "MULTISAMPLE_INPUT: row ${row[0].id}: index ${bai} is not named for its BAM ${bam} (expected ${bam}.bai or ${bam.endsWith('.bam') ? bam[0..-5] : bam}.bai)"
            }
            [row[0].patient, row]
        }
        .groupTuple()
        .map { patient, rows ->
            def orders = rows.collect { it[0].order as int }
            def reason = null
            if (rows.size() < 2) {
                reason = 'single_tumor'
            } else if (orders.toSet().size() != orders.size()) {
                reason = 'duplicate_order'
            } else if (orders.min() != 1) {
                // gaps (e.g. 1,3) are accepted: idx is the rank, not the raw order
                reason = 'no_primary'
            }
            [patient, rows, reason]
        }

    // Log rejected patients as a count per reason (emits once, also when zero). Rejecting
    // every patient (or an empty samplesheet) is an error, not a silent empty run.
    rejected = ch_checked
        // NB: a map closure returning null emits NOTHING in Nextflow, so accepted patients
        // (reason == null) must be mapped to an explicit token to be counted at all.
        .map { _patient, _rows, reason -> reason ?: 'accepted' }
        .toList()
        .map { all_reasons ->
            def reasons = all_reasons.findAll { it != 'accepted' }
            def counts = reasons.countBy { it }
            def detail = counts.collect { k, v -> "${k}=${v}" }.sort().join(' ')
            def msg = "multisample: rejected ${reasons.size()} patients (reason=count ${detail})"
            log.info msg
            if (reasons.size() == all_reasons.size()) {
                error "multisample: no patient passed validation (${all_reasons.size()} patients checked). ${msg}"
            }
            msg
        }

    ch_valid = ch_checked.filter { it[2] == null }.map { patient, rows, _reason ->
        def sorted = rows.sort(false) { it[0].order as int }
        def metas  = sorted.withIndex().collect { row, i ->
            [id: row[0].id, patient: patient, order: row[0].order as int, idx: i]
        }
        [patient, sorted, metas]
    }

    tumors = ch_valid.flatMap { _patient, sorted, metas ->
        sorted.indexed().collect { i, row -> [metas[i], row[1], row[2], row[3], row[4], row[5]] }
    }

    patients = ch_valid.map { patient, _sorted, metas ->
        [[id: patient, n_samples: metas.size()], metas]
    }

    emit:
    tumors
    patients
    rejected // value: summary message string
}
