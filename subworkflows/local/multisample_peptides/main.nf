//
// MULTISAMPLE_PEPTIDES: the peptide / netMHCpan stage of patient-level (multisample) mode,
// run ONCE PER PATIENT on that patient's union MAF instead of once per tumor.
//
// Why per patient (spec 5.2, union-maf-followup U3/U4): every view of a patient shares the
// joint trees and so the union of the tumors' SSMs; feeding a view its own tumor's netMHC
// output would drop the mutations private to the other tumors from that view's neoantigens.
// One peptide/netMHC run on the union MAF gives every view identical neoantigen content, and
// costs one netMHC run per patient instead of one per tumor.
//
// Order of the chain (every step keyed on the patient, meta.id = the patient key):
//   GENERATE_MUTATED_PEPTIDES (GENERATEMUTFASTA on the UNION MAF, bare chromosomes from N2b)
//     -> PEPTIDE_RENAME_IDS per side (MUT, WT) with that same union MAF: collision-safe ids
//        (V<idx36>_<M|W>); a non-empty collision report FAILS the run (John, 2026-12-16)
//     -> netMHCpan (+netMHCstabpan) on the RENAMED FASTAs, or the NETMHC_SCATTER subworkflow
//        when params.netmhc_scatter / params.netmhc_dedupe ask for it
//     -> NEOANTIGENUTILS_FORMATNETMHCPAN (inside NETMHCSTABANDPAN / NETMHC_SCATTER)
//     -> PEPTIDE_RESTORE_IDS per TSV: the legacy ids generate_input.py joins on come back.
//
// HLA: the caller passes the PRIMARY tumor's HLA string and file, released only after
// HLA_CHECK passed, so netMHC can never start for a patient whose tumors disagree (U5).
//
// neoSV: patient-level mode passes no bedpe, so GENERATE_MUTATED_PEPTIDES emits empty SV
// FASTAs. A non-empty one would be concatenated into the same netMHCpan run by NETMHCPAN4
// (`cat fasta sv_fasta`) and its ids are NOT in the rename sidecar, so PEPTIDE_RESTORE_IDS
// would fail on them: checkNoSvFasta() fails the run early with that explanation instead
// (the simplest safe option of the N1 amendment).
//
// take:
//   ch_union  [ pmeta(id = patient key), union_maf, primary_hla_file, val(primary_hla_string) ]
//   ref_fasta / gff3 / gtf / cdna  value channels (as GENERATE_MUTATED_PEPTIDES takes them)
//
// emit:
//   mut_tsv / wt_tsv  [ pmeta + netMHC meta flags, formatted netMHCpan TSV with legacy ids ]
//   sidecar           [ pmeta + peptide_side, peptide_ids.tsv ]  (published)
//   restored          every PEPTIDE_RESTORE_IDS output (pan AND stab; the stab TSVs are published
//                     leaves nothing else reads, so MULTISAMPLE_NEOEDIT's run-exit gate waits on them)
//

include { GENERATE_MUTATED_PEPTIDES } from '../../msk/generate_mutated_peptides/main'
include { NETMHCSTABANDPAN          } from '../../msk/netmhcstabandpan/main'
include { NETMHC_SCATTER            } from '../netmhc_scatter/main'
include { PEPTIDE_RENAME_IDS        } from '../../../modules/local/netmhc/renameids/main'
include { PEPTIDE_RESTORE_IDS       } from '../../../modules/local/netmhc/restoreids/main'

workflow MULTISAMPLE_PEPTIDES {

    take:
    ch_union
    ref_fasta
    gff3
    gtf
    cdna

    main:

    ch_versions = channel.empty()

    // One peptide step per patient, on the union MAF. No bedpe in patient-level mode.
    GENERATE_MUTATED_PEPTIDES(
        ch_union.map { pmeta, maf, hla, _hla_str -> [pmeta, maf, hla, null] },
        ref_fasta,
        gff3,
        gtf,
        cdna
    )
    ch_versions = ch_versions.mix(GENERATE_MUTATED_PEPTIDES.out.versions)

    // Fail early (never silently) if an SV FASTA ever reaches this path. The check sits ON the
    // channel netMHC consumes (not on a dangling one), so it cannot be optimised away: it
    // yields the empty SV placeholder pair NETMHCSTABANDPAN's inner join expects.
    ch_sv = GENERATE_MUTATED_PEPTIDES.out.sv_mut_fasta
        .join(GENERATE_MUTATED_PEPTIDES.out.sv_wt_fasta, failOnMismatch: true, failOnDuplicate: true)
        .map { pmeta, sv_mut, sv_wt ->
            checkNoSvFasta(pmeta.id, [sv_mut, sv_wt])
            [pmeta.id, []]
        }

    //
    // Collision-safe ids, one rename per (patient, side). The MAF is the same union MAF
    // generateMutFasta read: the legacy FASTA header cannot reveal a collision on its own.
    //
    ch_union_maf = ch_union.map { pmeta, maf, _hla, _hla_str -> [pmeta.id, maf] }

    ch_rename_in = GENERATE_MUTATED_PEPTIDES.out.mut_fasta.map { pmeta, fa -> [pmeta.id, pmeta, 'MUT', fa] }
        .mix(GENERATE_MUTATED_PEPTIDES.out.wt_fasta.map { pmeta, fa -> [pmeta.id, pmeta, 'WT', fa] })
        .combine(ch_union_maf, by: 0)
        .map { _id, pmeta, side, fa, maf -> [pmeta + [peptide_side: side], fa, maf] }

    PEPTIDE_RENAME_IDS(ch_rename_in)
    ch_versions = ch_versions.mix(PEPTIDE_RENAME_IDS.out.versions.first())

    // Back to NETMHCPAN4's input shape: one record per patient carrying both renamed FASTAs.
    ch_renamed = PEPTIDE_RENAME_IDS.out.fasta
        .filter { meta, _fa -> meta.peptide_side == 'MUT' }
        .map { meta, fa -> [meta.id, meta - [peptide_side: 'MUT'], fa] }
        .join(PEPTIDE_RENAME_IDS.out.fasta
                  .filter { meta, _fa -> meta.peptide_side == 'WT' }
                  .map { meta, fa -> [meta.id, fa] },
              failOnMismatch: true, failOnDuplicate: true)
        .map { _id, pmeta, mut_fa, wt_fa -> [pmeta, mut_fa, wt_fa] }

    ch_fasta_and_hla = ch_renamed
        .map { pmeta, mut_fa, wt_fa -> [pmeta.id, pmeta, mut_fa, wt_fa] }
        .join(ch_union.map { pmeta, _maf, _hla, hla_str -> [pmeta.id, hla_str] },
              failOnMismatch: true, failOnDuplicate: true)
        .join(ch_sv, failOnMismatch: true, failOnDuplicate: true)
        .map { _id, pmeta, mut_fa, wt_fa, hla_str, _no_sv -> [pmeta, mut_fa, wt_fa, hla_str] }

    // Empty SV placeholders, in NETMHCSTABANDPAN's input shape.
    ch_sv_pairs = ch_fasta_and_hla.map { pmeta, _mut_fa, _wt_fa, _hla -> [pmeta, [], []] }

    if (params.netmhc_scatter || params.netmhc_dedupe != 'off') {
        // Scatter / dedupe route (subworkflows/local/netmhc_scatter): netMHCpan only.
        if (params.netmhc3) {
            log.warn "netmhc3 is ignored on the scatter/dedupe route: it always runs NETMHCPAN4 (netMHCpan 4 output format). Set --netmhc3 false to silence this warning."
        }
        // netMHCstabpan is NOT run on this route; generate_input.py consumes the netMHCpan
        // TSVs only (the stab TSVs are published artifacts, nothing reads them).
        ch_scatter_in = ch_fasta_and_hla
            .flatMap { pmeta, mut_fa, wt_fa, hla_str ->
                [[pmeta, mut_fa, [], hla_str, 'MUT'], [pmeta, wt_fa, [], hla_str, 'WT']]
            }
        NETMHC_SCATTER(ch_scatter_in)
        ch_versions = ch_versions.mix(NETMHC_SCATTER.out.versions)
        ch_netmhc_tsv = NETMHC_SCATTER.out.tsv
    }
    else {
        NETMHCSTABANDPAN(ch_fasta_and_hla, ch_sv_pairs)
        ch_versions = ch_versions.mix(NETMHCSTABANDPAN.out.versions)
        ch_netmhc_tsv = NETMHCSTABANDPAN.out.tsv
    }

    //
    // Restore the legacy ids in EVERY formatted TSV (netMHCpan and netMHCstabpan, MUT and WT):
    // a published TSV with V<idx36> ids could not be read against the MAF. The sidecar is
    // chosen by side, which is exactly the side the FASTA was renamed on.
    //
    ch_sidecar = PEPTIDE_RENAME_IDS.out.sidecar
        .map { meta, sidecar -> ["${meta.id}::${meta.peptide_side}".toString(), sidecar] }

    ch_restore_in = ch_netmhc_tsv
        .map { meta, tsv -> ["${meta.id}::${meta.typeMut ? 'MUT' : 'WT'}".toString(), meta, tsv] }
        .combine(ch_sidecar, by: 0)
        .map { _k, meta, tsv, sidecar -> [meta, tsv, sidecar] }

    PEPTIDE_RESTORE_IDS(ch_restore_in)
    ch_versions = ch_versions.mix(PEPTIDE_RESTORE_IDS.out.versions.first())

    ch_pan_tsv = PEPTIDE_RESTORE_IDS.out.tsv.filter { meta, _tsv -> !meta.fromStab }

    emit:
    mut_tsv  = ch_pan_tsv.filter { meta, _tsv -> meta.typeMut }   // channel: [ val(meta), tsv ]
    wt_tsv   = ch_pan_tsv.filter { meta, _tsv -> !meta.typeMut }  // channel: [ val(meta), tsv ]
    sidecar  = PEPTIDE_RENAME_IDS.out.sidecar                     // channel: [ val(meta), peptide_ids.tsv ]
    restored = PEPTIDE_RESTORE_IDS.out.tsv                        // channel: [ val(meta), tsv ]  every restored TSV, netMHCstabpan included (published leaves)
    versions = ch_versions                                        // channel: [ versions.yml ]
}

// Patient-level mode never passes a bedpe, so every SV FASTA here must be empty. A non-empty
// one is a wiring error: NETMHCPAN4 would concatenate it into the renamed run and
// PEPTIDE_RESTORE_IDS would then fail on ids that are not in the sidecar. Fail here, with the
// reason, rather than there. Returns the (empty) list so it can be used in a map.
def checkNoSvFasta(patient, sv) {
    def files = (sv instanceof List ? sv : [sv]).findAll { it }
    if (files) {
        error "MULTISAMPLE_PEPTIDES (${patient}): structural-variant FASTAs are not supported in " +
              "patient-level mode (collision-safe peptide ids cover the union MAF only, so netMHC " +
              "rows for SV peptides could not be mapped back): ${files.collect { it.toString().tokenize('/')[-1] }}"
    }
    return files
}
