include { PHYLOWGS_CREATEINPUTMULTI } from '../../../modules/local/phylowgs/createinputmulti/main'
include { PHYLOWGS_MULTIEVOLVE     } from '../../../modules/msk/phylowgs/multievolve/main'
include { PHYLOWGS_WRITERESULTS    } from '../../../modules/msk/phylowgs/writeresults/main'
include { PHYLOWGS_MULTIEVOLVEGO   } from '../../../modules/local/phylowgs/multievolvego/main'
include { PHYLOWGS_WRITERESULTSGO  } from '../../../modules/local/phylowgs/writeresultsgo/main'

/*
 * PHYLOWGS_JOINT: sibling of subworkflows/msk/phylowgs (left untouched, so the
 * single-sample path is unchanged). One joint PhyloWGS fit per patient over S
 * tumors: CREATEINPUTMULTI builds the S-column ssm/cnv input, then the same
 * MULTIEVOLVE(GO) / WRITERESULTS(GO) modules run with meta = patient.
 *
 * take: ch_joint_in  [ pmeta(id=patient, n_samples), [sample_ids], [mafs], [cnvs] ]
 *                    the three lists MUST already be rank-sorted and parallel
 *                    (see the interface contract in createinputmulti/main.nf)
 */
workflow PHYLOWGS_JOINT {

    take:
    ch_joint_in

    main:

    ch_versions = channel.empty()

    PHYLOWGS_CREATEINPUTMULTI(ch_joint_in)
    ch_versions = ch_versions.mix(PHYLOWGS_CREATEINPUTMULTI.out.versions)

    // params.phylowgs_engine: 'python' (default) | 'go' | 'both' (same contract as PHYLOWGS)
    def run_python = params.phylowgs_engine in ['python', 'both']
    def run_go     = params.phylowgs_engine in ['go', 'both']

    ch_summ      = channel.empty()
    ch_muts      = channel.empty()
    ch_mutass    = channel.empty()
    ch_go_summ   = channel.empty()
    ch_go_muts   = channel.empty()
    ch_go_mutass = channel.empty()

    if (run_python) {
        PHYLOWGS_MULTIEVOLVE(PHYLOWGS_CREATEINPUTMULTI.out.phylowgsinput)
        ch_versions = ch_versions.mix(PHYLOWGS_MULTIEVOLVE.out.versions)

        PHYLOWGS_WRITERESULTS(PHYLOWGS_MULTIEVOLVE.out.trees)
        ch_versions = ch_versions.mix(PHYLOWGS_WRITERESULTS.out.versions)

        ch_summ   = PHYLOWGS_WRITERESULTS.out.summ
        ch_muts   = PHYLOWGS_WRITERESULTS.out.muts
        ch_mutass = PHYLOWGS_WRITERESULTS.out.mutass
    }

    if (run_go) {
        PHYLOWGS_MULTIEVOLVEGO(PHYLOWGS_CREATEINPUTMULTI.out.phylowgsinput)
        ch_versions = ch_versions.mix(PHYLOWGS_MULTIEVOLVEGO.out.versions)

        PHYLOWGS_WRITERESULTSGO(PHYLOWGS_MULTIEVOLVEGO.out.trees)
        ch_versions = ch_versions.mix(PHYLOWGS_WRITERESULTSGO.out.versions)

        ch_go_summ   = PHYLOWGS_WRITERESULTSGO.out.summ
        ch_go_muts   = PHYLOWGS_WRITERESULTSGO.out.muts
        ch_go_mutass = PHYLOWGS_WRITERESULTSGO.out.mutass
    }

    emit:
    summ      = ch_summ                               // channel: [ val(pmeta), summ ]      (python; empty unless engine includes python)
    muts      = ch_muts                               // channel: [ val(pmeta), muts ]
    mutass    = ch_mutass                             // channel: [ val(pmeta), mutass ]
    go_summ   = ch_go_summ                            // channel: [ val(pmeta), summ ]      (empty unless engine includes go)
    go_muts   = ch_go_muts                            // channel: [ val(pmeta), muts ]
    go_mutass = ch_go_mutass                          // channel: [ val(pmeta), mutass ]
    order     = PHYLOWGS_CREATEINPUTMULTI.out.order   // channel: [ val(pmeta), sample_order.tsv ]
    imputed   = PHYLOWGS_CREATEINPUTMULTI.out.imputed // channel: [ val(pmeta), val(count) ]
    versions  = ch_versions                           // channel: [ versions.yml ]
}
