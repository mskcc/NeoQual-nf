// TEST-ONLY wrapper: the unsplit netMHCpan path (upstream NETMHCPAN4 + FORMATNETMHCPAN, as in
// subworkflows/msk/netmhcstabandpan) and NETMHC_SCATTER on the same input, so one nf-test can
// compare the scattered TSV with the unsplit one.
include { NETMHC_SCATTER                                         } from '../main'
include { NETMHCPAN4 as NETMHCPAN4_UNSPLIT                       } from '../../../../modules/msk/netmhcpan4/main'
include { NEOANTIGENUTILS_FORMATNETMHCPAN as FORMATNETMHCPAN_UNSPLIT } from '../../../../modules/msk/neoantigenutils/formatnetmhcpan/main'

workflow SCATTER_VS_UNSPLIT {

    take:
    ch_netmhc_input   // [ meta, fasta, sv_fasta (0..*), hla_string, 'MUT'|'WT' ]

    main:
    NETMHCPAN4_UNSPLIT( ch_netmhc_input )
    FORMATNETMHCPAN_UNSPLIT( NETMHCPAN4_UNSPLIT.out.netmhcpanoutput )
    NETMHC_SCATTER( ch_netmhc_input )

    emit:
    unsplit  = FORMATNETMHCPAN_UNSPLIT.out.netMHCpanreformatted
    scatter  = NETMHC_SCATTER.out.tsv
    manifest = NETMHC_SCATTER.out.manifest
}
