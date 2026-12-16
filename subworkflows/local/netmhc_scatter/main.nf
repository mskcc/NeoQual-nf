//
// NETMHC_SCATTER: netMHCpan 4.1 as a scatter over peptide-FASTA chunks, gathered back into the
// unsplit run's formatted TSV (same file name, same row order, same output meta).
//
// Shape (docs/superpowers/notes/2026-12-16-netmhc-id-encoding.md section 4):
//   SPLIT_PEPTIDES (chunks by enumerated 9/10-mer count, params.netmhc_chunk_size, never splitting
//   a record) -> the UNMODIFIED upstream NETMHCPAN4 once per chunk (same -a/-l/-BA/-s flags as the
//   unsplit run) -> the UNMODIFIED upstream NEOANTIGENUTILS_FORMATNETMHCPAN per chunk ->
//   MERGE_NETMHC_TSV (allele order, then chunk index parsed from the file name, then the chunk's
//   own rows; manifest completeness and closed-form row counts asserted). netMHCpan scores are a
//   pure function of (peptide, allele), so this reproduces the unsplit TSV row for row.
//
// Input: exactly NETMHCPAN4's input tuple, [ meta, fasta, sv_fasta (0..*), hla_string, 'MUT'|'WT' ].
// The FASTA and the SV FASTA are chunked as one stream in that order (NETMHCPAN4 runs
// `cat fasta sv_fasta`), so each chunk's NETMHCPAN4 call gets an empty sv_fasta.
// Output `tsv`: [ meta + NETMHCPAN4's typeMut/fromStab/fromPan, <id>_netmhcpan.output.<TYPE>.tsv ],
// i.e. what NEOANTIGENUTILS_FORMATNETMHCPAN emits for the netMHCpan branch of the unsplit run.
//
// NOT WIRED in this task (N5 does it). Intended call in workflows/neoqual-nf.nf, netMHCpan branch
// only (netMHCstabpan and netMHC3 stay on the existing NETMHCSTABANDPAN path):
//
//     if (params.netmhc_scatter) {
//         NETMHC_SCATTER( ch_netmhcpan_input )          // same tuples NETMHCPAN4 would get
//         ch_pan_tsv = NETMHC_SCATTER.out.tsv           // replaces the fromPan TSVs
//     }
//
// With params.netmhc_scatter = false (default) nothing includes this subworkflow. Multi-transcript
// inputs (*.altMUT.fa, *transcript_map.tsv) are refused by the merge. Test-only fake netMHCpan:
// tests/config/netmhc_scatter_fake.config (never in production config).
//

include { SPLIT_PEPTIDES                  } from '../../../modules/local/netmhc/splitpeptides/main'
include { NETMHCPAN4                      } from '../../../modules/msk/netmhcpan4/main'
include { NEOANTIGENUTILS_FORMATNETMHCPAN } from '../../../modules/msk/neoantigenutils/formatnetmhcpan/main'
include { MERGE_NETMHC_TSV                } from '../../../modules/local/netmhc/mergetsv/main'

workflow NETMHC_SCATTER {

    take:
    ch_netmhc_input   // channel: [ val(meta), fasta, sv_fasta (0..*), val(hla_string), val('MUT'|'WT') ]

    main:
    ch_versions = channel.empty()

    // One split per (meta, type); the original meta rides along in scatter_parent.
    ch_split_in = ch_netmhc_input.map { meta, fasta, sv_fasta, hla, type ->
        def files = ([fasta] + [sv_fasta]).flatten().findAll { it }
        [ [ id: "${meta.id}.${type}", scatter_parent: meta, scatter_type: type, scatter_hla: hla ], files ]
    }
    SPLIT_PEPTIDES( ch_split_in )
    ch_versions = ch_versions.mix(SPLIT_PEPTIDES.out.versions.first())

    // One NETMHCPAN4 task per chunk; meta.id carries the chunk index into every file name.
    ch_chunks = SPLIT_PEPTIDES.out.chunks.flatMap { smeta, chunks ->
        def chunk_list = (chunks instanceof List ? chunks : [chunks]).sort { it.name }
        chunk_list.collect { chunk ->
            def idx = (chunk.name =~ /\.chunk_(\d+)\.fa$/)[0][1]
            def parent = smeta.scatter_parent
            def cmeta = parent + [ id: "${parent.id}.chunk_${idx}", scatter_parent: parent,
                                   scatter_type: smeta.scatter_type, scatter_n: chunk_list.size() ]
            [ cmeta, chunk, [], smeta.scatter_hla, smeta.scatter_type ]
        }
    }
    NETMHCPAN4( ch_chunks )
    ch_versions = ch_versions.mix(NETMHCPAN4.out.versions.first())

    NEOANTIGENUTILS_FORMATNETMHCPAN( NETMHCPAN4.out.netmhcpanoutput )
    ch_versions = ch_versions.mix(NEOANTIGENUTILS_FORMATNETMHCPAN.out.versions.first())

    // Gather: groupTuple emits as soon as all scatter_n chunks of a (meta, type) arrived, in
    // ARRIVAL order; MERGE_NETMHC_TSV re-orders by the chunk index in each file name.
    ch_gathered = NEOANTIGENUTILS_FORMATNETMHCPAN.out.netMHCpanreformatted
        .map { m, tsv -> [ groupKey([ m.scatter_parent, m.scatter_type ], m.scatter_n), m, tsv ] }
        .groupTuple()
        .map { key, metas, tsvs ->
            def m = metas[0]
            def out_meta = m.findAll { k, v -> !k.toString().startsWith('scatter_') } + [ id: m.scatter_parent.id ]
            [ [ m.scatter_parent, m.scatter_type ], out_meta, tsvs ]
        }
    ch_manifest = SPLIT_PEPTIDES.out.manifest
        .map { smeta, manifest -> [ [ smeta.scatter_parent, smeta.scatter_type ], manifest ] }

    ch_merge_in = ch_gathered
        .join(ch_manifest, failOnMismatch: true, failOnDuplicate: true)
        .map { key, out_meta, tsvs, manifest -> [ out_meta, tsvs, manifest ] }
    MERGE_NETMHC_TSV( ch_merge_in )
    ch_versions = ch_versions.mix(MERGE_NETMHC_TSV.out.versions.first())

    emit:
    tsv      = MERGE_NETMHC_TSV.out.tsv          // channel: [ val(meta), path(<id>_netmhcpan.output.<TYPE>.tsv) ]
    manifest = SPLIT_PEPTIDES.out.manifest       // channel: [ val(split meta), path(chunk_manifest.tsv) ]
    versions = ch_versions                       // channel: [ path(versions.yml) ]
}
