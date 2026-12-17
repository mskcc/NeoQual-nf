//
// NETMHC_SCATTER: netMHCpan 4.1 as a scatter over peptide chunks, gathered back into the unsplit
// run's formatted TSV (same file name, same output meta).
//
// Two routes, chosen per (sample, MUT|WT) side:
//
// 1. PLAIN (always, and the only route when params.netmhc_dedupe = 'off'). It honours
//    params.netmhc_scatter (ruling 2026-12-16): with netmhc_scatter = false the side runs as ONE
//    unchunked NETMHCPAN4 + FORMATNETMHCPAN call, exactly the legacy unsplit path (this happens
//    when the caller enters the subworkflow only because netmhc_dedupe is on). With
//    netmhc_scatter = true, shape from docs/superpowers/notes/2026-12-16-netmhc-id-encoding.md §4:
//      SPLIT_PEPTIDES (chunks by enumerated 9/10-mer count, params.netmhc_chunk_size, never
//      splitting a record) -> the UNMODIFIED upstream NETMHCPAN4 per chunk (same -a/-l/-BA/-s flags
//      as the unsplit run) -> the UNMODIFIED upstream NEOANTIGENUTILS_FORMATNETMHCPAN per chunk ->
//      MERGE_NETMHC_TSV (allele order, then chunk index parsed from the file name, then the chunk's
//      own rows). netMHCpan scores are a pure function of (peptide, allele), so this reproduces the
//      unsplit TSV ROW FOR ROW (measured byte-identical, evidence note E1/E2).
//
// 2. DEDUPE (params.netmhc_dedupe = 'wt' for the WT side, 'all' for both), section 5:
//      PEPTIDE_DEDUPE (unique 9/10-mers + expansion table) -> SPLIT_PEPLIST (line-count chunks,
//      same params.netmhc_chunk_size, applied whether or not netmhc_scatter is set) -> NETMHCPANPEP per chunk (local mirror of NETMHCPAN4 in
//      peptide-list mode, `-p -inptype 1`, all alleles in one -a) -> FORMATNETMHCPAN per chunk ->
//      MERGE_NETMHC_TSV -> PEPTIDE_EXPAND (restores `pos` and `Identity`, canonical row order,
//      closed-form row count against the HLA string's allele count).
//      Equivalence here is by VALUES, not bytes: netMHCpan sorts a block by the full-precision
//      score and prints 7 decimals, so rows inside a printed-score tie group cannot be put back in
//      the binary's order (26 % of rows on the note's fixture). Measured on the real binary: the row
//      SET and every value column are identical, and the WT affinity generate_input keeps
//      (WTdict first row) is unchanged. That is why dedupe is OPT-IN.
//
// Route choice per side (bin/dedupe_peptides.py::dedupe_applies, pinned by
// modules/local/netmhc/dedupe/meta.yml's table and its python test):
//
//   | netmhc_dedupe | MUT  | WT     |
//   | off           | plain| plain  |
//   | wt            | plain| dedupe |
//   | all           | dedupe| dedupe|
//
// ... with ONE override: a side whose neoSV FASTA is non-empty stays on the PLAIN route whatever
// the mode says. NETMHCPAN4 runs `cat inputFasta inputSVFasta` as one run, so the SV records would
// otherwise be deduped into the same peptide list; the dedupe route has only been validated against
// the main peptide FASTA (and SV records never come from generateMutFasta's rename), so SV runs
// keep the verbatim route. The choice is logged, never silent.
//
// Input: exactly NETMHCPAN4's input tuple, [ meta, fasta, sv_fasta (0..*), hla_string, 'MUT'|'WT' ].
// On the plain route the FASTA and the SV FASTA are chunked as one stream in that order, so each
// chunk's NETMHCPAN4 call gets an empty sv_fasta.
// Output `tsv`: [ meta + NETMHCPAN4's typeMut/fromStab/fromPan, <id>_netmhcpan.output.<TYPE>.tsv ],
// i.e. what NEOANTIGENUTILS_FORMATNETMHCPAN emits for the netMHCpan branch of the unsplit run, on
// BOTH routes - so the caller can treat this subworkflow as a black box.
//
// NOT WIRED here (N5 does it). Intended call in workflows/neoqual-nf.nf, netMHCpan branch only
// (netMHCstabpan and netMHC3 stay on the existing NETMHCSTABANDPAN path; peptide-list mode has been
// measured for netMHCpan-4 ONLY):
//
//     if (params.netmhc_scatter || params.netmhc_dedupe != 'off') {
//         NETMHC_SCATTER( ch_netmhcpan_input )          // same tuples NETMHCPAN4 would get
//         ch_pan_tsv = NETMHC_SCATTER.out.tsv           // replaces the fromPan TSVs
//     }
//
// With params.netmhc_scatter = false AND params.netmhc_dedupe = 'off' nothing includes this
// subworkflow. Multi-transcript inputs (*.altMUT.fa, *transcript_map.tsv) are refused by the merge.
// Test-only fake netMHCpan: tests/config/netmhc_scatter_fake.config (never in production config).
//

include { SPLIT_PEPTIDES                                              } from '../../../modules/local/netmhc/splitpeptides/main'
include { NETMHCPAN4                                                  } from '../../../modules/msk/netmhcpan4/main'
include { NEOANTIGENUTILS_FORMATNETMHCPAN                             } from '../../../modules/msk/neoantigenutils/formatnetmhcpan/main'
include { MERGE_NETMHC_TSV                                            } from '../../../modules/local/netmhc/mergetsv/main'
include { PEPTIDE_DEDUPE                                              } from '../../../modules/local/netmhc/dedupe/main'
include { SPLIT_PEPLIST                                               } from '../../../modules/local/netmhc/splitpeplist/main'
include { NETMHCPANPEP                                                } from '../../../modules/local/netmhc/netmhcpanpep/main'
include { NEOANTIGENUTILS_FORMATNETMHCPAN as FORMATNETMHCPAN_PEP      } from '../../../modules/msk/neoantigenutils/formatnetmhcpan/main'
include { MERGE_NETMHC_TSV as MERGE_NETMHC_TSV_PEP                    } from '../../../modules/local/netmhc/mergetsv/main'
include { PEPTIDE_EXPAND                                              } from '../../../modules/local/netmhc/expand/main'

// The off|wt|all policy of bin/dedupe_peptides.py::dedupe_applies, in Groovy.
def dedupeApplies(mode, type) {
    def m = (mode ?: 'off').toString().toLowerCase()
    if (!(m in ['off', 'wt', 'all'])) {
        error "netmhc_dedupe must be one of off|wt|all, got '${mode}'"
    }
    if (m == 'off') { return false }
    def t = type.toString()
    if (!(t in ['MUT', 'WT'])) {
        error "NETMHC_SCATTER: netmhc_dedupe='${m}' needs the input type to be MUT or WT, got '${type}'"
    }
    return m == 'all' || (m == 'wt' && t == 'WT')
}

// Gather per-chunk formatted TSVs of one (parent meta, side) and join the split's manifest.
def mergeInputs(ch_formatted, ch_manifest) {
    def gathered = ch_formatted
        .map { m, tsv -> [ groupKey([ m.scatter_parent, m.scatter_type ], m.scatter_n), m, tsv ] }
        .groupTuple()
        .map { key, metas, tsvs ->
            def m = metas[0]
            def out_meta = m.findAll { k, v -> !k.toString().startsWith('scatter_') } + [ id: m.scatter_parent.id ]
            [ [ m.scatter_parent, m.scatter_type ], out_meta, tsvs ]
        }
    def manifests = ch_manifest.map { smeta, manifest -> [ [ smeta.scatter_parent, smeta.scatter_type ], manifest ] }
    return gathered
        .join(manifests, failOnMismatch: true, failOnDuplicate: true)
        .map { key, out_meta, tsvs, manifest -> [ out_meta, tsvs, manifest ] }
}

workflow NETMHC_SCATTER {

    take:
    ch_netmhc_input   // channel: [ val(meta), fasta, sv_fasta (0..*), val(hla_string), val('MUT'|'WT') ]

    main:
    ch_versions = channel.empty()
    def dedupe_mode = (params.netmhc_dedupe ?: 'off').toString().toLowerCase()

    // Route choice. A non-empty neoSV FASTA always keeps the side on the plain route.
    ch_routed = ch_netmhc_input.branch { meta, fasta, sv_fasta, hla, type ->
        def has_sv = ![sv_fasta].flatten().findAll { it }.isEmpty()
        dedupe: dedupeApplies(dedupe_mode, type) && !has_sv
        plain:  true
    }
    ch_netmhc_input.subscribe { tup ->
        def (meta, fasta, sv_fasta, hla, type) = tup
        def has_sv = ![sv_fasta].flatten().findAll { it }.isEmpty()
        if (dedupeApplies(dedupe_mode, type) && has_sv) {
            log.warn "NETMHC_SCATTER (${meta.id} ${type}): netmhc_dedupe='${dedupe_mode}' covers " +
                     "this side, but its neoSV FASTA is not empty, so it stays on the plain " +
                     "(verbatim) netMHCpan route."
        }
    }

    // ---------------------------------------------------------------- plain (FASTA) route
    // netmhc_scatter = false: the side goes to NETMHCPAN4 as-is (no SPLIT, no MERGE).
    def scatter_on = params.netmhc_scatter.toString().toBoolean()
    ch_plain = ch_routed.plain.branch { meta, fasta, sv_fasta, hla, type ->
        chunked: scatter_on
        whole:   true
    }
    ch_split_in = ch_plain.chunked.map { meta, fasta, sv_fasta, hla, type ->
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
    NETMHCPAN4( ch_chunks.mix(ch_plain.whole) )
    ch_versions = ch_versions.mix(NETMHCPAN4.out.versions.first())

    NEOANTIGENUTILS_FORMATNETMHCPAN( NETMHCPAN4.out.netmhcpanoutput )
    ch_versions = ch_versions.mix(NEOANTIGENUTILS_FORMATNETMHCPAN.out.versions.first())

    // Gather: groupTuple emits as soon as all scatter_n chunks of a (meta, type) arrived, in
    // ARRIVAL order; MERGE_NETMHC_TSV re-orders by the chunk index in each file name.
    // Chunk outputs carry scatter_* keys in their meta; whole-side outputs do not and are final.
    ch_plain_fmt = NEOANTIGENUTILS_FORMATNETMHCPAN.out.netMHCpanreformatted.branch { m, tsv ->
        chunked: m.containsKey('scatter_parent')
        whole:   true
    }
    MERGE_NETMHC_TSV( mergeInputs(ch_plain_fmt.chunked, SPLIT_PEPTIDES.out.manifest) )
    ch_versions = ch_versions.mix(MERGE_NETMHC_TSV.out.versions.first())

    // ---------------------------------------------------------------- dedupe (peptide-list) route
    ch_dedupe_in = ch_routed.dedupe.map { meta, fasta, sv_fasta, hla, type ->
        [ [ id: "${meta.id}.${type}", scatter_parent: meta, scatter_type: type, scatter_hla: hla ],
          fasta, [] ]
    }
    PEPTIDE_DEDUPE( ch_dedupe_in )
    ch_versions = ch_versions.mix(PEPTIDE_DEDUPE.out.versions.first())

    SPLIT_PEPLIST( PEPTIDE_DEDUPE.out.pep.map { smeta, pep -> [ smeta, pep, params.netmhc_chunk_size ] } )
    ch_versions = ch_versions.mix(SPLIT_PEPLIST.out.versions.first())

    ch_pep_chunks = SPLIT_PEPLIST.out.chunks.flatMap { smeta, chunks ->
        def chunk_list = (chunks instanceof List ? chunks : [chunks]).sort { it.name }
        chunk_list.collect { chunk ->
            def idx = (chunk.name =~ /\.chunk_(\d+)\.pep$/)[0][1]
            def parent = smeta.scatter_parent
            def cmeta = parent + [ id: "${parent.id}.chunk_${idx}", scatter_parent: parent,
                                   scatter_type: smeta.scatter_type, scatter_n: chunk_list.size() ]
            [ cmeta, chunk, smeta.scatter_hla, smeta.scatter_type ]
        }
    }
    NETMHCPANPEP( ch_pep_chunks )
    ch_versions = ch_versions.mix(NETMHCPANPEP.out.versions.first())

    FORMATNETMHCPAN_PEP( NETMHCPANPEP.out.netmhcpanoutput )
    ch_versions = ch_versions.mix(FORMATNETMHCPAN_PEP.out.versions.first())

    MERGE_NETMHC_TSV_PEP( mergeInputs(FORMATNETMHCPAN_PEP.out.netMHCpanreformatted,
                                      SPLIT_PEPLIST.out.manifest) )
    ch_versions = ch_versions.mix(MERGE_NETMHC_TSV_PEP.out.versions.first())

    // Expand back into the FASTA-mode layout: join the merged TSV with its own expansion table and
    // the HLA string of that side (keyed on the parent meta and the side, never on arrival order).
    ch_expansion = PEPTIDE_DEDUPE.out.expansion
        .map { smeta, expansion -> [ [ smeta.scatter_parent.id, smeta.scatter_type ],
                                     expansion, smeta.scatter_hla ] }
    ch_expand_in = MERGE_NETMHC_TSV_PEP.out.tsv
        .map { out_meta, tsv -> [ [ out_meta.id, out_meta.typeMut ? 'MUT' : 'WT' ], out_meta, tsv ] }
        .join(ch_expansion, failOnMismatch: true, failOnDuplicate: true)
        .map { key, out_meta, tsv, expansion, hla -> [ out_meta, tsv, expansion, hla ] }
    PEPTIDE_EXPAND( ch_expand_in )
    ch_versions = ch_versions.mix(PEPTIDE_EXPAND.out.versions.first())

    emit:
    tsv      = MERGE_NETMHC_TSV.out.tsv.mix(ch_plain_fmt.whole, PEPTIDE_EXPAND.out.tsv)   // [ val(meta), path(<id>_netmhcpan.output.<TYPE>.tsv) ]
    manifest = SPLIT_PEPTIDES.out.manifest.mix(SPLIT_PEPLIST.out.manifest)  // [ val(split meta), path(chunk_manifest.tsv) ]
    versions = ch_versions                                            // [ path(versions.yml) ]
}
