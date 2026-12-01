//
// Each species' telomeres on its contigs (docs/plan.md, M3): its telomeric
// repeat, the samplesheet's telomere_repeat or, where it is NA, chosen among
// the candidates tidk explore finds near the contigs' ends (plexembler
// telomeres takes the one whose tracts point outwards at the most ends: tidk's
// first is often a subtelomeric repeat); and each contig's telomeres, which
// plexembler junctions weighs against YaHS's joins (SCAFFOLD). The repeat
// chosen is the one the genome's telomeres are found with.
//

include { TIDK_EXPLORE                                } from '../../../modules/nf-core/tidk/explore/main'
include { PLEXEMBLER_TELOMERES as TELOMERES_CONTIGS   } from '../../../modules/local/plexembler/telomeres/main'

workflow TELOMERES {

    take:
    ch_contigs // channel: [ val(meta), path(fasta) ], each species' contigs; meta.telomere_repeat, or null

    main:

    //
    // MODULE: the candidate repeats near the contigs' ends, where the
    // samplesheet gives none
    //
    def ch_contigs_by_repeat = ch_contigs.branch { meta, _fasta ->
        given: meta.telomere_repeat
        unknown: true
    }
    TIDK_EXPLORE(ch_contigs_by_repeat.unknown)

    //
    // MODULE: the repeat, and each contig's telomeres
    //
    def ch_candidates = ch_contigs_by_repeat.unknown
        .map { meta, fasta -> [meta.id, meta, fasta] }
        .join(TIDK_EXPLORE.out.explore_tsv.map { meta, tsv -> [meta.id, tsv] })
        .map { _id, meta, fasta, tsv -> [meta, fasta, tsv] }
    TELOMERES_CONTIGS(
        ch_contigs_by_repeat.given
            .map { meta, fasta -> [meta, fasta, []] }
            .mix(ch_candidates)
    )

    emit:
    table  = TELOMERES_CONTIGS.out.table  // channel: [ val(meta), path(tsv) ], each contig's telomeres
    repeat = TELOMERES_CONTIGS.out.repeat // channel: [ val(meta), path(tsv) ], the candidate repeats, and the one chosen
}
