//
// Each species' genome, scaffolded with its own Hi-C pairs and finished
// (docs/plan.md, M3): its screened contigs; its Hi-C reads from the pool's
// split of the same contigs, aligned to them (bwa-mem2 -5SP); YaHS, its motifs
// from the library's enzymes (none for Micro-C), then YaHS again on its own
// scaffolds (-a), which joins what its first pass left apart; YaHS's joins
// scored by the same pairs, parsed and deduplicated on the contigs and placed
// on the scaffolds through YaHS's AGP, a join of two contig ends that each hold
// a telomere unsupported whatever its pairs (plexembler junctions --contigs,
// the contigs' telomeres from TELOMERES), and the likeliest fusion between a
// scaffold's two centromeres too (plexembler centromeres, on the same pairs).
// Two candidates, each finished
// (plexembler finalize) and its telomeres found: YaHS's scaffolds, once the
// joins the pairs do not support are cut, and the contigs as they are, which a
// species whose contigs already are its chromosomes keeps. One is kept, by its
// joins, its chromosomes telomere to telomere, its karyotype and its N50, or
// by the samplesheet's `scaffolder` (plexembler select --step scaffold), and
// finished again as the species' genome. A species without Hi-C has its
// contigs alone.
//

include { CAT_FASTQ as CAT_FASTQ_HIC              } from '../../../modules/nf-core/cat/fastq/main'
include { BWAMEM2_INDEX as BWAMEM2_INDEX_SPECIES  } from '../../../modules/nf-core/bwamem2/index/main'
include { BWAMEM2_MEM as BWAMEM2_MEM_SPECIES      } from '../../../modules/nf-core/bwamem2/mem/main'
include { SAMTOOLS_FAIDX as SAMTOOLS_FAIDX_CONTIGS } from '../../../modules/nf-core/samtools/faidx/main'
include { YAHS                                    } from '../../../modules/nf-core/yahs/main'
include { YAHS as YAHS_RESCAFFOLD                 } from '../../../modules/nf-core/yahs/main'
include { PAIRTOOLS_PARSE as PAIRTOOLS_PARSE_CONTIGS } from '../../../modules/nf-core/pairtools/parse/main'
include { PAIRTOOLS_SORT as PAIRTOOLS_SORT_CONTIGS   } from '../../../modules/nf-core/pairtools/sort/main'
include { PAIRTOOLS_DEDUP as PAIRTOOLS_DEDUP_CONTIGS } from '../../../modules/nf-core/pairtools/dedup/main'
include { PLEXEMBLER_JUNCTIONS as JUNCTIONS_SCAFFOLDS } from '../../../modules/local/plexembler/junctions/main'
include { PLEXEMBLER_CENTROMERES as CENTROMERES_SCAFFOLDS } from '../../../modules/local/plexembler/centromeres/main'
include { PLEXEMBLER_FINALIZE as FINALIZE_CANDIDATE } from '../../../modules/local/plexembler/finalize/main'
include { PLEXEMBLER_TELOMERES as TELOMERES_CANDIDATE } from '../../../modules/local/plexembler/telomeres/main'
include { PLEXEMBLER_SELECT_SCAFFOLD              } from '../../../modules/local/plexembler/select_scaffold/main'
include { PLEXEMBLER_FINALIZE                     } from '../../../modules/local/plexembler/finalize/main'

workflow SCAFFOLD {

    take:
    ch_contigs // channel: [ val(meta), path(fasta) ], each species' screened contigs
    ch_reads   // channel: [ val(meta), [ path(R1), path(R2) ] ], each species' split reads (POOL_DECONVOLVE.out.reads)
    ch_telomeres // channel: [ val(meta), path(tsv) ], each species' contigs' telomeres (TELOMERES.out.table)
    ch_repeat    // channel: [ val(meta), path(tsv) ], each species' telomeric repeat (TELOMERES.out.repeat)

    main:

    //
    // MODULE: each species' Hi-C pairs, held-out ones included, as one pair of files
    //
    def ch_hic = ch_reads
        .filter { meta, _reads -> meta.type == 'hic' }
        .map { meta, reads -> [meta.id, meta.enzymes, reads] }
        .groupTuple()
        .map { species, enzymes, reads ->
            [[id: species, enzymes: enzymes.unique().join(','), single_end: false], reads.flatten()]
        }
        .branch { _meta, files ->
            merge: files.size() > 2
            as_is: true
        }
    CAT_FASTQ_HIC(ch_hic.merge)
    def ch_hic_pairs = ch_hic.as_is.mix(CAT_FASTQ_HIC.out.reads)

    //
    // MODULES: each species' Hi-C pairs on its own contigs; the contigs' index
    //
    def ch_to_scaffold = ch_contigs
        .map { meta, fasta -> [meta.id, meta, fasta] }
        .join(ch_hic_pairs.map { meta, reads -> [meta.id, meta.enzymes, reads] })
        .map { _id, meta, fasta, enzymes, reads -> [meta + [enzymes: enzymes], fasta, reads] }
    BWAMEM2_INDEX_SPECIES(ch_to_scaffold.map { meta, fasta, _reads -> [meta, fasta] }, 'bwamem2')
    def ch_aligning = ch_to_scaffold
        .map { meta, fasta, reads -> [meta.id, meta, fasta, reads] }
        .join(BWAMEM2_INDEX_SPECIES.out.index.map { meta, index -> [meta.id, index] })
        .multiMap { _id, meta, fasta, reads, index ->
            reads: [meta, reads]
            index: [meta, index]
            fasta: [meta, fasta]
        }
    BWAMEM2_MEM_SPECIES(ch_aligning.reads, ch_aligning.index, ch_aligning.fasta, false)
    SAMTOOLS_FAIDX_CONTIGS(ch_to_scaffold.map { meta, fasta, _reads -> [meta, fasta, []] }, false)

    //
    // MODULES: YaHS, then YaHS on its own scaffolds (-a): a scaffold of the
    // first pass is one piece of the second, whose ends gather the links that
    // its contigs' ends split (conf/modules.config, its resolutions)
    //
    def ch_yahs = ch_to_scaffold
        .map { meta, fasta, _reads -> [meta.id, meta, fasta] }
        .join(SAMTOOLS_FAIDX_CONTIGS.out.fai.map { meta, fai -> [meta.id, fai] })
        .join(BWAMEM2_MEM_SPECIES.out.bam.map { meta, bam -> [meta.id, bam] })
        .map { _id, meta, fasta, fai, bam -> [meta, fasta, fai, bam, []] }
    YAHS(ch_yahs)
    def ch_rescaffold = ch_yahs
        .map { meta, fasta, fai, bam, _agp -> [meta.id, meta, fasta, fai, bam] }
        .join(YAHS.out.scaffolds_agp.map { meta, agp -> [meta.id, agp] })
        .map { _id, meta, fasta, fai, bam, agp -> [meta, fasta, fai, bam, agp] }
    YAHS_RESCAFFOLD(ch_rescaffold)

    //
    // MODULES: YaHS's joins, each scored by the pairs across it against the
    // species' contact decay: the pairs on the contigs, parsed and deduplicated
    // as the genome's are (MAPS), each mate placed on its scaffold by YaHS's AGP
    //
    def ch_parse = BWAMEM2_MEM_SPECIES.out.bam
        .map { meta, bam -> [meta.id, meta, bam] }
        .join(SAMTOOLS_FAIDX_CONTIGS.out.fai.map { meta, fai -> [meta.id, fai] })
        .multiMap { _id, meta, bam, fai ->
            bam: [meta, bam]
            sizes: fai
        }
    PAIRTOOLS_PARSE_CONTIGS(ch_parse.bam, ch_parse.sizes)
    PAIRTOOLS_SORT_CONTIGS(PAIRTOOLS_PARSE_CONTIGS.out.pairsam)
    PAIRTOOLS_DEDUP_CONTIGS(PAIRTOOLS_SORT_CONTIGS.out.sorted)
    // YaHS's scaffolds' centromeres, from the same pairs placed through its
    // AGP: a scaffold holding two is two chromosomes joined, and the
    // likeliest fusion between them is cut
    def ch_layout = PAIRTOOLS_DEDUP_CONTIGS.out.pairs.join(YAHS_RESCAFFOLD.out.scaffolds_agp)
    CENTROMERES_SCAFFOLDS(ch_layout.map { meta, pairs, agp -> [meta, pairs, agp, []] })
    JUNCTIONS_SCAFFOLDS(
        ch_layout
            .join(CENTROMERES_SCAFFOLDS.out.table)
            .map { meta, pairs, agp, centromeres -> [meta.id, meta, pairs, agp, centromeres] }
            .join(ch_telomeres.map { meta, table -> [meta.id, table] }, remainder: true)
            // A species' telomeres without its pairs (no Hi-C) come as a
            // shorter row, left out; its pairs without telomeres, scored alone.
            .filter { row -> row.size() == 6 && row[1] != null }
            .map { _id, meta, pairs, agp, centromeres, table -> [meta, pairs, agp, table ?: [], centromeres] }
    )

    //
    // MODULES: the candidates, each finished: YaHS's scaffolds, each join the
    // pairs do not support cut, and the contigs as they are; a species without
    // Hi-C, its contigs alone. Each candidate's telomeres, with its species'
    // repeat.
    //
    def ch_without_hic = ch_contigs
        .map { meta, fasta -> [meta.id, meta, fasta] }
        .join(ch_hic_pairs.map { meta, _reads -> [meta.id, true] }, remainder: true)
        // A species' pairs without its contigs (its run stopped before them)
        // come as a shorter row, left out.
        .filter { row -> row.size() == 4 && row[1] != null && row[3] == null }
        .map { _id, meta, fasta, _has_hic -> [meta, fasta] }
    def ch_candidates = YAHS_RESCAFFOLD.out.scaffolds_fasta
        .join(YAHS_RESCAFFOLD.out.scaffolds_agp)
        .join(JUNCTIONS_SCAFFOLDS.out.table)
        .map { meta, fasta, agp, joins -> [meta + [candidate: 'yahs', candidates: 2], fasta, agp, joins] }
        .mix(ch_to_scaffold.map { meta, fasta, _reads -> [meta + [candidate: 'contigs', candidates: 2], fasta, [], []] })
        .mix(ch_without_hic.map { meta, fasta -> [meta + [candidate: 'contigs', candidates: 1], fasta, [], []] })
    FINALIZE_CANDIDATE(ch_candidates)
    TELOMERES_CANDIDATE(
        FINALIZE_CANDIDATE.out.fasta
            .map { meta, fasta -> [meta.id, meta, fasta] }
            .combine(ch_repeat.map { meta, table -> [meta.id, table] }, by: 0)
            .map { _id, meta, fasta, table -> [meta, fasta, table] }
    )

    //
    // MODULE: one candidate kept, by its checks or by the samplesheet's
    // `scaffolder`, in the candidates' order (YaHS's first) for a tie
    //
    def no_file = file("${projectDir}/assets/NO_FILE", checkIfExists: true)
    def ch_layouts = FINALIZE_CANDIDATE.out.names
        .map { meta, names -> [candidateKey(meta), meta, names] }
        .join(FINALIZE_CANDIDATE.out.agp.map { meta, agp -> [candidateKey(meta), agp] }, remainder: true)
        .filter { row -> row[1] != null }
        .join(TELOMERES_CANDIDATE.out.table.map { meta, table -> [candidateKey(meta), table] })
        .join(ch_candidates.map { meta, _fasta, _agp, joins -> [candidateKey(meta), joins ?: no_file] })
        .map { _key, meta, names, agp, telomeres, joins ->
            [groupKey(meta.id, meta.candidates), meta, names, agp ?: no_file, telomeres, joins]
        }
        .groupTuple()
        .map { _id, metas, names, agps, telomeres, joins ->
            def ranks = metas.collect { meta -> candidateRank(meta.candidate) }
            def meta = metas[0].findAll { key, _value -> !(key in ['candidate', 'candidates', 'enzymes']) }
            [
                meta + [keep: meta.scaffolder],
                inRankOrder(ranks, metas.collect { m -> m.candidate }),
                inRankOrder(ranks, names),
                inRankOrder(ranks, agps),
                inRankOrder(ranks, telomeres),
                inRankOrder(ranks, joins),
            ]
        }
    PLEXEMBLER_SELECT_SCAFFOLD(ch_layouts)

    //
    // MODULE: the candidate kept, finished again as the species' genome: its
    // scaffolds named, chromosomes by size, the organelle, the unplaced
    //
    def ch_kept = PLEXEMBLER_SELECT_SCAFFOLD.out.selection
        .map { meta, table ->
            def kept = table.splitCsv(sep: '\t', header: true).find { row -> row.kept == 'yes' }
            [[meta.id, kept.candidate], true]
        }
    PLEXEMBLER_FINALIZE(
        ch_candidates
            .map { meta, fasta, agp, joins -> [candidateKey(meta), meta.findAll { key, _value -> !(key in ['candidate', 'candidates']) }, fasta, agp, joins] }
            .join(ch_kept)
            .map { _key, meta, fasta, agp, joins, _kept -> [meta, fasta, agp, joins] }
    )

    emit:
    genome  = PLEXEMBLER_FINALIZE.out.fasta  // channel: [ val(meta), path(fasta) ], bgzipped, every species
    fai     = PLEXEMBLER_FINALIZE.out.fai    // channel: [ val(meta), path(fai) ]
    gzi     = PLEXEMBLER_FINALIZE.out.gzi    // channel: [ val(meta), path(gzi) ], the bgzipped genome's index
    sizes   = PLEXEMBLER_FINALIZE.out.sizes  // channel: [ val(meta), path(sizes) ]
    names   = PLEXEMBLER_FINALIZE.out.names  // channel: [ val(meta), path(tsv) ], each genome's names, lengths and roles
    agp     = PLEXEMBLER_FINALIZE.out.agp    // channel: [ val(meta), path(agp) ], the scaffolded species
    joins   = JUNCTIONS_SCAFFOLDS.out.table  // channel: [ val(meta), path(tsv) ], YaHS's joins scored, before the cut
    centromeres = CENTROMERES_SCAFFOLDS.out.table // channel: [ val(meta), path(tsv) ], YaHS's scaffolds' centromeres
    selection = PLEXEMBLER_SELECT_SCAFFOLD.out.selection // channel: [ val(meta), path(tsv) ], the candidates, and the one kept
    multiqc_files = PLEXEMBLER_SELECT_SCAFFOLD.out.multiqc.map { _meta, table -> table } // channel: [ path(tsv) ]
    hic     = ch_hic_pairs                   // channel: [ val(meta), [ path(R1), path(R2) ] ], each species' Hi-C pairs
}

//
// A scaffolding candidate's key: its species and its name
//
def candidateKey(meta) {
    return [meta.id, meta.candidate]
}

//
// The candidates' order, which breaks a tie on every rule: YaHS's first
//
def candidateRank(candidate) {
    return ['yahs', 'contigs'].indexOf(candidate)
}

//
// A list of a species' candidates' items, sorted by the candidates' ranks
//
def inRankOrder(ranks, items) {
    return [ranks, items].transpose().sort { pair -> pair[0] }.collect { pair -> pair[1] }
}
