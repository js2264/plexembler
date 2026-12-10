//
// A pool's libraries split between its species (docs/concepts.md,
// deconvolution): every species' contigs in one reference; each WGS and Hi-C
// library aligned to it at once (bwa-mem2; -5SP for Hi-C); each pair given to
// the species of its mates, unique and near-identical (plexembler split).
// Reused at each stage whose contigs change (docs/plan.md, M2 and M3): the
// contigs, the screened contigs, and the final genomes, where each species'
// WGS pairs are written as its alignments, its depth's track. On the contigs
// and on the final genomes, the pool's Hi-C map too: every pair, those between
// species included, parsed and deduplicated as each species' map's are, as a
// .metacool whose genomes are the species (metacooler), with its checks. A
// pool splits the libraries it has: WGS alone, Hi-C alone, or neither, and
// then needs no reference.
//

include { CAT_FASTQ        } from '../../../modules/nf-core/cat/fastq/main'
include { FIND_CONCATENATE as CAT_REFERENCE } from '../../../modules/nf-core/find/concatenate/main'
include { BWAMEM2_INDEX    } from '../../../modules/nf-core/bwamem2/index/main'
include { BWAMEM2_MEM      } from '../../../modules/nf-core/bwamem2/mem/main'
include { PLEXEMBLER_SPLIT } from '../../../modules/local/plexembler/split/main'
include { SAMTOOLS_FAIDX as SAMTOOLS_FAIDX_POOL   } from '../../../modules/nf-core/samtools/faidx/main'
include { PAIRTOOLS_PARSE as PAIRTOOLS_PARSE_POOL } from '../../../modules/nf-core/pairtools/parse/main'
include { PAIRTOOLS_SORT as PAIRTOOLS_SORT_POOL   } from '../../../modules/nf-core/pairtools/sort/main'
include { PAIRTOOLS_DEDUP as PAIRTOOLS_DEDUP_POOL } from '../../../modules/nf-core/pairtools/dedup/main'
include { METACOOLER_CREATE } from '../../../modules/local/metacooler/create/main'
include { METACOOLER_REPORT } from '../../../modules/local/metacooler/report/main'

workflow POOL_DECONVOLVE {

    take:
    ch_contigs   // channel: [ val(meta), path(fasta) ], each species' contigs, named <species>_<contig>
    ch_libraries // channel: [ val(meta), [ path(fastq) ] ], the pooled libraries
    stage        // string: the contigs' stage, which names the pool's reference (contigs, screened, genome)

    main:

    //
    // MODULE: the pool's reference, every species' contigs together, for a
    // pool with a WGS or a Hi-C library to split: one with neither has none
    //
    def ch_to_split = ch_libraries.filter { meta, _reads -> meta.type in ['wgs', 'hic'] }
    def ch_references = ch_contigs
        .map { meta, fasta -> [meta.pool, meta.id, fasta] }
        .groupTuple()
        .join(ch_to_split.map { meta, _reads -> meta.pool }.unique().map { pool -> [pool, true] })
        .map { pool, species, fastas, _split ->
            def sorted = [species, fastas].transpose().sort { pair -> pair[0] }
            [[id: "${pool}.${stage}".toString(), pool: pool, species: sorted.collect { pair -> pair[0] }], sorted.collect { pair -> pair[1] }]
        }
    CAT_REFERENCE(ch_references)
    BWAMEM2_INDEX(CAT_REFERENCE.out.file_out, 'bwamem2')

    //
    // MODULE: a library's runs as one pair of files
    //
    def ch_split_libraries = ch_to_split
        .branch { _meta, reads ->
            as_is: reads.size() == 2
            merge: true
        }
    CAT_FASTQ(ch_split_libraries.merge)
    def ch_paired = ch_split_libraries.as_is.mix(CAT_FASTQ.out.reads)

    //
    // MODULE: each library aligned to its pool's reference; Hi-C's mates on their own
    //
    def ch_to_align = ch_paired
        .map { meta, reads -> [meta.pool, meta, reads] }
        .combine(
            CAT_REFERENCE.out.file_out
                .join(BWAMEM2_INDEX.out.index)
                .map { meta, fasta, index -> [meta.pool, meta, fasta, index] },
            by: 0
        )
        .multiMap { _pool, meta, reads, reference, fasta, index ->
            reads: [meta + [species: reference.species, stage: stage], reads]
            index: [reference, index]
            fasta: [reference, fasta]
        }
    BWAMEM2_MEM(ch_to_align.reads, ch_to_align.index, ch_to_align.fasta, false)

    //
    // MODULE: each pair given to a species, or counted
    //
    PLEXEMBLER_SPLIT(BWAMEM2_MEM.out.bam)

    // Each species' pairs of each library: <species>.<library>[.holdout]_R{1,2}.fastq.gz
    def ch_species_reads = PLEXEMBLER_SPLIT.out.reads
        .flatMap { meta, files ->
            [files].flatten().collect { fastq ->
                def parts = fastq.name =~ /^([^.]+)\.(.+?)(\.holdout)?_R([12])\.fastq\.gz$/
                if (!parts) {
                    error("PLEXEMBLER_SPLIT wrote ${fastq.name}: not <species>.<library>[.holdout]_R<1|2>.fastq.gz")
                }
                def holdout = parts[0][3] != null
                ["${parts[0][1]}|${meta.id}|${holdout}".toString(), meta, parts[0][4], fastq]
            }
        }
        .groupTuple(size: 2)
        .map { key, metas, reads, files ->
            def (species, library, holdout) = key.tokenize('|')
            def library_meta = metas[0]
            def ordered = [reads, files].transpose().sort { pair -> pair[0] }.collect { pair -> pair[1] }
            [
                [
                    id      : species,
                    pool    : library_meta.pool,
                    library : library,
                    type    : library_meta.type,
                    enzymes : library_meta.enzymes,
                    holdout : holdout == 'true',
                    stage   : stage,
                ],
                ordered,
            ]
        }

    // Each species' alignments of each library, on its own sequences (on the
    // final genomes, its WGS pairs: --write alignments, conf/modules.config).
    def ch_species_bams = PLEXEMBLER_SPLIT.out.bam
        .join(PLEXEMBLER_SPLIT.out.bai)
        .flatMap { meta, bams, bais ->
            def indexes = [bais].flatten().collectEntries { bai -> [bai.name - '.bai', bai] }
            [bams].flatten().collect { bam ->
                [
                    [id: bam.name.tokenize('.')[0], pool: meta.pool, library: meta.id, type: meta.type, stage: stage],
                    bam,
                    indexes[bam.name],
                ]
            }
        }

    //
    // MODULES: the pool's Hi-C map, its genomes its species: each library's
    // pairs on every species' sequences, deduplicated, the pool's libraries
    // in one map (metacooler); on the contigs and on the final genomes, for a
    // pool with a Hi-C library
    //
    def ch_pool_maps = channel.empty()
    def ch_pool_qc = channel.empty()
    def ch_pool_checks = channel.empty()
    if (stage in ['contigs', 'genome']) {
        SAMTOOLS_FAIDX_POOL(
            CAT_REFERENCE.out.file_out
                .map { meta, fasta -> [meta.pool, meta, fasta] }
                .join(
                    ch_to_split
                        .filter { meta, _reads -> meta.type == 'hic' }
                        .map { meta, _reads -> meta.pool }
                        .unique()
                        .map { pool -> [pool, true] }
                )
                .map { _pool, meta, fasta, _hic -> [meta, fasta, []] },
            false,
        )
        def ch_hic_bams = BWAMEM2_MEM.out.bam
            .filter { meta, _bam -> meta.type == 'hic' }
            .map { meta, bam -> [meta.pool, meta, bam] }
            .combine(SAMTOOLS_FAIDX_POOL.out.fai.map { meta, fai -> [meta.pool, fai] }, by: 0)
            .multiMap { _pool, meta, bam, fai ->
                bam: [meta + [id: "${meta.id}.${stage}".toString()], bam]
                sizes: fai
            }
        PAIRTOOLS_PARSE_POOL(ch_hic_bams.bam, ch_hic_bams.sizes)
        PAIRTOOLS_SORT_POOL(PAIRTOOLS_PARSE_POOL.out.pairsam)
        PAIRTOOLS_DEDUP_POOL(PAIRTOOLS_SORT_POOL.out.sorted)
        METACOOLER_CREATE(
            PAIRTOOLS_DEDUP_POOL.out.pairs
                .map { meta, pairs -> [meta.pool, pairs] }
                .groupTuple()
                .join(SAMTOOLS_FAIDX_POOL.out.fai.map { meta, fai -> [meta.pool, meta, fai] })
                .map { _pool, pairs, meta, fai -> [meta, pairs, fai] }
        )
        METACOOLER_REPORT(METACOOLER_CREATE.out.metacool)
        ch_pool_maps = METACOOLER_CREATE.out.metacool
        ch_pool_qc = METACOOLER_REPORT.out.multiqc.map { _meta, yaml -> yaml }
        ch_pool_checks = METACOOLER_REPORT.out.qc_species.mix(METACOOLER_REPORT.out.network)
    }

    emit:
    reads      = ch_species_reads                // channel: [ val(meta), [ path(R1), path(R2) ] ], per species, library and part (meta.holdout)
    bams       = ch_species_bams                 // channel: [ val(meta), path(bam), path(bai) ], per species and library, when written as alignments
    split      = PLEXEMBLER_SPLIT.out.json       // channel: [ val(meta), path(json) ], per library
    table      = PLEXEMBLER_SPLIT.out.table      // channel: [ val(meta), path(tsv) ]
    reference  = CAT_REFERENCE.out.file_out            // channel: [ val(meta), path(fasta) ], per pool
    contacts   = PLEXEMBLER_SPLIT.out.contacts   // channel: [ val(meta), path(tsv) ], per Hi-C library: its contacts between contigs
    pool_map   = ch_pool_maps                    // channel: [ val(meta), path(metacool) ], per pool, on the contigs and on the final genomes
    pool_checks = ch_pool_checks                 // channel: [ val(meta), path(tsv) ], per pool: its map's checks by species, and its contacts between species
    multiqc_files = PLEXEMBLER_SPLIT.out.multiqc.map { _meta, table -> table }.mix(ch_pool_qc) // channel: path
}
