//
// Each species' expression and tracks (docs/plan.md, M5): featureCounts on its
// alignments of each pooled RNA-seq library, its genes' counts, genes by
// libraries; Salmon on each pooled library, against its pool's transcripts,
// every species' genome as decoy, whose EM shares a read two species' genes
// could both explain, where the split leaves it out: each species' TPM, and
// each gene's reads shared with another species (plexembler expression); the
// libraries' coverage, by strand, the WGS libraries' and the nanopore reads'
// depth on its genome, as bigWig (deepTools).
//

include { SUBREAD_FEATURECOUNTS                         } from '../../../modules/nf-core/subread/featurecounts/main'
include { PLEXEMBLER_EXPRESSION                         } from '../../../modules/local/plexembler/expression/main'
include { DEEPTOOLS_BAMCOVERAGE as BAMCOVERAGE_FORWARD  } from '../../../modules/nf-core/deeptools/bamcoverage/main'
include { DEEPTOOLS_BAMCOVERAGE as BAMCOVERAGE_REVERSE  } from '../../../modules/nf-core/deeptools/bamcoverage/main'
include { MINIMAP2_ALIGN as MINIMAP2_ONT_GENOME         } from '../../../modules/nf-core/minimap2/align/main'
include { DEEPTOOLS_BAMCOVERAGE as BAMCOVERAGE_ONT      } from '../../../modules/nf-core/deeptools/bamcoverage/main'
include { DEEPTOOLS_BAMCOVERAGE as BAMCOVERAGE_WGS      } from '../../../modules/nf-core/deeptools/bamcoverage/main'
include { GFFREAD as GFFREAD_TRANSCRIPTS                } from '../../../modules/nf-core/gffread/main'
include { FIND_CONCATENATE as CAT_TRANSCRIPTS           } from '../../../modules/nf-core/find/concatenate/main'
include { FIND_CONCATENATE as CAT_GTF                   } from '../../../modules/nf-core/find/concatenate/main'
include { SALMON_INDEX                                  } from '../../../modules/nf-core/salmon/index/main'
include { SALMON_QUANT                                  } from '../../../modules/nf-core/salmon/quant/main'

workflow EXPRESSION {

    take:
    ch_bams      // channel: [ val(meta), path(bam), path(bai) ], each species' alignments of each RNA-seq library (meta.id: the species)
    ch_gtf       // channel: [ val(meta), path(gtf) ], each species' genes, a species without any left out
    ch_genomes   // channel: [ val(meta), path(fasta) ], each species' genome
    ch_ont       // channel: [ val(meta), path(fastq) ], each species' nanopore reads
    ch_wgs_bams  // channel: [ val(meta), path(bam), path(bai) ], each species' alignments of each WGS library, on its genome (the pool's split on the final genomes)
    ch_reads     // channel: [ val(meta), [ path(R1), path(R2) ] ], each pooled RNA-seq library (meta.id: the library; meta.pool)
    ch_pool_genomes // channel: [ val(meta), path(fasta) ], each pool's genomes, as one plain FASTA (meta.pool)
    strandedness // string: the RNA-seq libraries' strandedness: reverse, forward or unstranded

    main:

    //
    // MODULES: each species' genes counted in each library, then its tables
    //
    def ch_count = ch_bams
        .map { meta, bam, _bai -> [meta.id, bam, "${meta.library}=${meta.condition}_${meta.replicate}".toString()] }
        .groupTuple()
        .join(ch_gtf.map { meta, gtf -> [meta.id, meta, gtf] })
        .map { _id, bams, labels, meta, gtf ->
            [meta + [strandedness: strandedness, labels: labels, single_end: false], bams, gtf]
        }
    SUBREAD_FEATURECOUNTS(ch_count)

    //
    // MODULES: each species' transcripts; each pool's, and its genes, as one
    // file each; its Salmon index, every species' genome as decoy; each
    // pooled library quantified
    //
    def ch_gffread = ch_gtf
        .map { meta, gtf -> [meta.id, meta, gtf] }
        .join(ch_genomes.map { meta, fasta -> [meta.id, fasta] })
        .multiMap { _id, meta, gtf, fasta ->
            gtf: [meta, gtf]
            fasta: fasta
        }
    GFFREAD_TRANSCRIPTS(ch_gffread.gtf, ch_gffread.fasta)
    CAT_TRANSCRIPTS(poolFiles(GFFREAD_TRANSCRIPTS.out.gffread_fasta, 'transcripts'))
    CAT_GTF(poolFiles(ch_gtf, 'genes'))
    // A pool's index, when it has RNA-seq libraries to quantify.
    SALMON_INDEX(
        CAT_TRANSCRIPTS.out.file_out
            .map { meta, fasta -> [meta.pool, meta, fasta] }
            .join(ch_pool_genomes.map { meta, fasta -> [meta.pool, fasta] })
            .join(ch_reads.map { meta, _reads -> meta.pool }.unique().map { pool -> [pool, true] })
            .map { _pool, meta, transcripts, genome, _quantified -> [meta, transcripts, genome] }
    )
    def ch_quant = ch_reads
        .map { meta, reads -> [meta.pool, meta, reads] }
        .combine(
            SALMON_INDEX.out.index.map { meta, index -> [meta.pool, index] }
                .join(CAT_GTF.out.file_out.map { meta, gtf -> [meta.pool, gtf] })
                .join(CAT_TRANSCRIPTS.out.file_out.map { meta, fasta -> [meta.pool, fasta] }),
            by: 0
        )
        .multiMap { pool, meta, reads, index, gtf, transcripts ->
            reads: [meta + [single_end: false], reads]
            reference: [[id: pool, pool: pool], index, gtf, transcripts]
        }
    SALMON_QUANT(ch_quant.reads, ch_quant.reference)

    //
    // MODULE: each species' tables: its counts; its TPM, Salmon's, and its
    // genes' reads shared with another species
    //
    // The pools Salmon quantified, once it is done: a species of another
    // pool has the counts' TPM alone.
    def ch_quantified = SALMON_QUANT.out.results
        .map { meta, _folder -> meta.pool }
        .unique()
        .collect()
        .ifEmpty([])
        .map { pools -> [pools] }
    PLEXEMBLER_EXPRESSION(
        SUBREAD_FEATURECOUNTS.out.counts
            .map { meta, counts -> [meta.pool, meta, counts] }
            .combine(SALMON_QUANT.out.results.map { meta, folder -> [meta.pool, folder] }.groupTuple(), by: 0)
            .map { _pool, meta, counts, folders -> [meta, counts, folders] }
            .mix(
                SUBREAD_FEATURECOUNTS.out.counts
                    .combine(ch_quantified)
                    .filter { meta, _counts, pools -> !(meta.pool in pools) }
                    .map { meta, counts, _pools -> [meta, counts, []] }
            )
    )

    //
    // MODULES: the tracks: each library's coverage by strand; the nanopore
    // reads' depth
    //
    BAMCOVERAGE_FORWARD(ch_bams, [], [], [[:], []])
    BAMCOVERAGE_REVERSE(ch_bams, [], [], [[:], []])
    def ch_ont_align = ch_ont
        .map { meta, reads -> [meta.id, meta, reads] }
        .join(ch_genomes.map { meta, fasta -> [meta.id, fasta] })
        .multiMap { _id, meta, reads, fasta ->
            reads: [meta, reads]
            fasta: [meta, fasta]
        }
    MINIMAP2_ONT_GENOME(ch_ont_align.reads, ch_ont_align.fasta, true, 'bai', false, false)
    BAMCOVERAGE_ONT(MINIMAP2_ONT_GENOME.out.bam.join(MINIMAP2_ONT_GENOME.out.index), [], [], [[:], []])
    BAMCOVERAGE_WGS(ch_wgs_bams, [], [], [[:], []])

    def ch_multiqc_files = SUBREAD_FEATURECOUNTS.out.summary.map { _meta, summary -> summary }
        .mix(PLEXEMBLER_EXPRESSION.out.multiqc.map { _meta, table -> table })
        .mix(SALMON_QUANT.out.results.map { _meta, folder -> folder })

    emit:
    counts        = PLEXEMBLER_EXPRESSION.out.counts   // channel: [ val(meta), path(tsv) ]
    tpm           = PLEXEMBLER_EXPRESSION.out.tpm      // channel: [ val(meta), path(tsv) ]
    ambiguous     = PLEXEMBLER_EXPRESSION.out.ambiguous // channel: [ val(meta), path(tsv) ], each gene's reads shared with another species
    salmon        = SALMON_QUANT.out.results           // channel: [ val(meta), path(folder) ], each pooled library's quantification
    rnaseq_tracks = BAMCOVERAGE_FORWARD.out.bigwig.mix(BAMCOVERAGE_REVERSE.out.bigwig) // channel: [ val(meta), path(bigwig) ]
    ont_tracks    = BAMCOVERAGE_ONT.out.bigwig         // channel: [ val(meta), path(bigwig) ]
    ont_bam       = MINIMAP2_ONT_GENOME.out.bam.join(MINIMAP2_ONT_GENOME.out.index) // channel: [ val(meta), path(bam), path(bai) ], each species' nanopore reads on its genome
    wgs_tracks    = BAMCOVERAGE_WGS.out.bigwig         // channel: [ val(meta), path(bigwig) ], a WGS library's each
    multiqc_files = ch_multiqc_files                   // channel: path
}

//
// Each pool's files of its species, as one list (meta.id: <pool>.<name>)
//
def poolFiles(ch_files, name) {
    return ch_files
        .map { meta, file -> [meta.pool, meta.id, file] }
        .groupTuple()
        .map { pool, species, files ->
            def sorted = [species, files].transpose().sort { pair -> pair[0] }
            [[id: "${pool}.${name}".toString(), pool: pool], sorted.collect { pair -> pair[1] }]
        }
}
