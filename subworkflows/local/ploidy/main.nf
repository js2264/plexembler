//
// Each species' ploidy, heterozygosity and aneuploidy (docs/plan.md, M6), on
// its final genome: each chromosome's copies from the depth of its nanopore
// and WGS reads (mosdepth, in windows of 10 kb); the allele balance of its
// heterozygous sites, Clair3's on its nanopore reads and bcftools' on each WGS
// library; Smudgeplot on its WGS reads' k-mers (FastK), when they hold enough
// pairs of k-mers one base apart; all weighed by `plexembler ploidy`.
//

include { MOSDEPTH as MOSDEPTH_ONT } from '../../../modules/nf-core/mosdepth/main'
include { MOSDEPTH as MOSDEPTH_WGS } from '../../../modules/nf-core/mosdepth/main'
include { CLAIR3                   } from '../../../modules/nf-core/clair3/main'
include { BCFTOOLS_MPILEUP         } from '../../../modules/nf-core/bcftools/mpileup/main'
include { FASTK_FASTK              } from '../../../modules/nf-core/fastk/fastk/main'
include { SMUDGEPLOT_HETMERS       } from '../../../modules/nf-core/smudgeplot/hetmers/main'
include { SMUDGEPLOT_ALL           } from '../../../modules/nf-core/smudgeplot/all/main'
include { PLEXEMBLER_PLOIDY        } from '../../../modules/local/plexembler/ploidy/main'

workflow PLOIDY {

    take:
    ch_genome     // channel: [ val(meta), path(fasta), path(fai), path(gzi) ], each species' final genome, bgzipped
    ch_names      // channel: [ val(meta), path(tsv) ], each genome's names and roles
    ch_ont_bam    // channel: [ val(meta), path(bam), path(bai) ], each species' nanopore reads on its genome
    ch_wgs_bams   // channel: [ val(meta), path(bam), path(bai) ], each species' WGS pairs on its genome, a library's each (meta.library)
    ch_wgs_reads  // channel: [ val(meta), [ path(fastq) ] ], each species' WGS reads, by library and part (meta.id the species)
    clair3_model  // string: Clair3's model, or null for the chemistry's (R10: r1041_e82_400bps_sup_v520; R9: r941_prom_sup_g5014)
    min_hetmers   // integer: the rows of Smudgeplot's table of k-mer pairs it needs, at least

    main:

    //
    // MODULES: the depth in windows: the nanopore reads', and each WGS
    // library's, named after the library when the species has several
    //
    MOSDEPTH_ONT(ch_ont_bam.map { meta, bam, bai -> [meta + [source: 'ont'], bam, bai, []] }, [[:], []], [])
    def ch_wgs_sourced = ch_wgs_bams
        .map { meta, bam, bai -> [meta.id, meta, bam, bai] }
        .groupTuple()
        .flatMap { _id, metas, bams, bais ->
            [metas, bams, bais].transpose().collect { meta, bam, bai ->
                def source = metas.size() == 1 ? 'wgs' : meta.library.toString().replaceAll(/[^A-Za-z0-9_-]/, '-')
                [meta + [source: source], bam, bai]
            }
        }
    MOSDEPTH_WGS(ch_wgs_sourced.map { meta, bam, bai -> [meta, bam, bai, []] }, [[:], []], [])

    //
    // MODULE: the nanopore reads' variants (Clair3, its model by chemistry)
    //
    def ch_clair3 = ch_ont_bam
        .map { meta, bam, bai -> [meta.id, meta, bam, bai] }
        .join(ch_genome.map { meta, fasta, fai, gzi -> [meta.id, fasta, fai, gzi] })
        .multiMap { _id, meta, bam, bai, fasta, fai, gzi ->
            def model = clair3_model ?: (meta.chemistry == 'r9' ? 'r941_prom_sup_g5014' : 'r1041_e82_400bps_sup_v520')
            reads: [meta + [source: 'ont'], bam, bai, [], model, [], 'ont']
            fasta: [meta, fasta]
            index: [meta, [fai, gzi]]
        }
    CLAIR3(ch_clair3.reads, ch_clair3.fasta, ch_clair3.index)

    //
    // MODULE: each WGS library's variants, its reads by allele (bcftools
    // mpileup and call)
    //
    def ch_mpileup = ch_wgs_sourced
        .map { meta, bam, _bai -> [meta.id, meta, bam] }
        .combine(ch_genome.map { meta, fasta, fai, gzi -> [meta.id, fasta, fai, gzi] }, by: 0)
        .multiMap { _id, meta, bam, fasta, fai, gzi ->
            bams: [meta, bam, [], []]
            fasta: [meta, fasta, [fai, gzi]]
        }
    BCFTOOLS_MPILEUP(ch_mpileup.bams, ch_mpileup.fasta, false)

    //
    // MODULES: the WGS reads' k-mers (FastK), their pairs one base apart
    // (Smudgeplot hetmers), and the smudges, when there are enough pairs: a
    // haploid's are too few, and its smudges fail. Smudgeplot fails too where
    // it finds no smudge among enough pairs, all errors: conf/modules.config
    // ignores that failure, and the ploidy goes on without its report.
    //
    def ch_kmers = ch_wgs_reads
        .map { meta, reads -> [meta.id, reads] }
        .groupTuple()
        .map { id, reads -> [[id: id], reads.flatten()] }
    FASTK_FASTK(ch_kmers)
    SMUDGEPLOT_HETMERS(FASTK_FASTK.out.ktab)
    SMUDGEPLOT_ALL(SMUDGEPLOT_HETMERS.out.kmer_cov.filter { _meta, smu -> smu.countLines() >= min_hetmers })

    //
    // MODULE: the verdicts, every piece of evidence of a species together:
    // every species has its nanopore reads' depth and variants; its WGS
    // reads' and Smudgeplot's report, when it has them
    //
    def ch_depths = MOSDEPTH_ONT.out.regions_bed
        .mix(MOSDEPTH_WGS.out.regions_bed)
        .map { meta, bed -> [meta.id, bed] }
        .groupTuple()
    def ch_calls = CLAIR3.out.vcf
        .mix(BCFTOOLS_MPILEUP.out.vcf)
        .map { meta, vcf -> [meta.id, vcf] }
        .groupTuple()
    PLEXEMBLER_PLOIDY(
        ch_names
            .map { meta, names -> [meta.id, meta, names] }
            .join(ch_depths)
            .join(ch_calls)
            .join(SMUDGEPLOT_ALL.out.smudge_report.map { meta, report -> [meta.id, report] }, remainder: true)
            .filter { row -> row.size() == 6 && row[1] != null }
            .map { _id, meta, names, depths, calls, smudge -> [meta, names, depths, calls, smudge ?: []] }
    )

    emit:
    table         = PLEXEMBLER_PLOIDY.out.table   // channel: [ val(meta), path(tsv) ], each chromosome's copies and allele balance
    json          = PLEXEMBLER_PLOIDY.out.json    // channel: [ val(meta), path(json) ], each verdict and its evidence
    balance       = PLEXEMBLER_PLOIDY.out.balance // channel: [ val(meta), path(tsv) ], the allele balance, binned
    smudgeplot    = SMUDGEPLOT_ALL.out.png        // channel: [ val(meta), [ path(png) ] ]
    multiqc_files = PLEXEMBLER_PLOIDY.out.multiqc.map { _meta, table -> table } // channel: path
}
