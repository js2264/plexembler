//
// Each species' annotation (docs/plan.md, M4): its repeats, de novo
// (RepeatModeler) and masked soft (RepeatMasker); its genes, by BRAKER3 with
// its RNA-seq alignments and the proteins given, or AUGUSTUS ab initio with
// a trained species when it has neither; named and written by
// `plexembler genes`, translated with its genetic code, Codetta's when the
// samplesheet gives none (with --codetta_db); BUSCO on its proteins, AGAT's
// statistics, and OMArk (with --omamer_db); its functions, eggNOG-mapper's
// and InterProScan's (with --eggnog_db, --interproscan_db), gathered by
// `plexembler functions`; its tRNAs (tRNAscan-SE), rRNAs (barrnap) and Rfam's
// other non-coding RNAs (Infernal, with --rfam_cm); and its mitochondrion's
// genes (MFannot, the yeast mitochondrial code), written by `plexembler mito`.
//

include { FIND_CONCATENATE as CAT_GENOME_PLAIN } from '../../../modules/nf-core/find/concatenate/main'
include { REPEATMODELER_BUILDDATABASE        } from '../../../modules/nf-core/repeatmodeler/builddatabase/main'
include { REPEATMODELER_REPEATMODELER        } from '../../../modules/nf-core/repeatmodeler/repeatmodeler/main'
include { REPEATMASKER_REPEATMASKER          } from '../../../modules/nf-core/repeatmasker/repeatmasker/main'
include { SAMTOOLS_MERGE as SAMTOOLS_MERGE_RNASEQ } from '../../../modules/nf-core/samtools/merge/main'
include { BRAKER3                            } from '../../../modules/nf-core/braker3/main'
include { AUGUSTUS                           } from '../../../modules/local/augustus/main'
include { PLEXEMBLER_GENES                   } from '../../../modules/local/plexembler/genes/main'
include { BUSCO_BUSCO as BUSCO_PROTEINS      } from '../../../modules/nf-core/busco/busco/main'
include { TRNASCANSE                         } from '../../../modules/nf-core/trnascanse/main'
include { BARRNAP                            } from '../../../modules/nf-core/barrnap/main'
include { CODETTA                            } from '../../../modules/local/codetta/main'
include { AGAT_SPSTATISTICS                  } from '../../../modules/nf-core/agat/spstatistics/main'
include { OMARK                              } from '../../../modules/local/omark/main'
include { EGGNOGMAPPER                       } from '../../../modules/nf-core/eggnogmapper/main'
include { INTERPROSCAN                       } from '../../../modules/nf-core/interproscan/main'
include { PLEXEMBLER_FUNCTIONS               } from '../../../modules/local/plexembler/functions/main'
include { INFERNAL_CMSCAN                    } from '../../../modules/nf-core/infernal/cmscan/main'
include { MFANNOT                            } from '../../../modules/local/mfannot/main'
include { PLEXEMBLER_MITO                    } from '../../../modules/local/plexembler/mito/main'

workflow ANNOTATION {

    take:
    ch_genomes       // channel: [ val(meta), path(fasta) ], each species' genome
    ch_bams          // channel: [ val(meta), path(bam), path(bai) ], each species' RNA-seq alignments, a library each (meta.id: the species)
    repeats          // string: repeatmodeler, or none
    predictor        // string: braker, augustus, or none
    augustus_species // string: AUGUSTUS's trained species, for ab initio predictions
    proteins         // path: proteins of related species for BRAKER (OrthoDB's), or []
    busco_lineage    // string: the lineage of a species whose samplesheet gives none
    busco_db         // path: BUSCO's lineages (BUSCO_LINEAGES), which BUSCO reads offline; [] when each BUSCO run downloads its own
    ch_names         // channel: [ val(meta), path(tsv) ], each genome's table of names (its organelle's role)
    codetta_db       // path: Codetta's profile HMMs (a .hmm, and hmmpress's files if any), or []: the genetic code inferred
    omamer_db        // path: OMAmer's database (LUCA.h5), or []: OMArk
    eggnog_db        // path: eggNOG-mapper's data (a folder), or []
    interproscan_db  // path: InterProScan's data (a folder), or []
    rfam_cm          // path: Rfam's covariance models (a folder: Rfam.cm pressed, Rfam.clanin), or []
    mito_annotator   // string: mfannot, or none

    main:

    // Whether there are proteins to go by, taken now: once given to BRAKER3,
    // `proteins` is a channel, which the branch below would read as true.
    def with_proteins = proteins as boolean

    //
    // MODULES: the repeats, found de novo and masked soft
    //
    def ch_masked = channel.empty()
    def ch_multiqc_files = channel.empty()
    if (repeats == 'repeatmodeler') {
        REPEATMODELER_BUILDDATABASE(ch_genomes)
        REPEATMODELER_REPEATMODELER(REPEATMODELER_BUILDDATABASE.out.db)
        def ch_mask = ch_genomes
            .map { meta, fasta -> [meta.id, meta, fasta] }
            .join(REPEATMODELER_REPEATMODELER.out.fasta.map { meta, library -> [meta.id, library] })
            .multiMap { _id, meta, fasta, library ->
                fasta: [meta, fasta]
                library: library
            }
        REPEATMASKER_REPEATMASKER(ch_mask.fasta, ch_mask.library)
        ch_masked = REPEATMASKER_REPEATMASKER.out.masked
    } else {
        // Unmasked, plain: BRAKER reads its genome as text.
        CAT_GENOME_PLAIN(ch_genomes.map { meta, fasta -> [meta, [fasta]] })
        ch_masked = CAT_GENOME_PLAIN.out.file_out
    }

    //
    // MODULE: each species' RNA-seq alignments, its libraries merged
    //
    def ch_species_bams = ch_bams
        .map { meta, bam, bai -> [meta.id, bam, bai] }
        .groupTuple()
        .branch { _id, bams, _bais ->
            merge: bams.size() > 1
            as_is: true
        }
    SAMTOOLS_MERGE_RNASEQ(
        ch_species_bams.merge.map { id, bams, bais -> [[id: id], bams, bais] },
        [[:], [], [], []],
        'bai',
    )
    def ch_rnaseq = ch_species_bams.as_is
        .map { id, bams, _bais -> [id, bams[0]] }
        .mix(SAMTOOLS_MERGE_RNASEQ.out.bam.map { meta, bam -> [meta.id, bam] })

    //
    // MODULES: the genes. BRAKER3 for a species with RNA-seq or proteins to
    // go by; AUGUSTUS ab initio, with a trained species, for the others.
    //
    def ch_models = channel.empty()
    if (predictor != 'none') {
        def ch_predict = ch_masked
            .map { meta, fasta -> [meta.id, meta, fasta] }
            .join(ch_rnaseq, remainder: true)
            // A species' RNA-seq without its genome (its run stopped before it)
            // comes as a shorter row, left out.
            .filter { row -> row.size() == 4 && row[1] != null }
            .branch { _id, _meta, _fasta, bam ->
                braker: predictor == 'braker' && (bam != null || with_proteins)
                augustus: true
            }
        def ch_braker = ch_predict.braker
            .multiMap { _id, meta, fasta, bam ->
                fasta: [meta, fasta]
                bam: bam ?: []
            }
        BRAKER3(ch_braker.fasta, ch_braker.bam, [], [], proteins, [])
        AUGUSTUS(ch_predict.augustus.map { _id, meta, fasta, _bam -> [meta, fasta] }, augustus_species)
        ch_models = BRAKER3.out.gtf.map { meta, gtf -> [meta.id, gtf, 'BRAKER3'] }
            .mix(AUGUSTUS.out.gff3.map { meta, gff3 -> [meta.id, gff3, 'AUGUSTUS'] })
    }

    //
    // MODULE: each species' genetic code, inferred from its genome by
    // Codetta, checked against the samplesheet's: the code its genes are
    // translated with when the samplesheet gives none
    //
    def ch_codes = channel.empty()
    def ch_code_tables = channel.empty()
    if (codetta_db) {
        CODETTA(ch_genomes, codetta_db)
        ch_code_tables = CODETTA.out.table
        ch_codes = CODETTA.out.table
            .map { meta, table -> [meta.id, table.splitCsv(sep: '\t', header: true)[0].used.toInteger()] }
    }
    def ch_coded = ch_genomes
        .map { meta, fasta -> [meta.id, meta, fasta] }
        .join(ch_codes, remainder: true)
        // A code without its genome comes as a shorter row, left out.
        .filter { row -> row.size() == 4 && row[1] != null }
        .map { _id, meta, fasta, inferred -> [meta + [genetic_code: meta.genetic_code ?: inferred], fasta] }

    //
    // MODULE: the genes named, translated and written
    //
    def ch_annotate = ch_coded
        .map { meta, fasta -> [meta.id, meta, fasta] }
        .join(ch_models)
        .multiMap { _id, meta, fasta, models, source ->
            models: [meta, fasta, models]
            source: source
        }
    PLEXEMBLER_GENES(ch_annotate.models, ch_annotate.source)
    ch_multiqc_files = ch_multiqc_files.mix(PLEXEMBLER_GENES.out.multiqc.map { _meta, table -> table })

    //
    // MODULE: BUSCO on each species' proteins
    //
    // A species without genes (a predictor found none) has no proteins to check.
    def ch_with_genes = PLEXEMBLER_GENES.out.table
        .filter { _meta, table -> table.readLines().size() > 1 }
        .map { meta, _table -> [meta.id, true] }
    def ch_busco = PLEXEMBLER_GENES.out.proteins
        .map { meta, faa -> [meta.id, meta, faa] }
        .join(ch_with_genes)
        .multiMap { _id, meta, faa, _genes ->
            fasta: [meta + [candidate: 'proteins'], faa]
            lineage: meta.busco_lineage ?: busco_lineage
        }
    BUSCO_PROTEINS(ch_busco.fasta, 'proteins', ch_busco.lineage, busco_db, [], true)
    ch_multiqc_files = ch_multiqc_files.mix(BUSCO_PROTEINS.out.short_summaries_txt.map { _meta, summary -> summary })

    //
    // MODULES: the annotation's checks: AGAT's statistics; OMArk, with its
    // database, on the proteins of each species that has genes
    //
    AGAT_SPSTATISTICS(
        PLEXEMBLER_GENES.out.gff3
            .map { meta, gff3 -> [meta.id, meta, gff3] }
            .join(ch_with_genes)
            .map { _id, meta, gff3, _genes -> [meta, gff3] }
    )
    def ch_proteins = PLEXEMBLER_GENES.out.proteins
        .map { meta, faa -> [meta.id, meta, faa] }
        .join(ch_with_genes)
        .map { _id, meta, faa, _genes -> [meta, faa] }
    def ch_omark = channel.empty()
    if (omamer_db) {
        OMARK(ch_proteins, omamer_db)
        ch_omark = OMARK.out.summary
    }

    //
    // MODULES: the genes' functions, eggNOG-mapper's and InterProScan's, each
    // with its data, gathered in one table
    //
    def ch_eggnog = channel.empty()
    def ch_interproscan = channel.empty()
    if (eggnog_db) {
        EGGNOGMAPPER(ch_proteins, ['diamond', file("${eggnog_db}/eggnog_proteins.dmnd", checkIfExists: true)], eggnog_db)
        ch_eggnog = EGGNOGMAPPER.out.annotations
    }
    if (interproscan_db) {
        INTERPROSCAN(ch_proteins, interproscan_db)
        ch_interproscan = INTERPROSCAN.out.tsv
    }
    def ch_functions = channel.empty()
    if (eggnog_db && interproscan_db) {
        ch_functions = ch_eggnog
            .map { meta, table -> [meta.id, meta, table] }
            .join(ch_interproscan.map { meta, table -> [meta.id, table] })
            .map { _id, meta, eggnog, interproscan -> [meta, eggnog, interproscan] }
    } else if (eggnog_db) {
        ch_functions = ch_eggnog.map { meta, table -> [meta, table, []] }
    } else if (interproscan_db) {
        ch_functions = ch_interproscan.map { meta, table -> [meta, [], table] }
    }
    PLEXEMBLER_FUNCTIONS(ch_functions)

    //
    // MODULES: the non-coding RNAs: tRNAs, the rDNA locus
    //
    TRNASCANSE(ch_genomes, true, false, true, false)
    BARRNAP(ch_genomes.map { meta, fasta -> [meta, fasta, 'euk'] })
    if (rfam_cm) {
        def clanin = file("${rfam_cm}/Rfam.clanin")
        INFERNAL_CMSCAN(ch_genomes, [[id: 'rfam'], rfam_cm], clanin.exists() ? clanin : [])
    }

    //
    // MODULES: the mitochondrion's genes, with the yeast mitochondrial code
    // (MFannot), as GFF3: a species whose genome has its organelle
    //
    def ch_mito_gff3 = channel.empty()
    def ch_mito_table = channel.empty()
    if (mito_annotator == 'mfannot') {
        def ch_mitochondria = ch_names
            .map { meta, table ->
                def organelle = table.splitCsv(sep: '\t', header: true).find { row -> row.role == 'organelle' }
                [meta.id, organelle?.name]
            }
            .filter { _id, name -> name }
        MFANNOT(
            ch_genomes
                .map { meta, fasta -> [meta.id, meta, fasta] }
                .join(ch_mitochondria)
                .map { _id, meta, fasta, name -> [meta, fasta, name] }
        )
        PLEXEMBLER_MITO(MFANNOT.out.masterfile)
        ch_mito_gff3 = PLEXEMBLER_MITO.out.gff3
        ch_mito_table = PLEXEMBLER_MITO.out.table
    }

    emit:
    masked        = ch_masked                         // channel: [ val(meta), path(fasta) ], plain, soft-masked when repeats are masked
    gff3          = PLEXEMBLER_GENES.out.gff3         // channel: [ val(meta), path(gff3) ]
    gtf           = PLEXEMBLER_GENES.out.gtf          // channel: [ val(meta), path(gtf) ], every species, with genes or not
    proteins      = PLEXEMBLER_GENES.out.proteins     // channel: [ val(meta), path(faa) ]
    proteins_busco = BUSCO_PROTEINS.out.short_summaries_txt // channel: [ val(meta), path(txt) ]
    genes         = PLEXEMBLER_GENES.out.table        // channel: [ val(meta), path(tsv) ]
    with_genes    = ch_with_genes                     // channel: [ val(id), true ], the species with genes
    trnas         = TRNASCANSE.out.gff                // channel: [ val(meta), path(gff) ]
    rrnas         = BARRNAP.out.gff                   // channel: [ val(meta), path(gff) ]
    codes         = ch_code_tables                    // channel: [ val(meta), path(tsv) ], Codetta's code as NCBI's table, with --codetta_db
    omark         = ch_omark                          // channel: [ val(meta), path(sum) ], with --omamer_db
    functions     = PLEXEMBLER_FUNCTIONS.out.table    // channel: [ val(meta), path(tsv) ], with --eggnog_db or --interproscan_db
    mito_gff3     = ch_mito_gff3                      // channel: [ val(meta), path(gff3) ], with --mito_annotator mfannot
    mito_genes    = ch_mito_table                     // channel: [ val(meta), path(tsv) ]
    multiqc_files = ch_multiqc_files                  // channel: path
}
