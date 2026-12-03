/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { ONT_READS              } from '../subworkflows/local/ont_reads'
include { FASTQC                 } from '../modules/nf-core/fastqc/main'
include { KMERS                  } from '../subworkflows/local/kmers'
include { BUSCO_LINEAGES         } from '../subworkflows/local/busco_lineages'
include { SOURMASH_DATABASE      } from '../subworkflows/local/sourmash_database'
include { CONTIGS                } from '../subworkflows/local/contigs'
include { POOL_DECONVOLVE        } from '../subworkflows/local/pool_deconvolve'
include { POLISH_SR              } from '../subworkflows/local/polish_sr'
include { SCREEN                 } from '../subworkflows/local/screen'
include { METACOOLER_REASSIGN    } from '../modules/local/metacooler/reassign/main'
include { POOL_DECONVOLVE as POOL_DECONVOLVE_SCREENED } from '../subworkflows/local/pool_deconvolve'
include { POOL_DECONVOLVE as POOL_DECONVOLVE_GENOME   } from '../subworkflows/local/pool_deconvolve'
include { TELOMERES              } from '../subworkflows/local/telomeres'
include { SCAFFOLD               } from '../subworkflows/local/scaffold'
include { PLEXEMBLER_TELOMERES as TELOMERES_GENOME } from '../modules/local/plexembler/telomeres/main'
include { GENOME_QC as GENOME_QC_FINAL } from '../subworkflows/local/genome_qc'
include { CLOSEST_GENOME         } from '../subworkflows/local/closest_genome'
include { MAPS                   } from '../subworkflows/local/maps'
include { CHROMOSOMIX_MAPREPORT  } from '../modules/local/chromosomix/mapreport/main'
include { PLEXEMBLER_JUNCTIONS   } from '../modules/local/plexembler/junctions/main'
include { PLEXEMBLER_CENTROMERES as CENTROMERES_GENOME } from '../modules/local/plexembler/centromeres/main'
include { RNASEQ                 } from '../subworkflows/local/rnaseq'
include { ANNOTATION             } from '../subworkflows/local/annotation'
include { EXPRESSION             } from '../subworkflows/local/expression'
include { PLOIDY                 } from '../subworkflows/local/ploidy'
include { PLEXEMBLER_REPORT      } from '../modules/local/plexembler/report/main'
include { PLEXEMBLER_POOL_REPORT } from '../modules/local/plexembler/pool_report/main'
include { PLEXEMBLER_BROWSER     } from '../modules/local/plexembler/browser/main'
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_plexembler_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PLEXEMBLER {

    take:
    ch_species   // channel: [ val(meta), [ path(ont) ] ], one item per species
    ch_libraries // channel: [ val(meta), [ path(fastq) ] ], one item per pooled library
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()

    //
    // SUBWORKFLOW: each species' nanopore reads, as one FASTQ, checked, filtered
    // and capped; its chemistry and genome size when the samplesheet left them NA
    //
    ONT_READS(ch_species, params.ont_max_depth)
    ch_multiqc_files = ch_multiqc_files.mix(ONT_READS.out.multiqc_files)

    //
    // MODULE: the pooled libraries' reads as they come, a library's runs together
    //
    FASTQC(ch_libraries)
    ch_multiqc_files = ch_multiqc_files.mix(FASTQC.out.zip.map { _meta, zip -> zip }.flatten())

    //
    // SUBWORKFLOW: the k-mers of each species' nanopore reads, and of each pool's WGS reads
    //
    def ch_wgs_reads = ch_libraries
        .filter { meta, _reads -> meta.type == 'wgs' }
        .map { meta, reads -> [meta.pool, reads] }
        .groupTuple()
        .map { pool, reads -> [[id: pool], reads.flatten()] }
    KMERS(ONT_READS.out.reads, ch_wgs_reads, params.kmer_size)

    //
    // SUBWORKFLOW: BUSCO's lineages, for every BUSCO run: --busco_db's, or the
    // species' downloaded once when each is named; none when BUSCO chooses
    //
    BUSCO_LINEAGES(
        ch_species,
        params.busco_lineage,
        params.busco_db ? file(params.busco_db, checkIfExists: true) : [],
    )
    def ch_busco_db = BUSCO_LINEAGES.out.db

    //
    // SUBWORKFLOW: sourmash's database and its taxonomy, for each species'
    // closest known genome: downloaded once, at the start, when given as URLs
    // (sourmash's fungal reference genomes, by default)
    //
    def closest = params.sourmash_db && !params.skip_closest_genome
    def ch_sourmash_db = channel.empty()
    def ch_sourmash_taxonomy = channel.empty()
    if (closest) {
        SOURMASH_DATABASE(params.sourmash_db, params.sourmash_taxonomy)
        ch_sourmash_db = SOURMASH_DATABASE.out.db
        ch_sourmash_taxonomy = SOURMASH_DATABASE.out.taxonomy
    }

    //
    // SUBWORKFLOW: each species' contigs, every assembler's a candidate, polished,
    // checked, one kept; and the identity between the species of each pool
    //
    def ch_bams = ch_species
        .map { meta, ont -> [meta, [ont].flatten().findAll { run -> run.name.endsWith('.bam') }] }
        .filter { _meta, bams -> bams }
    CONTIGS(
        ONT_READS.out.reads,
        ch_bams,
        KMERS.out.ont_db,
        KMERS.out.wgs_db,
        params.assemblers.tokenize(','),
        params.ont_polisher,
        params.busco_lineage,
        ch_busco_db,
    )
    ch_multiqc_files = ch_multiqc_files.mix(CONTIGS.out.multiqc_files)

    //
    // SUBWORKFLOW: each pooled library split between its pool's species, on
    // their contigs: the Hi-C contacts the screen weighs. Its tables are
    // published, not reported: a species whose DNA another species' contigs
    // hold (bleed-through, assembled) loses those pairs there, ambiguous
    // between the two.
    //
    POOL_DECONVOLVE(CONTIGS.out.contigs, ch_libraries, 'contigs')

    //
    // SUBWORKFLOW: each contig kept, moved to another species of its pool, or
    // dropped; each species' organelle named
    //
    SCREEN(CONTIGS.out.contigs, ONT_READS.out.reads, POOL_DECONVOLVE.out.contacts)
    ch_multiqc_files = ch_multiqc_files.mix(SCREEN.out.multiqc_files)

    //
    // MODULE: the pool's Hi-C map on its contigs, each contig in the species
    // the screen gave it: a moved contig in its new species, a dropped one in
    // none (metacooler reassign)
    //
    METACOOLER_REASSIGN(
        POOL_DECONVOLVE.out.pool_map
            .map { meta, map -> [meta.pool, meta, map] }
            .join(SCREEN.out.table.map { meta, table -> [meta.id, table] })
            .map { _pool, meta, map, table -> [meta + [id: "${meta.pool}.screened".toString()], map, table] }
    )

    //
    // SUBWORKFLOW: the pool split again, on the screened contigs: the pairs
    // each species is polished and scaffolded with, none of them lost to
    // another species' copy of its DNA (the first split's ambiguous pairs).
    //
    POOL_DECONVOLVE_SCREENED(SCREEN.out.contigs, ch_libraries, 'screened')

    //
    // SUBWORKFLOW: each species polished with its own short reads, when that raises its QV
    //
    def ch_polished = SCREEN.out.contigs
    def ch_polish_selection = channel.empty()
    if (params.sr_polisher != 'none') {
        POLISH_SR(SCREEN.out.contigs, POOL_DECONVOLVE_SCREENED.out.reads, params.polish_reads, params.kmer_size)
        ch_polished = POLISH_SR.out.contigs
        ch_polish_selection = POLISH_SR.out.selection
        ch_multiqc_files = ch_multiqc_files.mix(POLISH_SR.out.multiqc_files)
    }

    //
    // SUBWORKFLOW: each species' telomeric repeat, and its contigs' telomeres,
    // which tell a join of two chromosome ends (SCAFFOLD)
    //
    TELOMERES(ch_polished)

    //
    // SUBWORKFLOW: each species scaffolded with its own Hi-C pairs, and finished
    //
    SCAFFOLD(ch_polished, POOL_DECONVOLVE_SCREENED.out.reads, TELOMERES.out.table, TELOMERES.out.repeat)
    ch_multiqc_files = ch_multiqc_files.mix(SCAFFOLD.out.multiqc_files)

    //
    // MODULE: each species' telomeres on its genome, with the repeat its
    // contigs' were found with: its T2T chromosomes, and its internal tracts
    //
    TELOMERES_GENOME(
        SCAFFOLD.out.genome
            .map { meta, fasta -> [meta.id, meta, fasta] }
            .join(TELOMERES.out.repeat.map { meta, table -> [meta.id, table] })
            .map { _id, meta, fasta, table -> [meta, fasta, table] }
    )
    ch_multiqc_files = ch_multiqc_files.mix(TELOMERES_GENOME.out.multiqc.map { _meta, table -> table })

    //
    // SUBWORKFLOW: the final genome's checks
    //
    GENOME_QC_FINAL(
        SCAFFOLD.out.genome.map { meta, fasta -> [meta + [candidate: 'genome'], fasta] },
        KMERS.out.ont_db,
        KMERS.out.wgs_db,
        params.busco_lineage,
        ch_busco_db,
    )
    ch_multiqc_files = ch_multiqc_files.mix(GENOME_QC_FINAL.out.multiqc_files)

    //
    // SUBWORKFLOW: each species' closest known genome, in a sourmash database,
    // and its dotplot against it, the network allowing: without network, a
    // warning and no dotplot
    //
    def ch_closest_files = channel.empty()
    if (closest) {
        CLOSEST_GENOME(
            SCAFFOLD.out.genome,
            ch_sourmash_db,
            // A channel reads as true there: [] says there is no taxonomy.
            params.sourmash_taxonomy ? ch_sourmash_taxonomy : [],
        )
        ch_closest_files = CLOSEST_GENOME.out.table
            .mix(CLOSEST_GENOME.out.alignment)
            .mix(CLOSEST_GENOME.out.figure)
        ch_multiqc_files = ch_multiqc_files.mix(CLOSEST_GENOME.out.multiqc_files)
    }

    //
    // SUBWORKFLOW: the pool split a third time, on the final genomes: each
    // species' WGS pairs as its alignments on its genome (its depth's track),
    // Hi-C counted alone. Its tables, each species' share of each library on
    // its genome, are the ones MultiQC and the species' reports give.
    //
    POOL_DECONVOLVE_GENOME(SCAFFOLD.out.genome, ch_libraries, 'genome')
    ch_multiqc_files = ch_multiqc_files.mix(POOL_DECONVOLVE_GENOME.out.multiqc_files)

    //
    // SUBWORKFLOW: each species' Hi-C map on its genome
    //
    MAPS(SCAFFOLD.out.genome, SCAFFOLD.out.sizes, SCAFFOLD.out.hic, params.map_resolution)
    ch_multiqc_files = ch_multiqc_files.mix(MAPS.out.multiqc_files)

    //
    // MODULE: each species' map report, by chromosomix's command line: its
    // P(s), coverage, cis and trans, and the contacts each bin size holds, with
    // their MultiQC sections. chromosomix runs in its image alone: conda's
    // profiles leave it out (--skip_map_checks)
    //
    if (!params.skip_map_checks) {
        CHROMOSOMIX_MAPREPORT(MAPS.out.mcool, params.map_resolution)
        ch_multiqc_files = ch_multiqc_files.mix(CHROMOSOMIX_MAPREPORT.out.multiqc.map { _meta, sections -> sections })
    }

    //
    // MODULE: each join of each species' scaffolds, scored by its Hi-C pairs
    //
    PLEXEMBLER_JUNCTIONS(
        MAPS.out.pairs
            .map { meta, pairs -> [meta.id, meta, pairs] }
            .join(SCAFFOLD.out.agp.map { meta, agp -> [meta.id, agp] })
            .map { _id, meta, pairs, agp -> [meta, pairs, agp, [], []] }
    )
    ch_multiqc_files = ch_multiqc_files.mix(PLEXEMBLER_JUNCTIONS.out.multiqc.map { _meta, table -> table })

    //
    // MODULE: each species' centromeres, where its chromosomes' contacts
    // with each other peak together (the Rabl configuration)
    //
    CENTROMERES_GENOME(
        MAPS.out.pairs
            .map { meta, pairs -> [meta.id, meta, pairs] }
            .join(SCAFFOLD.out.names.map { meta, names -> [meta.id, names] })
            .map { _id, meta, pairs, names -> [meta, pairs, [], names] }
    )

    //
    // SUBWORKFLOW: each pooled RNA-seq library split between its species, on
    // their genomes
    //
    RNASEQ(SCAFFOLD.out.genome, ch_libraries)
    ch_multiqc_files = ch_multiqc_files.mix(RNASEQ.out.multiqc_files)

    //
    // SUBWORKFLOW: each species' repeats, genes and non-coding RNAs
    //
    ANNOTATION(
        SCAFFOLD.out.genome,
        RNASEQ.out.bams,
        params.repeats,
        params.gene_predictor,
        params.augustus_species,
        params.orthodb_proteins ? file(params.orthodb_proteins, checkIfExists: true) : [],
        params.busco_lineage,
        ch_busco_db,
        SCAFFOLD.out.names,
        params.codetta_db ? files("${params.codetta_db}*", checkIfExists: true) : [],
        params.omamer_db ? file(params.omamer_db, checkIfExists: true) : [],
        params.eggnog_db ? file(params.eggnog_db, checkIfExists: true) : [],
        params.interproscan_db ? file(params.interproscan_db, checkIfExists: true) : [],
        params.rfam_cm ? file(params.rfam_cm, checkIfExists: true) : [],
        params.mito_annotator,
    )
    ch_multiqc_files = ch_multiqc_files.mix(ANNOTATION.out.multiqc_files)

    //
    // SUBWORKFLOW: each species' expression tables and its tracks
    //
    EXPRESSION(
        RNASEQ.out.bams,
        ANNOTATION.out.gtf
            .map { meta, gtf -> [meta.id, meta, gtf] }
            .join(ANNOTATION.out.with_genes)
            .map { _id, meta, gtf, _genes -> [meta, gtf] },
        SCAFFOLD.out.genome,
        ONT_READS.out.reads,
        POOL_DECONVOLVE_GENOME.out.bams.filter { meta, _bam, _bai -> meta.type == 'wgs' },
        RNASEQ.out.reads,
        RNASEQ.out.genomes,
        params.rnaseq_strandedness,
    )
    ch_multiqc_files = ch_multiqc_files.mix(EXPRESSION.out.multiqc_files)

    //
    // SUBWORKFLOW: each species' ploidy, heterozygosity and aneuploidy: its
    // chromosomes' copies from depth, its heterozygous sites' allele balance
    // (Clair3, bcftools), Smudgeplot on its WGS reads
    //
    def ch_ploidy = channel.empty()
    if (!params.skip_ploidy) {
        PLOIDY(
            SCAFFOLD.out.genome.join(SCAFFOLD.out.fai).join(SCAFFOLD.out.gzi),
            SCAFFOLD.out.names,
            EXPRESSION.out.ont_bam,
            POOL_DECONVOLVE_GENOME.out.bams.filter { meta, _bam, _bai -> meta.type == 'wgs' },
            POOL_DECONVOLVE_SCREENED.out.reads.filter { meta, _reads -> meta.type == 'wgs' },
            params.clair3_model,
            100,
        )
        ch_ploidy = PLOIDY.out.json.mix(PLOIDY.out.table).mix(PLOIDY.out.balance)
        ch_multiqc_files = ch_multiqc_files.mix(PLOIDY.out.multiqc_files)
    }

    //
    // MODULE: each species' report, from the files the pipeline wrote for it
    // and its pool
    //
    def ch_species_pool = SCAFFOLD.out.genome.map { meta, _fasta -> [meta.id, meta.pool] }
    def ch_species_files = CONTIGS.out.selection.map { meta, table -> [meta.id, table] }
        .mix(ch_polish_selection.map { meta, table -> [meta.id, table] })
        .mix(SCAFFOLD.out.names.map { meta, table -> [meta.id, table] })
        .mix(SCAFFOLD.out.selection.map { meta, table -> [meta.id, table] })
        .mix(GENOME_QC_FINAL.out.busco.map { meta, summary -> [meta.id, summary] })
        .mix(GENOME_QC_FINAL.out.qv.map { meta, qv, _kmers -> [meta.id, qv] })
        .mix(PLEXEMBLER_JUNCTIONS.out.table.map { meta, table -> [meta.id, table] })
        .mix(TELOMERES_GENOME.out.table.map { meta, table -> [meta.id, table] })
        .mix(CENTROMERES_GENOME.out.table.map { meta, table -> [meta.id, table] })
        .mix(ANNOTATION.out.genes.map { meta, table -> [meta.id, table] })
        .mix(ANNOTATION.out.proteins_busco.map { meta, summary -> [meta.id, summary] })
        .mix(ANNOTATION.out.functions.map { meta, table -> [meta.id, table] })
        .mix(ANNOTATION.out.mito_genes.map { meta, table -> [meta.id, table] })
        .mix(ANNOTATION.out.rrnas.map { meta, gff -> [meta.id, gff] })
        .mix(ANNOTATION.out.codes.map { meta, table -> [meta.id, table] })
        .mix(ANNOTATION.out.omark.map { meta, summary -> [meta.id, summary] })
        .mix(EXPRESSION.out.counts.map { meta, table -> [meta.id, table] })
        .mix(ch_ploidy.map { meta, summary -> [meta.id, summary] })
        .mix(ch_closest_files.map { meta, file -> [meta.id, file] })
    def ch_pool_files = POOL_DECONVOLVE_GENOME.out.table.map { meta, table -> [meta.pool, table] }
        .mix(RNASEQ.out.table.map { meta, table -> [meta.pool, table] })
        .mix(SCREEN.out.table.map { meta, table -> [meta.pool ?: meta.id, table] })
    def ch_report = ch_species_files
        .mix(
            ch_species_pool
                .map { id, pool -> [pool, id] }
                .combine(ch_pool_files, by: 0)
                .map { _pool, id, file -> [id, file] }
        )
        .groupTuple()
        .join(ch_species_pool)
        .map { id, files, pool -> [[id: id, pool: pool], files] }
    PLEXEMBLER_REPORT(ch_report)
    ch_multiqc_files = ch_multiqc_files.mix(PLEXEMBLER_REPORT.out.multiqc.map { _meta, yaml -> yaml })

    //
    // MODULE: each pool's report: its species, linked to their reports; each
    // library's split between them; the identity between them; the screen;
    // its Hi-C map; the RNA-seq reads its species share
    //
    def ch_pool_report_files = POOL_DECONVOLVE_GENOME.out.split.map { meta, json -> [meta.pool, json] }
        .mix(RNASEQ.out.split.map { meta, json -> [meta.pool, json] })
        .mix(CONTIGS.out.ani.map { meta, table -> [meta.id, table] })
        .mix(SCREEN.out.table.map { meta, table -> [meta.pool ?: meta.id, table] })
        .mix(POOL_DECONVOLVE_GENOME.out.pool_checks.map { meta, table -> [meta.pool, table] })
        .mix(PLEXEMBLER_REPORT.out.txt.map { meta, txt -> [meta.pool, txt] })
        .mix(EXPRESSION.out.ambiguous.map { meta, table -> [meta.pool, table] })
        .groupTuple()
    def ch_library_types = ch_libraries
        .map { meta, _reads -> [meta.pool, "${meta.id}=${meta.type}".toString()] }
        .groupTuple()
    PLEXEMBLER_POOL_REPORT(
        ch_pool_report_files
            .join(ch_library_types, remainder: true)
            .filter { row -> row.size() == 3 && row[1] != null }
            .map { pool, files, types -> [[id: pool, types: types ?: []], files] }
    )
    ch_multiqc_files = ch_multiqc_files.mix(PLEXEMBLER_POOL_REPORT.out.multiqc.map { _meta, yaml -> yaml })

    //
    // MODULE: chromosomix's store of the results: each species' genome, map
    // and tracks, by their paths in the results
    //
    def ch_browser_files = SCAFFOLD.out.genome.map { meta, fasta -> "${meta.id}=species/${meta.id}/genome/${fasta.name}".toString() }
        .mix(MAPS.out.mcool.map { meta, mcool -> "${meta.id}=species/${meta.id}/hic/${mcool.name}".toString() })
        .mix(ANNOTATION.out.gff3.map { meta, gff3 -> "${meta.id}=species/${meta.id}/annotation/${gff3.name}".toString() })
        .mix(EXPRESSION.out.rnaseq_tracks.mix(EXPRESSION.out.ont_tracks).mix(EXPRESSION.out.wgs_tracks).map { meta, track -> "${meta.id}=species/${meta.id}/tracks/${track.name}".toString() })
        .mix(TELOMERES_GENOME.out.bed.map { meta, bed -> "${meta.id}=species/${meta.id}/genome/qc/telomeres/${bed.name}".toString() })
        .mix(CENTROMERES_GENOME.out.bed.map { meta, bed -> "${meta.id}=species/${meta.id}/genome/qc/centromeres/${bed.name}".toString() })
        .collect()
    PLEXEMBLER_BROWSER(
        SCAFFOLD.out.genome.map { meta, _fasta -> "${meta.id}=${meta.pool}".toString() }.collect(),
        ch_browser_files,
    )


    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name:  'plexembler_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'plexembler'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )
    emit:
    multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
