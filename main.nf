#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    js2264/plexembler
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/js2264/plexembler
----------------------------------------------------------------------------------------
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { PLEXEMBLER              } from './workflows/plexembler'
include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_plexembler_pipeline'
include { PIPELINE_COMPLETION     } from './subworkflows/local/utils_nfcore_plexembler_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE PARAMETERS' TYPES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// Every number and boolean of nextflow_schema.json, typed; their defaults stay
// in nextflow.config. Nextflow passes a value given on the command line as text
// unless its parameter is typed here: `--ont_max_depth 50` reached the workflow
// as "50", which stopped it, and `--braker_train false` as "false", which Groovy
// reads as true. tests/test_params.py keeps this block in step with the schema.
params {
    // Contigs
    ont_min_length: Integer
    ont_min_quality: Float?
    ont_max_depth: Integer
    save_ont_reads: Boolean
    kmer_size: Integer
    // The pool, split
    deconvolve_mapq: Integer
    deconvolve_min_identity: Float
    polish_holdout: Float
    save_split_reads: Boolean
    // Chromosomes
    min_chromosome: Integer
    map_resolution: Integer
    skip_map_checks: Boolean
    // Annotation
    braker_train: Boolean
    // The closest known genome
    sourmash_ksize: Integer
    skip_closest_genome: Boolean
    // Ploidy
    skip_ploidy: Boolean
    // Generic options (--help takes a parameter's name too, so stays untyped)
    version: Boolean
    monochrome_logs: Boolean
    validate_params: Boolean
    help_full: Boolean
    show_hidden: Boolean
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOWS FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// WORKFLOW: Run main analysis pipeline depending on type of input
//
workflow JS2264_PLEXEMBLER {

    take:
    species   // channel: [ val(meta), [ path(ont) ] ], one item per species, from --input
    libraries // channel: [ val(meta), [ path(fastq) ] ], one item per pooled library, from --libraries

    main:

    //
    // WORKFLOW: Run pipeline
    //
    PLEXEMBLER (
        species,
        libraries,
        params.multiqc_config,
        params.multiqc_logo,
        params.multiqc_methods_description,
        params.outdir,
    )
    emit:
    multiqc_report = PLEXEMBLER.out.multiqc_report // channel: /path/to/multiqc_report.html
}
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {

    main:
    //
    // SUBWORKFLOW: Run initialisation tasks
    //
    PIPELINE_INITIALISATION (
        params.version,
        params.validate_params,
        params.monochrome_logs,
        args,
        params.outdir,
        params.input,
        params.libraries,
        params.assemblers,
        params.gene_predictor,
        params.ont_polisher,
        params.skip_map_checks,
        params.mito_annotator,
        params.codetta_db,
        params.polish_reads,
        params.sr_polisher,
        params.help,
        params.help_full,
        params.show_hidden
    )

    //
    // WORKFLOW: Run main workflow
    //
    JS2264_PLEXEMBLER (
        PIPELINE_INITIALISATION.out.species,
        PIPELINE_INITIALISATION.out.libraries,
    )
    //
    // SUBWORKFLOW: Run completion tasks
    //
    PIPELINE_COMPLETION (
        params.monochrome_logs,
    )
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
