process PLEXEMBLER_CENTROMERES {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/js2264/plexembler:${workflow.manifest.version}"

    input:
    // A species' pairs: on its genome, with its table of names, whose
    // chromosomes are searched; or on its contigs, with a scaffolder's AGP,
    // whose scaffolds are. The AGP or the names, or [].
    tuple val(meta), path(pairs), path(agp), path(names)

    output:
    tuple val(meta), path("${meta.id}.centromeres.tsv"), emit: table
    tuple val(meta), path("${meta.id}.centromeres.bed"), emit: bed
    tuple val(meta), path("*.log")                     , emit: log
    tuple val("${task.process}"), val('plexembler'), eval("plexembler --version | sed 's/.* //'"), emit: versions_plexembler, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def layout = agp ? "-a ${agp}" : ''
    def chromosomes = names ? "-n ${names}" : ''
    """
    plexembler centromeres \\
        ${pairs} \\
        -p ${meta.id} \\
        -o . \\
        ${layout} \\
        ${chromosomes} \\
        ${args}
    """

    stub:
    """
    printf 'sequence\\tlength_bp\\tstart\\tend\\tposition\\tresolution_bp\\tagree\\tenrichment\\tsecond_peak\\tsecond_position\\tverdict\\n' > ${meta.id}.centromeres.tsv
    touch ${meta.id}.centromeres.bed
    touch ${meta.id}.plexembler_20260101000000.log
    """
}
