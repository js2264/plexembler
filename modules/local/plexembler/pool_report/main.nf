process PLEXEMBLER_POOL_REPORT {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/js2264/plexembler:${workflow.manifest.version}"

    input:
    // A pool (meta.id; meta.types, each library's LIBRARY=TYPE), and the files
    // the pipeline wrote for it and for its species, each known by its name.
    tuple val(meta), path(files, stageAs: 'inputs/*')

    output:
    tuple val(meta), path("${meta.id}.report.txt")      , emit: txt
    tuple val(meta), path("${meta.id}.report.html")     , emit: html
    tuple val(meta), path("${meta.id}.report_mqc.yaml") , emit: multiqc
    tuple val(meta), path("*.log")                      , emit: log
    tuple val("${task.process}"), val('plexembler'), eval("plexembler --version | sed 's/.* //'"), emit: versions_plexembler, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def types = (meta.types ?: []).collect { type -> "-t ${type}" }.join(' ')
    """
    plexembler pool-report \\
        inputs/* \\
        -p ${meta.id} \\
        -o . \\
        ${types} \\
        ${args}
    """

    stub:
    """
    printf '[pool]\\n' > ${meta.id}.report.txt
    printf '<html></html>\\n' > ${meta.id}.report.html
    printf 'id: plexembler_pool_report\\n' > ${meta.id}.report_mqc.yaml
    touch ${meta.id}.plexembler_20260101000000.log
    """
}
