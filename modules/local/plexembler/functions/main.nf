process PLEXEMBLER_FUNCTIONS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/js2264/plexembler:${workflow.manifest.version}"

    input:
    // A species' proteins' functions: eggNOG-mapper's annotations and
    // InterProScan's TSV, either one [].
    tuple val(meta), path(eggnog), path(interproscan)

    output:
    tuple val(meta), path("${meta.id}.functions.tsv"), emit: table
    tuple val(meta), path("*.log")                   , emit: log
    tuple val("${task.process}"), val('plexembler'), eval("plexembler --version | sed 's/.* //'"), emit: versions_plexembler, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def eggnog_arg = eggnog ? "-e ${eggnog}" : ''
    def interproscan_arg = interproscan ? "-i ${interproscan}" : ''
    """
    plexembler functions ${eggnog_arg} ${interproscan_arg} -p ${meta.id} -o . ${args}
    """

    stub:
    """
    printf 'gene\\tname\\tdescription\\tcog\\tgo\\tec\\tkegg_ko\\tpfam\\tinterpro\\n' > ${meta.id}.functions.tsv
    touch ${meta.id}.plexembler_20260101000000.log
    """
}
