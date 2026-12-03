process PLEXEMBLER_TELOMERES {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/js2264/plexembler:${workflow.manifest.version}"

    input:
    // A species' contigs or genome, and its candidate repeats: tidk explore's
    // table, or the telomere_repeat.tsv of an earlier run on its contigs (in a
    // folder of its own: this run writes one of that name), or [] for the
    // samplesheet's telomere_repeat (meta.telomere_repeat).
    tuple val(meta), path(fasta), path(candidates, stageAs: 'candidates/*')

    output:
    tuple val(meta), path("${meta.id}.telomeres.tsv")       , emit: table
    tuple val(meta), path("${meta.id}.telomeres.bed")       , emit: bed
    tuple val(meta), path("${meta.id}.telomere_repeat.tsv") , emit: repeat
    tuple val(meta), path("${meta.id}.telomeres_mqc.tsv")   , emit: multiqc
    tuple val(meta), path("*.log")                          , emit: log
    tuple val("${task.process}"), val('plexembler'), eval("plexembler --version | sed 's/.* //'"), emit: versions_plexembler, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def repeat = candidates ? "-e ${candidates}" : (meta.telomere_repeat ? "-r ${meta.telomere_repeat}" : '')
    """
    plexembler telomeres \\
        ${fasta} \\
        -p ${meta.id} \\
        -o . \\
        ${repeat} \\
        ${args}
    """

    stub:
    """
    printf 'sequence\\tlength_bp\\tleft_bp\\tright_bp\\ttelomeres\\tinternal\\tfusions\\n' > ${meta.id}.telomeres.tsv
    touch ${meta.id}.telomeres.bed
    printf 'repeat\\tsource\\toutward_ends\\tinward_ends\\tchosen\\n' > ${meta.id}.telomere_repeat.tsv
    printf '# id: plexembler_telomeres\\nSample\\tRepeat\\n${meta.id}\\tNA\\n' > ${meta.id}.telomeres_mqc.tsv
    touch ${meta.id}.plexembler_20260101000000.log
    """
}
