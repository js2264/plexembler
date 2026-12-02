process METACOOLER_CREATE {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'oras://community.wave.seqera.io/library/python_pip_metacooler:06734c6ea69da009'
        : 'community.wave.seqera.io/library/python_pip_metacooler:2d7497e4ad2efd44'}"

    input:
    // A pool's deduplicated Hi-C pairs on every species' contigs, a file per
    // library, and the contigs' index: each contig's species is its name's
    // first word (<species>_<contig>).
    tuple val(meta), path(pairs, stageAs: 'pairs/*'), path(fai)

    output:
    tuple val(meta), path("${prefix}.metacool")   , emit: metacool
    tuple val(meta), path("${prefix}.contigs.tsv"), emit: contigs
    tuple val("${task.process}"), val('metacooler'), eval("metacooler --version | sed 's/.* //'"), emit: versions_metacooler, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def libraries = [pairs].flatten().collect { file -> "--pairs ${file}" }.join(' ')
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    awk -v OFS='\\t' '{ split(\$1, name, "_"); print \$1, name[1] }' ${fai} > ${prefix}.contigs.tsv
    metacooler create pairs \\
        ${libraries} \\
        --contigs ${prefix}.contigs.tsv \\
        --contigs-format contig_genome \\
        -o ${prefix}.metacool \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.metacool
    awk -v OFS='\\t' '{ split(\$1, name, "_"); print \$1, name[1] }' ${fai} > ${prefix}.contigs.tsv
    """
}
