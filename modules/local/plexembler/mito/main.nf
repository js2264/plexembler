process PLEXEMBLER_MITO {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/js2264/plexembler:${workflow.manifest.version}"

    input:
    // A species' mitochondrion, annotated by MFannot: its masterfile.
    tuple val(meta), path(masterfile)

    output:
    tuple val(meta), path("${meta.id}.mito.gff3"), emit: gff3
    tuple val(meta), path("${meta.id}.mito.tsv") , emit: table
    tuple val(meta), path("*.log")               , emit: log
    tuple val("${task.process}"), val('plexembler'), eval("plexembler --version | sed 's/.* //'"), emit: versions_plexembler, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    plexembler mito ${masterfile} -p ${meta.id} -o . ${args}
    """

    stub:
    """
    printf '##gff-version 3\\n' > ${meta.id}.mito.gff3
    printf 'gene\\tname\\tkind\\tsequence\\tstart\\tend\\tstrand\\texons\\n' > ${meta.id}.mito.tsv
    touch ${meta.id}.plexembler_20260101000000.log
    """
}
