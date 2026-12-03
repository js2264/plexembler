process PLEXEMBLER_PLOIDY {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/js2264/plexembler:${workflow.manifest.version}"

    input:
    // A species' table of names; mosdepth's windows of each library on its
    // genome (<species>.<source>.regions.bed.gz) and each caller's variants
    // (<species>.<source>.vcf.gz), the source the second word of the file's
    // name; and Smudgeplot's report, or [].
    tuple val(meta), path(names), path(depths, stageAs: 'depth/*'), path(calls, stageAs: 'calls/*'), path(smudgeplot)

    output:
    tuple val(meta), path("${meta.id}.ploidy.tsv")        , emit: table
    tuple val(meta), path("${meta.id}.allele_balance.tsv"), emit: balance
    tuple val(meta), path("${meta.id}.ploidy.json")       , emit: json
    tuple val(meta), path("${meta.id}.ploidy_mqc.tsv")    , emit: multiqc
    tuple val(meta), path("*.log")                        , emit: log
    tuple val("${task.process}"), val('plexembler'), eval("plexembler --version | sed 's/.* //'"), emit: versions_plexembler, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    // Each file's source, the second word of its name.
    def depth = [depths].flatten().findAll { file -> file }.collect { file ->
        "-d ${file.toString().tokenize('/').last().tokenize('.')[1]}=${file}"
    }.join(' ')
    def variants = [calls].flatten().findAll { file -> file }.collect { file ->
        "-c ${file.toString().tokenize('/').last().tokenize('.')[1]}=${file}"
    }.join(' ')
    def smudge = smudgeplot ? "-s ${smudgeplot}" : ''
    def declared = meta.ploidy ? "--ploidy ${meta.ploidy}" : ''
    """
    plexembler ploidy \\
        ${names} \\
        -p ${meta.id} \\
        -o . \\
        ${depth} \\
        ${variants} \\
        ${smudge} \\
        ${declared} \\
        ${args}
    """

    stub:
    """
    printf 'sequence\\trole\\tlength_bp\\taneuploidy\\n' > ${meta.id}.ploidy.tsv
    printf 'balance\\n' > ${meta.id}.allele_balance.tsv
    echo '{}' > ${meta.id}.ploidy.json
    printf 'Sample\\n' > ${meta.id}.ploidy_mqc.tsv
    touch ${meta.id}.plexembler_20260101000000.log
    """
}
