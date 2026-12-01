process PLEXEMBLER_SELECT_SCAFFOLD {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/js2264/plexembler:${workflow.manifest.version}"

    input:
    // A species' scaffolding candidates, each a genome as plexembler finalize
    // wrote it, each list in the order of `candidates`: its table of names, its
    // AGP, its telomeres (plexembler telomeres) and the scaffolder's joins
    // scored (plexembler junctions --contigs); what a candidate lacks (the
    // contigs' AGP and joins) is the placeholder NO_FILE (assets/), written as
    // NA. meta.keep: the samplesheet's scaffolder; meta.n_chromosomes.
    tuple val(meta), val(candidates), path(names, stageAs: 'names?/*'), path(agps, stageAs: 'agp?/*'), path(telomeres, stageAs: 'telomeres?/*'), path(joins, stageAs: 'joins?/*')

    output:
    tuple val(meta), path("${meta.id}.scaffold.selection.tsv")   , emit: selection
    tuple val(meta), path("${meta.id}.scaffold_selection_mqc.tsv"), emit: multiqc
    tuple val(meta), path("*.log")                               , emit: log
    tuple val("${task.process}"), val('plexembler'), eval("plexembler --version | sed 's/.* //'"), emit: versions_plexembler, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def keep = meta.keep ? "--keep ${meta.keep}" : ''
    def chromosomes = meta.n_chromosomes ? "--n-chromosomes ${meta.n_chromosomes}" : ''
    def columns = [candidates, names, agps, telomeres, joins].collect { item -> [item].flatten() }
    if (columns*.size().unique().size() != 1) {
        error("PLEXEMBLER_SELECT_SCAFFOLD: ${meta.id} has ${columns*.size()} candidates, tables of names, AGPs, telomeres and joins")
    }
    def rows = columns.transpose().collect { name, table, agp, ends, scored ->
        "printf '%s\\t%s\\t%s\\t%s\\t%s\\n' '${name}' '${table}' '${layoutCell(agp)}' '${layoutCell(ends)}' '${layoutCell(scored)}' >> candidates.tsv"
    }.join('\n    ')
    """
    printf 'candidate\\tnames\\tagp\\ttelomeres\\tjoins\\n' > candidates.tsv
    ${rows}

    plexembler select \\
        candidates.tsv \\
        --step scaffold \\
        -p ${meta.id} \\
        -o . \\
        ${keep} \\
        ${chromosomes} \\
        ${args}
    """

    stub:
    """
    printf 'candidate\\tkept\\treason\\n${[candidates].flatten()[0]}\\tyes\\tthe only candidate\\n' > ${meta.id}.scaffold.selection.tsv
    printf '# id: plexembler_scaffold_selection\\nSample\\tKept\\n' > ${meta.id}.scaffold_selection_mqc.tsv
    touch ${meta.id}.plexembler_20260101000000.log
    """
}

//
// A file's cell in the table of candidates: NA for the placeholder NO_FILE
//
def layoutCell(file) {
    def staged = file.toString()
    return staged.tokenize('/')[-1] == 'NO_FILE' ? 'NA' : staged
}
