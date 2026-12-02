process METACOOLER_REASSIGN {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'oras://community.wave.seqera.io/library/python_pip_metacooler:06734c6ea69da009'
        : 'community.wave.seqera.io/library/python_pip_metacooler:2d7497e4ad2efd44'}"

    input:
    // A pool's map on its contigs, and the screen's verdicts: a moved contig
    // goes to the species its new name starts with, a dropped one to no
    // species (__unbinned__). Its contacts are not binned again.
    tuple val(meta), path(metacool), path(screen)

    output:
    tuple val(meta), path("${prefix}.metacool")   , emit: metacool
    tuple val(meta), path("${prefix}.contigs.tsv"), emit: contigs
    tuple val("${task.process}"), val('metacooler'), eval("metacooler --version | sed 's/.* //'"), emit: versions_metacooler, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    if ("${prefix}.metacool" == "${metacool}") {
        error("The pool's map and the reassigned one have the same name: use task.ext.prefix to tell them apart")
    }
    """
    touch moved.tsv dropped.tsv
    awk -F'\\t' -v OFS='\\t' '
        NR == 1 { for (i = 1; i <= NF; i++) at[\$i] = i; next }
        \$at["verdict"] == "move" { split(\$at["new_name"], name, "_"); print \$1, name[1] > "moved.tsv" }
        \$at["verdict"] == "drop" { print \$1 > "dropped.tsv" }
    ' ${screen}
    current=${metacool}
    if [ -s moved.tsv ]; then
        metacooler reassign \$current --contigs moved.tsv --contigs-format contig_genome --missing keep -o moved.metacool ${args}
        current=moved.metacool
    fi
    if [ -s dropped.tsv ]; then
        metacooler reassign \$current --contigs dropped.tsv --contigs-format 1,NA,noheader -o ${prefix}.metacool ${args}
    else
        cp -L \$current ${prefix}.metacool
    fi
    rm -f moved.metacool
    metacooler dump ${prefix}.metacool -t contigs | cut -f 1,2 > ${prefix}.contigs.tsv
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.metacool ${prefix}.contigs.tsv
    """
}
