process METACOOLER_REPORT {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'oras://community.wave.seqera.io/library/python_pip_metacooler:06734c6ea69da009'
        : 'community.wave.seqera.io/library/python_pip_metacooler:2d7497e4ad2efd44'}"

    input:
    // A pool's map, its genomes its species.
    tuple val(meta), path(metacool)

    output:
    tuple val(meta), path("${prefix}.qc.json")            , emit: qc
    tuple val(meta), path("${prefix}.qc.species.tsv")     , emit: qc_species
    tuple val(meta), path("${prefix}.ps.tsv")             , emit: ps
    tuple val(meta), path("${prefix}.ps.svg")             , emit: ps_plot
    tuple val(meta), path("${prefix}.network.tsv")        , emit: network
    tuple val(meta), path("${prefix}.report.txt")         , emit: report
    tuple val(meta), path("${prefix}.report_mqc.yaml")    , emit: multiqc
    tuple val(meta), path("${prefix}.report.html")        , emit: html
    tuple val("${task.process}"), val('metacooler'), eval("metacooler --version | sed 's/.* //'"), emit: versions_metacooler, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    metacooler qc ${metacool} -o ${prefix}.qc.json --per-genome ${prefix}.qc.species.tsv
    metacooler ps ${metacool} --by genome -o ${prefix}.ps.tsv --plot ${prefix}.ps.svg
    metacooler network ${metacool} --level genome --header -o ${prefix}.network.tsv
    metacooler report ${metacool} -o .
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo '{}' > ${prefix}.qc.json
    printf 'genome\\n' > ${prefix}.qc.species.tsv
    printf 'distance\\n' > ${prefix}.ps.tsv
    touch ${prefix}.ps.svg
    printf 'node1\\tnode2\\tvalue\\n' > ${prefix}.network.tsv
    touch ${prefix}.report.txt ${prefix}.report_mqc.yaml ${prefix}.report.html
    """
}
