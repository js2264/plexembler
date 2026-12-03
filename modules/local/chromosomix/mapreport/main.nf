process CHROMOSOMIX_MAPREPORT {
    tag "${meta.id}"
    label 'process_single'

    // chromosomix has no conda package: its release's image, which holds its
    // command line and the Node.js it runs on (docs/plan.md, T7).
    container "ghcr.io/js2264/chromosomix:0.21.0"

    input:
    // A species' map, and the bin size its P(s), coverage and cis and trans
    // are read at: one of the .mcool's resolutions.
    tuple val(meta), path(mcool)
    val resolution

    output:
    tuple val(meta), path("*.mapreport.report.html") , emit: html
    tuple val(meta), path("*.mapreport.report-*.tsv"), emit: tables
    tuple val(meta), path("*_mqc.{tsv,json}")        , emit: multiqc
    tuple val("${task.process}"), val('chromosomix'), eval("chromosomix --version | head -n 1 | cut -d ' ' -f 2"), emit: versions_chromosomix, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    if (workflow.containerEngine == null) {
        error("CHROMOSOMIX_MAPREPORT: chromosomix runs in its container only; use -profile docker, apptainer or singularity, or --skip_map_checks")
    }
    def args = task.ext.args ?: ''
    // chromosomix names every output after the map, up to its first dot, and
    // the resolution read: <species>_<resolution>.mapreport.*
    """
    chromosomix mapreport \\
        ${mcool}::/resolutions/${resolution} \\
        --out . \\
        --quiet \\
        ${args}
    """

    stub:
    def name = "${mcool.simpleName}_${resolution}"
    """
    touch ${name}.mapreport.report.html
    touch ${name}.mapreport.report-summary.tsv
    touch ${name}.mapreport.summary_mqc.tsv
    touch ${name}.mapreport.ps_mqc.json
    """
}
