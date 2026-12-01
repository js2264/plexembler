process MFANNOT {
    tag "${meta.id}"
    label 'process_single'

    // MFannot has no conda package: its image only; the run refuses it under
    // conda's profiles (validateCondaSteps).
    container "docker.io/nbeck/mfannot:1.0"
    // Its image's entrypoint is mfannot, which Docker and Podman would hand
    // the step's script to; Apptainer and Singularity skip it.
    containerOptions "${workflow.containerEngine in ['docker', 'podman'] ? "--entrypoint ''" : ''}"

    input:
    // A species' genome, and the name of its mitochondrion in it (<species>_chrM).
    tuple val(meta), path(genome), val(mitochondrion)

    output:
    tuple val(meta), path("${meta.id}.mfannot.new"), emit: masterfile
    tuple val(meta), path("${meta.id}.mfannot.log"), emit: log
    tuple val("${task.process}"), val('mfannot'), eval("mfannot -h 2>&1 | sed -n 's/.*mfannot version \\([0-9.]*\\).*/\\1/p' | head -n 1"), emit: versions_mfannot, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    if (workflow.containerEngine == null) {
        error("MFANNOT: MFannot runs in its container only; use -profile docker, apptainer or singularity, or --mito_annotator none")
    }
    def args = task.ext.args ?: ''
    """
    gzip -cdf ${genome} | awk '/^>/ { keep = (\$1 == ">${mitochondrion}") } keep' > ${meta.id}.chrM.fa
    mfannot ${args} -o ${meta.id}.mfannot.new ${meta.id}.chrM.fa > ${meta.id}.mfannot.log 2>&1
    """

    stub:
    """
    printf '>${mitochondrion}\\n     1  ATG\\n' > ${meta.id}.mfannot.new
    touch ${meta.id}.mfannot.log
    """
}
