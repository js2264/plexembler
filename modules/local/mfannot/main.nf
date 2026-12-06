process MFANNOT {
    tag "${meta.id}"
    label 'process_single'

    // MFannot has no conda package: its image only; the run refuses it under
    // conda's profiles (validateCondaSteps). Its authors' image of February
    // 2021 (nbeck/mfannot:latest, MFannot at 104e1c5), pinned: its 1.0 keeps
    // its data in /root, which a user other than root cannot read, and so
    // runs under neither Docker as the user nor Apptainer.
    container "docker.io/nbeck/mfannot@sha256:b71c55d2cc7d008041447631f952bbe4767ad133ee8cedd6ca6f99d08e3a7020"
    // MFannot stops without a name for its user (getpwuid), which Docker's
    // and Podman's user, the host's, has none of in the image: it runs as
    // root there, and its files are handed back to the work folder's owner.
    // Apptainer and Singularity run it as the user, whom they name, and give
    // it the node's /tmp, where MFannot and the programs it calls (RNAfinder,
    // HMMsearchWrapper, HMMsearchCombiner) work, each in /tmp/<program>.<its
    // PID>. Nextflow starts each task in a PID namespace of its own (--pid),
    // where those PIDs are the same from one task to the next: two tasks on a
    // node at once shared their folders, each overwriting and deleting the
    // other's files, and MFannot stopped or wrote a wrong annotation (a gene's
    // introns lost). Their /tmp is the task's folder there. Where TMPDIR is
    // /tmp itself, the pipeline's mount of it (nextflow.config) comes first,
    // and Apptainer skips this one, with a warning.
    containerOptions "${workflow.containerEngine in ['docker', 'podman'] ? '--user 0:0' : workflow.containerEngine in ['apptainer', 'singularity'] ? '-B "$NXF_TASK_WORKDIR:/tmp"' : ''}"

    input:
    // A species' genome, and the name of its mitochondrion in it (<species>_chrM).
    tuple val(meta), path(genome), val(mitochondrion)

    output:
    tuple val(meta), path("${meta.id}.mfannot.new"), emit: masterfile
    tuple val(meta), path("${meta.id}.mfannot.log"), emit: log
    // MFannot prints no version of its own: the image's commit.
    tuple val("${task.process}"), val('mfannot'), eval("echo 104e1c5"), emit: versions_mfannot, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    if (workflow.containerEngine == null) {
        error("MFANNOT: MFannot runs in its container only; use -profile docker, apptainer or singularity, or --mito_annotator none")
    }
    def args = task.ext.args ?: ''
    """
    # MFannot reads its data models from \$HOME/PirModels and RNAfinder's
    # settings from \$HOME/.RNAfinder.cfg, which its image keeps in /.
    export HOME=/
    gzip -cdf ${genome} | awk '/^>/ { keep = (\$1 == ">${mitochondrion}") } keep' > ${meta.id}.chrM.fa
    # MFannot and RNAfinder run as many searches at once as `grep processor
    # /proc/cpuinfo` lists processors, and hmmsearch as many threads as the
    # machine has CPUs: the node's, not the task's. On a node of 96 CPUs, a
    # task of one ran its 56 hmmsearch at once on a 48 kb mitochondrion, each
    # on 96 threads: 8.3 GB against 0.5, and Maestro killed it at its 4 GB,
    # then at the retry's 8. A grep of their own, first on their PATH, lists
    # the task's CPUs, and hands every other search to grep; each hmmsearch
    # has one thread (HMMER_NCPU).
    export HMMER_NCPU=1
    mkdir -p bin
    cat > bin/grep <<'END_GREP'
    #!/bin/sh
    [ "\$*" = "processor /proc/cpuinfo" ] && exec seq -f "processor : %g" ${task.cpus}
    exec /bin/grep "\$@"
    END_GREP
    chmod +x bin/grep
    status=0
    PATH="\$PWD/bin:\$PATH" mfannot ${args} -o ${meta.id}.mfannot.new ${meta.id}.chrM.fa > ${meta.id}.mfannot.log 2>&1 || status=\$?
    # Run as root (Docker, Podman): its files, the work folder's owner's.
    chmod -R a+rX . 2>/dev/null || true
    chown -R "\$(stat -c %u:%g .)" . 2>/dev/null || true
    if [ "\$status" -ne 0 ]; then
        tail -n 20 ${meta.id}.mfannot.log >&2
        exit "\$status"
    fi
    """

    stub:
    """
    printf '>${mitochondrion}\\n     1  ATG\\n' > ${meta.id}.mfannot.new
    touch ${meta.id}.mfannot.log
    """
}
