process CODETTA {
    tag "${meta.id}"
    label 'process_medium'

    // Codetta has no package: plexembler's image holds it (Dockerfile), with
    // HMMER; the run refuses it under conda's profiles (validateCondaSteps).
    container "ghcr.io/js2264/plexembler:${workflow.manifest.version}"

    input:
    // A species' genome, and Codetta's profile HMMs: a database (.hmm), with
    // or without hmmpress's files beside it (.h3f, .h3i, .h3m, .h3p), as
    // Codetta's Pfam-A_enone.hmm; meta.genetic_code, the samplesheet's,
    // checked against the inference.
    tuple val(meta), path(genome)
    path(profiles, stageAs: 'profiles/*')

    output:
    tuple val(meta), path("${meta.id}.genetic_code.tsv")       , emit: table
    tuple val(meta), path("${meta.id}.codetta.genetic_code.out"), emit: inference
    tuple val(meta), path("*.log")                              , emit: log
    tuple val("${task.process}"), val('codetta'), eval('echo "$CODETTA_VERSION"'), emit: versions_codetta, topic: versions
    tuple val("${task.process}"), val('plexembler'), eval("plexembler --version | sed 's/.* //'"), emit: versions_plexembler, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    if (workflow.containerEngine == null) {
        error("CODETTA: Codetta runs in plexembler's image only; use -profile docker, apptainer or singularity")
    }
    def args = task.ext.args ?: ''
    def given = meta.genetic_code ? "-g ${meta.genetic_code}" : ''
    """
    # Codetta reads the profiles, and its lists of families to leave out, from one folder.
    mkdir resources
    ln -s "\$CODETTA_HOME"/resources/*.txt resources/
    ln -s "\$PWD"/profiles/* resources/
    hmm=\$(cd resources && ls *.hmm | head -n 1)
    # A database without hmmpress's files: pressed here.
    if [ ! -e resources/"\$hmm".h3m ]; then
        hmmpress resources/"\$hmm" > /dev/null
    fi
    # hmmscan's threads (Codetta runs it without --cpu).
    export HMMER_NCPU=${task.cpus}
    # The nuclear genome: the organelles (<species>_chrM, chrM2...) have codes of their own.
    gzip -cdf ${genome} | awk '/^>/ { keep = (index(\$1, ">${meta.id}_chrM") != 1) } keep' > nuclear.fa
    codetta nuclear.fa \\
        --resource_directory resources \\
        --profiles "\$hmm" \\
        --inference_output ${meta.id}.codetta.genetic_code.out \\
        ${args}
    plexembler code ${meta.id}.codetta.genetic_code.out -p ${meta.id} -o . ${given}
    """

    stub:
    """
    printf '# Final genetic code inference\\nFFLLSSSSYY??CC?WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG\\n' > ${meta.id}.codetta.genetic_code.out
    printf 'species\\tinferred\\ttable\\tdisagreements\\tgiven\\tverdict\\tused\\n${meta.id}\\tNA\\t1\\tnone\\tNA\\tinferred\\t${meta.genetic_code ?: 1}\\n' > ${meta.id}.genetic_code.tsv
    touch ${meta.id}.plexembler_20260101000000.log
    """
}
