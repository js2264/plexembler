process OMARK {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/omark:0.5.0--pyhdfd78af_0' :
        'biocontainers/omark:0.5.0--pyhdfd78af_0' }"

    input:
    // A species' proteins, and OMAmer's database (LUCA.h5).
    tuple val(meta), path(proteins)
    path(database)

    output:
    tuple val(meta), path("${meta.id}.omamer")   , emit: omamer
    tuple val(meta), path("${meta.id}.omark.sum"), emit: summary
    tuple val(meta), path("${meta.id}_omark")    , emit: results
    tuple val("${task.process}"), val('omark'), eval("python -c 'from importlib.metadata import version; print(version(\"omark\"))'"), emit: versions_omark, topic: versions
    tuple val("${task.process}"), val('omamer'), eval("python -c 'from importlib.metadata import version; print(version(\"omamer\"))'"), emit: versions_omamer, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def args2 = task.ext.args2 ?: ''
    // OMAmer's threads: 4 at most.
    def threads = Math.min(task.cpus as int, 4)
    """
    gzip -cdf ${proteins} > proteins.faa
    # Each gene's proteins on a line (<gene>-T1;<gene>-T2): OMArk counts a gene once.
    grep '^>' proteins.faa \\
        | sed 's/^>//; s/[[:space:]].*//' \\
        | awk '{ gene = \$1; sub(/-T[0-9]+\$/, "", gene); isoforms[gene] = (gene in isoforms) ? isoforms[gene] ";" \$1 : \$1 }
               END { for (gene in isoforms) print isoforms[gene] }' > isoforms.txt
    omamer search --db ${database} --query proteins.faa --out ${meta.id}.omamer --nthreads ${threads} ${args}
    # NCBI's taxonomy, which OMArk names clades with: ete3 downloads it here.
    omark -f ${meta.id}.omamer -d ${database} -o ${meta.id}_omark -of proteins.faa -i isoforms.txt -e taxa.sqlite ${args2}
    cp ${meta.id}_omark/*.sum ${meta.id}.omark.sum
    """

    stub:
    """
    touch ${meta.id}.omamer ${meta.id}.omark.sum
    mkdir ${meta.id}_omark
    """
}
