process REINTEGRATE_SPECIES {
    tag "${meta.id}"
    label 'process_single'

    // python only: missing_species.py (bin/) relies on the standard library alone
    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a3/a3afdbbeb3c6f212ac595eca51a566b047a7bab2c50783955d3aac0d55fa683b/data' :
        'community.wave.seqera.io/library/python:3.10.4--b5b45c494792cf95' }"

    input:
    tuple val(meta), path(tree), path(ids), path(species_tree)

    output:
    tuple val(meta), path("*_reintegrated_ids.txt"), emit: ids
    tuple val(meta), path("*_reintegrated.log")    , emit: log
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), topic: versions, emit: versions_python

    script:
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    missing_species.py reintegrate \\
        --tree ${tree} \\
        --ids ${ids} \\
        --species-tree ${species_tree} \\
        --output ${prefix}_reintegrated_ids.txt \\
        --log ${prefix}_reintegrated.log \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_reintegrated_ids.txt
    touch ${prefix}_reintegrated.log
    """
}
