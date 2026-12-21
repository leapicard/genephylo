process PRUNE_GENETREE {
    tag "${meta.id}"
    label 'process_single'

    // python only: missing_species.py (bin/) relies on the standard library alone
    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a3/a3afdbbeb3c6f212ac595eca51a566b047a7bab2c50783955d3aac0d55fa683b/data' :
        'community.wave.seqera.io/library/python:3.10.4--b5b45c494792cf95' }"

    input:
    tuple val(meta), path(tree), path(species_tree)

    output:
    tuple val(meta), path("*_pruned.nwk"), emit: tree
    tuple val(meta), path("*_pruned.log"), emit: log
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), topic: versions, emit: versions_python

    script:
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    missing_species.py prune \\
        --tree ${tree} \\
        --species-tree ${species_tree} \\
        --output ${prefix}_pruned.nwk \\
        --log ${prefix}_pruned.log \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_pruned.nwk
    touch ${prefix}_pruned.log
    """
}
