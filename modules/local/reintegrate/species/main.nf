process REINTEGRATE_SPECIES {
    tag "${meta.id}"
    label 'process_single'

    // missing_species.py (bin/) reads and writes the trees with the newick library
    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/aa/aaeafa5f99898cc1b41777bfed07006f0c64f4597acddb8d9552926054e975d2/data' :
        'community.wave.seqera.io/library/python_newick:f842e1918c19151d' }"

    input:
    tuple val(meta), path(tree), path(ids), path(species_tree)

    output:
    tuple val(meta), path("*_reintegrated_ids.txt"), emit: ids
    tuple val(meta), path("*_reintegrated.log")    , emit: log
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), topic: versions, emit: versions_python
    tuple val("${task.process}"), val('newick'), eval("python3 -c 'import newick; print(newick.__version__)'"), topic: versions, emit: versions_newick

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
