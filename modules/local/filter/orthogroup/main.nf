process FILTER_ORTHOGROUP {
    tag "${meta.id}"
    label 'process_single'

    // select_orthogroup.py (bin/) reads and writes the trees with the newick library
    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/aa/aaeafa5f99898cc1b41777bfed07006f0c64f4597acddb8d9552926054e975d2/data' :
        'community.wave.seqera.io/library/python_newick:f842e1918c19151d' }"

    input:
    tuple val(meta), path(nhx), path(hits)

    output:
    tuple val(meta), path("*_orthogroup_ids.txt"), emit: ids
    tuple val(meta), path("*_orthogroup.log")    , emit: log
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), topic: versions, emit: versions_python
    tuple val("${task.process}"), val('newick'), eval("python3 -c 'import newick; print(newick.__version__)'"), topic: versions, emit: versions_newick

    script:
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    select_orthogroup.py \\
        ${nhx} \\
        --hits ${hits} \\
        --output ${prefix}_orthogroup_ids.txt \\
        --log ${prefix}_orthogroup.log \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_orthogroup_ids.txt
    touch ${prefix}_orthogroup.log
    """
}
