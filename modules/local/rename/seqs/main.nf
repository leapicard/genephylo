process RENAME_SEQS {
    tag "${meta.id}"
    label 'process_single'

    // python only: rename_seqs.py (bin/) relies on the standard library alone
    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a3/a3afdbbeb3c6f212ac595eca51a566b047a7bab2c50783955d3aac0d55fa683b/data' :
        'community.wave.seqera.io/library/python:3.10.4--b5b45c494792cf95' }"

    input:
    tuple val(meta), path(fasta), path(blast_table)
    path(taxnames)

    output:
    tuple val(meta), path("*_filtered.fasta")   , emit: fasta
    tuple val(meta), path("*_speciescodes.txt") , emit: txt
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), topic: versions, emit: versions_python

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def taxnames_arg = taxnames ? "--taxnames \"${taxnames}\"" : ''
    """
    rename_seqs.py \\
        --blast "${blast_table}" \\
        --input "${fasta}" \\
        --prefix "${prefix}" \\
        ${taxnames_arg}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_filtered.fasta
    touch ${prefix}_speciescodes.txt
    """
}
