process BLASTDB_ADDTAXDB {
    tag "${meta.id}"
    label 'process_single'

    // same container as BLAST_MAKEBLASTDB: the script only needs a shell, and BLAST reports the version
    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0c/0c86cbb145786bf5c24ea7fb13448da5f7d5cd124fd4403c1da5bc8fc60c2588/data' :
        'community.wave.seqera.io/library/blast:2.17.0--d4fb881691596759' }"

    input:
    tuple val(meta), path(db, stageAs: 'db_in')
    path(taxdb, stageAs: 'taxdb_in')

    output:
    tuple val(meta), path("${prefix}"), emit: db
    tuple val("${task.process}"), val('blast'), eval("blastdbcmd -version 2>&1 | sed -n 's/^blastdbcmd: //p'"), topic: versions, emit: versions_blast

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    # BLAST only finds taxdb.btd/taxdb.bti in \$BLASTDB (the database folder) or in the working directory
    if [ ! -s taxdb_in/taxdb.btd ] || [ ! -s taxdb_in/taxdb.bti ]; then
        echo "ERROR: taxdb.btd and taxdb.bti not found in '${taxdb}'." >&2
        echo "Download https://ftp.ncbi.nlm.nih.gov/blast/db/taxdb.tar.gz, extract it into a folder and pass that folder with --blastdb_taxdb." >&2
        exit 1
    fi

    mkdir ${prefix}

    # link the database files, so that a large database is not copied
    for f in db_in/*; do
        case "\$(basename "\$f")" in
            taxdb.bt?) ;;
            *) ln -s "\$(readlink -f "\$f")" ${prefix}/ ;;
        esac
    done

    # copy the taxdb files, which are small
    cp -L taxdb_in/taxdb.btd taxdb_in/taxdb.bti ${prefix}/
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir ${prefix}
    touch ${prefix}/taxdb.btd
    touch ${prefix}/taxdb.bti
    """
}
