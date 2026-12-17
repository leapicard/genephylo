include { BLAST_UPDATEBLASTDB                } from '../../../modules/nf-core/blast/updateblastdb/main'
include { BLAST_UPDATEBLASTDB as BLAST_TAXDB } from '../../../modules/nf-core/blast/updateblastdb/main'
include { BLAST_MAKEBLASTDB                  } from '../../../modules/nf-core/blast/makeblastdb/main'
include { BLASTDB_ADDTAXDB                   } from '../../../modules/local/blastdb/addtaxdb/main'

workflow PREPARE_BLASTDB {

    take:
    val_blastdb_option   // string: 'update', 'build' or 'current'
    val_blastdb_update   // string: name of an NCBI pre-formatted database (update)
    val_blastdb_build    // string: path to the FASTA for a custom database (build)
    val_blastdb_buildmap // string: path to the sequence id -> taxid map (build)
    val_blastdb_dir      // string: path to an existing database (current)
    val_blastdb_taxdb    // string: path to a folder holding taxdb.btd and taxdb.bti (optional, downloaded from NCBI otherwise)
    val_blastdb_taxnames // string: path to a taxid -> scientific name table (optional); when given, taxdb is not used

    main:
    // BLAST reads the scientific names (sscinames) from taxdb.btd/taxdb.bti, which must sit
    // in the database folder: the BLAST modules set BLASTDB to that folder
    def ch_blastdb       = channel.empty() // database ready for BLAST: holds taxdb, or does not need it
    def ch_blastdb_notax = channel.empty() // database that still needs taxdb

    // taxdb is downloaded together with an NCBI database, unless a local copy is given;
    // a custom database never holds it; an existing one may or may not.
    // With a names table, species names do not come from taxdb: it is neither downloaded nor added
    def use_taxdb = !val_blastdb_taxnames
    def current_has_taxdb = val_blastdb_option == 'current' &&
        file(val_blastdb_dir).resolve('taxdb.btd').exists() &&
        file(val_blastdb_dir).resolve('taxdb.bti').exists()
    def needs_taxdb = use_taxdb && (
        val_blastdb_option == 'build' ||
        (val_blastdb_option == 'update' && val_blastdb_taxdb) ||
        (val_blastdb_option == 'current' && !current_has_taxdb)
    )

    // 1. download from ncbi databases (update)
    if (val_blastdb_option == 'update') {
        // without a local taxdb, download it with the database, into the same folder
        def db_names = use_taxdb && !needs_taxdb ? "${val_blastdb_update} taxdb" : val_blastdb_update
        BLAST_UPDATEBLASTDB( channel.of( tuple( [ id: "BLASTDB" ], db_names ) ) )
        if (needs_taxdb) {
            ch_blastdb_notax = BLAST_UPDATEBLASTDB.out.db
        } else {
            ch_blastdb = BLAST_UPDATEBLASTDB.out.db
        }
    }
    // 2. build custom databases from sequences (build)
    else if (val_blastdb_option == 'build') {
        def ch_blastdb_in = channel
            .fromPath(val_blastdb_build, checkIfExists: true)
            .map { dbpath -> tuple( [ id: "BLASTDB" ], file(dbpath) ) }
        def ch_taxmap = channel.value(file(val_blastdb_buildmap, checkIfExists: true))
        BLAST_MAKEBLASTDB( ch_blastdb_in, ch_taxmap )
        if (needs_taxdb) {
            ch_blastdb_notax = BLAST_MAKEBLASTDB.out.db
        } else {
            ch_blastdb = BLAST_MAKEBLASTDB.out.db
        }
    }
    // 3. use existing database (current)
    else if (val_blastdb_option == 'current') {
        def ch_current = channel.of( tuple( [ id: "BLASTDB" ], file(val_blastdb_dir, checkIfExists: true) ) )
        if (needs_taxdb) {
            ch_blastdb_notax = ch_current
        } else {
            ch_blastdb = ch_current
        }
    }

    // add taxdb to a database that lacks it: the local copy if given, otherwise downloaded from NCBI
    if (needs_taxdb) {
        def ch_taxdb = channel.empty()
        if (val_blastdb_taxdb) {
            ch_taxdb = channel.value(file(val_blastdb_taxdb, checkIfExists: true))
        } else {
            BLAST_TAXDB( channel.of( tuple( [ id: "taxdb" ], 'taxdb' ) ) )
            ch_taxdb = BLAST_TAXDB.out.db.map { _meta, taxdb -> taxdb }.first()
        }
        BLASTDB_ADDTAXDB( ch_blastdb_notax, ch_taxdb )
        ch_blastdb = BLASTDB_ADDTAXDB.out.db
    }

    emit:
    db = ch_blastdb // channel: [ val(meta), path(db) ]
}
