nextflow.enable.types = true

include { BLAST_UPDATEBLASTDB                } from '../../../modules/nf-core/blast/updateblastdb/main'
include { BLAST_UPDATEBLASTDB as BLAST_TAXDB } from '../../../modules/nf-core/blast/updateblastdb/main'
include { BLAST_MAKEBLASTDB                  } from '../../../modules/nf-core/blast/makeblastdb/main'

workflow PREPARE_BLASTDB {

    take:
    val_blastdb_option: String     // 'update', 'build' or 'current'
    val_blastdb_update: String?    // name of an NCBI pre-formatted database (update)
    val_blastdb_build: String?     // path to the FASTA for a custom database (build)
    val_blastdb_buildmap: String?  // path to the sequence id -> taxid map (build)
    val_blastdb_dir: String?       // path to an existing database (current)
    val_blastdb_taxdb: String?     // path to a folder holding taxdb.btd and taxdb.bti (optional, downloaded from NCBI otherwise)
    val_blastdb_taxnames: String?  // path to a taxid -> scientific name table (optional); when given, taxdb is not used

    main:
    // BLAST reads the scientific names (sscinames) from taxdb.btd and taxdb.bti: the BLAST modules
    // take the folder holding them as a separate input and link them into the working directory.
    // With a names table, species names do not come from taxdb: it is neither downloaded nor passed on
    def use_taxdb = !val_blastdb_taxnames
    def local_taxdb = use_taxdb && val_blastdb_taxdb
    def current_has_taxdb = val_blastdb_option == 'current' &&
        file(val_blastdb_dir).resolve('taxdb.btd').exists() &&
        file(val_blastdb_dir).resolve('taxdb.bti').exists()
    // an NCBI database is downloaded together with taxdb, into the same folder, unless a local copy is given
    def taxdb_with_db = use_taxdb && !local_taxdb && val_blastdb_option == 'update'

    // 1. download from ncbi databases (update)
    // 2. build custom databases from sequences (build)
    // 3. use existing database (current)
    def db_meta = [ id: "BLASTDB" ]
    def db_names = taxdb_with_db ? "${val_blastdb_update} taxdb" : val_blastdb_update
    def ch_blastdb = val_blastdb_option == 'update'
        ? BLAST_UPDATEBLASTDB( channel.value( tuple( db_meta, db_names ) ) ).db
        : val_blastdb_option == 'build'
            ? BLAST_MAKEBLASTDB(
                channel.value( tuple( db_meta, file(val_blastdb_build, checkIfExists: true) ) ),
                channel.value( file(val_blastdb_buildmap, checkIfExists: true) )
            ).db
            : channel.value( tuple( db_meta, file(val_blastdb_dir, checkIfExists: true) ) )

    // taxdb folder, as a list that is empty with a names table; otherwise the local copy if given,
    // the database folder when it already holds taxdb, or a copy downloaded from NCBI
    def ch_taxdb = !use_taxdb
        ? channel.value( [] )
        : local_taxdb
            ? channel.value( [ file(val_blastdb_taxdb, checkIfExists: true) ] )
            : taxdb_with_db || current_has_taxdb
                ? ch_blastdb.map { _meta, db -> [ db ] }
                : BLAST_TAXDB( channel.value( tuple( [ id: "taxdb" ], 'taxdb' ) ) ).db.map { _meta, taxdb -> [ taxdb ] }

    emit:
    db: Value<Tuple> = ch_blastdb          // BLAST database folder: [ meta, db ]
    taxdb: Value<List<Path>> = ch_taxdb    // [ folder holding taxdb.btd and taxdb.bti ], or [] with a names table
}
