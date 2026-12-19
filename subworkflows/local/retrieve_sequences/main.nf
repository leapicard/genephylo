nextflow.enable.types = true

include { BLAST_BLASTN                    } from '../../../modules/nf-core/blast/blastn/main'
include { BLAST_TBLASTN                   } from '../../../modules/nf-core/blast/tblastn/main'
include { GAWK as FILTER_BLASTEXTRACT     } from '../../../modules/nf-core/gawk/main'
include { BLAST_BLASTDBCMD                } from '../../../modules/nf-core/blast/blastdbcmd/main'
include { SEQKIT_RMDUP                    } from '../../../modules/nf-core/seqkit/rmdup/main'

workflow RETRIEVE_SEQUENCES {

    take:
    ch_fasta: Channel<Tuple>      // query sequences: [ meta, fasta ]
    ch_blastdb: Value<Tuple>      // BLAST database folder: [ meta, db ]
    ch_taxdb: Value<List<Path>>   // [ folder holding taxdb.btd and taxdb.bti ], or [] when species names do not come from taxdb
    val_blast_type: String                  // 'nt' (blastn) or 'aa' (tblastn)
    val_blast_taxids: String?               // comma-separated taxids to restrict the blastn search to (optional)
    val_extract_program: Path               // awk program printing the accession of each BLAST hit, one per line

    main:
    // 1. nucleotide query: blastn; 2. protein query: tblastn
    def ch_blast_out = val_blast_type == 'nt'
        ? BLAST_BLASTN( ch_fasta, ch_blastdb, [], val_blast_taxids, [], ch_taxdb ).txt
        : BLAST_TBLASTN( ch_fasta, ch_blastdb, ch_taxdb ).txt

    // get the accessions of the BLAST hits
    def ch_accessions = FILTER_BLASTEXTRACT (
        ch_blast_out.map { meta, blastres -> tuple(meta, blastres, 'txt') },
        val_extract_program,
        false
    ).output

    // extract the sequences of the hits from the database
    def ch_hits = BLAST_BLASTDBCMD (
        ch_accessions.map { meta, batch_file -> tuple(meta, null, batch_file) },
        ch_blastdb,
        ch_taxdb
    ).fasta

    // remove duplicated sequences
    def ch_uniq = SEQKIT_RMDUP ( ch_hits ).fastx

    emit:
    fasta: Channel<Tuple> = ch_uniq      // unique hit sequences: [ meta, fasta ]
    blast: Channel<Tuple> = ch_blast_out // tabular BLAST results: [ meta, txt ]
}
