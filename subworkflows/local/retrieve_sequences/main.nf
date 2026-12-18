include { BLAST_BLASTN                    } from '../../../modules/nf-core/blast/blastn/main'
include { BLAST_TBLASTN                   } from '../../../modules/nf-core/blast/tblastn/main'
include { GAWK as FILTER_BLASTEXTRACT     } from '../../../modules/nf-core/gawk/main'
include { BLAST_BLASTDBCMD                } from '../../../modules/nf-core/blast/blastdbcmd/main'
include { SEQKIT_RMDUP                    } from '../../../modules/nf-core/seqkit/rmdup/main'

workflow RETRIEVE_SEQUENCES {

    take:
    ch_fasta             // channel: [ val(meta), path(fasta) ]
    ch_blastdb           // channel: [ val(meta), path(db) ]
    val_blast_type       // string: 'nt' (blastn) or 'aa' (tblastn)
    val_blast_taxids     // string: comma-separated taxids to restrict the blastn search to (optional)
    val_extract_program  // file: awk program printing the accession of each BLAST hit, one per line

    main:
    def ch_blastdb_value = ch_blastdb.first()
    def ch_blast_out     = channel.empty()

    // 1. nucleotide query: blastn
    if (val_blast_type == 'nt') {
        BLAST_BLASTN( ch_fasta, ch_blastdb_value, [], val_blast_taxids, [] )
        ch_blast_out = BLAST_BLASTN.out.txt
    }
    // 2. protein query: tblastn
    else if (val_blast_type == 'aa') {
        BLAST_TBLASTN( ch_fasta, ch_blastdb_value )
        ch_blast_out = BLAST_TBLASTN.out.txt
    }

    // get the accessions of the BLAST hits
    FILTER_BLASTEXTRACT (
        ch_blast_out.map { meta, blastres -> tuple(meta, blastres, 'txt') },
        val_extract_program,
        false
    )

    // extract the sequences of the hits from the database
    BLAST_BLASTDBCMD (
        FILTER_BLASTEXTRACT.out.output.map { meta, batch_file -> tuple(meta, null, batch_file) },
        ch_blastdb_value
    )

    // remove duplicated sequences
    SEQKIT_RMDUP ( BLAST_BLASTDBCMD.out.fasta )

    emit:
    fasta = SEQKIT_RMDUP.out.fastx // channel: [ val(meta), path(fasta) ]
    blast = ch_blast_out           // channel: [ val(meta), path(txt) ]
}
