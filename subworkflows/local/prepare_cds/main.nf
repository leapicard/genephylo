nextflow.enable.types = true

include { RENAME_SEQS                 } from '../../../modules/local/rename/seqs/main'
include { TD2_LONGORFS                } from '../../../modules/nf-core/td2/longorfs/main'
include { GAWK as FILTER_CLEANORFS    } from '../../../modules/nf-core/gawk/main'

workflow PREPARE_CDS {

    take:
    ch_hits: Channel<Tuple>         // unique hit sequences and their tabular BLAST results: [ meta, fasta, txt ]
    ch_taxnames: Value<List<Path>>  // [ taxid -> scientific name table ], or [] when species names come from taxdb
    val_cleanorfs_program: Path     // awk program keeping the longest ORF of each sequence and cleaning its id
    val_min_orf_length: Integer     // minimum ORF length, in amino acids

    main:
    // rename sequences as SPECIES|GENE|ACCESSION, with the scientific names BLAST read from taxdb,
    // or from the taxid -> scientific name table when given
    def ch_renamed = RENAME_SEQS( ch_hits, ch_taxnames ).fasta

    // find the open reading frames, and keep only the CDS file (longest_orfs.cds) from the TD2.LongOrfs outputs
    // the same minimum for ORFs in long and short transcripts (--min-length and --absolute-min-length)
    def ch_orf_cds = TD2_LONGORFS( ch_renamed, tuple([:], val_min_orf_length, val_min_orf_length), tuple([:], []) ).orfs
        .map { meta, files -> tuple(meta, files.find { orf_file -> orf_file.name.endsWith('.cds') }) }

    // keep the longest ORF for each sequence and clean the sequence ids
    def ch_cds = FILTER_CLEANORFS (
        ch_orf_cds.map { meta, cds -> tuple(meta, cds, 'fasta') },
        val_cleanorfs_program,
        false
    ).output

    emit:
    fasta: Channel<Tuple> = ch_cds       // CDS, one per sequence: [ meta, fasta ]
    renamed: Channel<Tuple> = ch_renamed // hit sequences renamed SPECIES|GENE|ACCESSION: [ meta, fasta ]
}
