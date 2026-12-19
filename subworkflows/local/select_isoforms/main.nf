nextflow.enable.types = true

include { SEQKIT_TRANSLATE                  } from '../../../modules/nf-core/seqkit/translate/main'
include { GAWK as ISOSEL_BUILDMAP           } from '../../../modules/nf-core/gawk/main'
include { ISOSEL                            } from '../../../modules/nf-core/isosel/main'
include { SEQKIT_SEQ as ISOSEL_IDS          } from '../../../modules/nf-core/seqkit/seq/main'
include { SEQKIT_GREP as SEQKIT_GREP_ISOSEL } from '../../../modules/nf-core/seqkit/grep/main'

workflow SELECT_ISOFORMS {

    take:
    ch_fasta: Channel<Tuple>       // orthogroup CDS, named SPECIES|GENE|ACCESSION: [ meta, fasta ]
    val_buildmap_program: Path     // awk program mapping each sequence to its species

    main:
    // IsoSel works on proteins: translate the orthogroup CDS
    def ch_protein = SEQKIT_TRANSLATE ( ch_fasta ).fastx

    // map each sequence to its species (first field of SPECIES|GENE|ACCESSION)
    def ch_isoforms = ISOSEL_BUILDMAP (
        ch_fasta.map { meta, fasta -> tuple(meta, fasta, 'tsv') },
        val_buildmap_program,
        false
    ).output

    // keep the best-aligned sequence of each species; typed channels can only join records
    def ch_isosel_in = ch_protein
        .map { meta, protein -> record(id: meta.id, meta: meta, protein: protein) }
        .join( ch_isoforms.map { meta, isoforms -> record(id: meta.id, isoforms: isoforms) }, by: 'id' )
        .map { r -> tuple(r.meta, r.protein, r.isoforms) }
    def ch_selected = ISOSEL ( ch_isosel_in ).filtered_fasta

    // ids of the selected sequences
    def ch_ids = ISOSEL_IDS ( ch_selected ).fastx

    // extract the CDS of the selected sequences
    def ch_grep_in = ch_fasta
        .map { meta, fasta -> record(id: meta.id, meta: meta, fasta: fasta) }
        .join( ch_ids.map { meta, ids -> record(id: meta.id, ids: ids) }, by: 'id' )
    def ch_cds = SEQKIT_GREP_ISOSEL (
        ch_grep_in.map { r -> tuple(r.meta, r.fasta) },
        ch_grep_in.map { r -> r.ids },
        'fa'
    ).filter

    emit:
    fasta: Channel<Tuple> = ch_cds   // CDS of the selected isoforms, one per species: [ meta, fa ]
}
