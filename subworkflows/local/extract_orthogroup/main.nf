nextflow.enable.types = true

include { TREERECS          } from '../../../modules/nf-core/treerecs/main'
include { FILTER_ORTHOGROUP } from '../../../modules/local/filter/orthogroup/main'
include { SEQKIT_GREP       } from '../../../modules/nf-core/seqkit/grep/main'

workflow EXTRACT_ORTHOGROUP {

    take:
    ch_tree: Channel<Tuple>    // gene tree: [ meta, nwk ]
    ch_fasta: Channel<Tuple>   // CDS, one per sequence: [ meta, fasta ]
    val_species_tree: Path     // species tree, with leaves named by species code

    main:
    // reconcile the gene tree with the species tree to place duplications and find the orthogroups
    def ch_rectree = TREERECS ( ch_tree.map { meta, tree -> tuple(meta, tree, val_species_tree) } ).rectree

    // ids of the sequences in the orthogroup of the gene of interest
    def ch_ids = FILTER_ORTHOGROUP ( ch_rectree ).ids

    // match the CDS of each gene with its orthogroup ids: typed channels can only join records
    def ch_grep_in = ch_fasta
        .map { meta, fasta -> record(id: meta.id, meta: meta, fasta: fasta) }
        .join( ch_ids.map { meta, ids -> record(id: meta.id, ids: ids) }, by: 'id' )

    // keep the CDS of the orthogroup
    def ch_orthogroup = SEQKIT_GREP (
        ch_grep_in.map { r -> tuple(r.meta, r.fasta) },
        ch_grep_in.map { r -> r.ids },
        'fa'
    ).filter

    emit:
    fasta: Channel<Tuple> = ch_orthogroup  // CDS of the orthogroup: [ meta, fa ]
}
