nextflow.enable.types = true

include { PRUNE_GENETREE      } from '../../../modules/local/prune/genetree/main'
include { TREERECS            } from '../../../modules/nf-core/treerecs/main'
include { FILTER_ORTHOGROUP   } from '../../../modules/local/filter/orthogroup/main'
include { REINTEGRATE_SPECIES } from '../../../modules/local/reintegrate/species/main'
include { SEQKIT_GREP         } from '../../../modules/nf-core/seqkit/grep/main'

workflow EXTRACT_ORTHOGROUP {

    take:
    ch_tree: Channel<Tuple>           // gene tree: [ meta, nwk ]
    ch_fasta: Channel<Tuple>          // CDS, one per sequence: [ meta, fasta ]
    ch_hits: Channel<Tuple>           // tabular BLAST results of the seed, best hit first: [ meta, txt ]
    val_species_tree: Path            // species tree, with leaves named by species code
    val_skip_missing_species: Boolean // do not add back the sequences of species missing from the species tree

    main:
    // Treerecs stops on a sequence whose species is not in the species tree: remove these sequences from the gene tree
    def ch_pruned = PRUNE_GENETREE ( ch_tree.map { meta, tree -> tuple(meta, tree, val_species_tree) } ).tree

    // reconcile the gene tree with the species tree to place duplications and find the orthogroups;
    // the NHX output ("-O nhx" in ext.args) flags the duplication nodes
    def ch_nhx = TREERECS ( ch_pruned.map { meta, tree -> tuple(meta, tree, val_species_tree) } ).nhx

    // ids of the sequences in the orthogroup of the gene of the best BLAST hit; typed channels can only join records
    def ch_orthogroup_ids = FILTER_ORTHOGROUP (
        ch_nhx
            .map { meta, nhx -> record(id: meta.id, meta: meta, nhx: nhx) }
            .join( ch_hits.map { meta, hits -> record(id: meta.id, hits: hits) }, by: 'id' )
            .map { r -> tuple(r.meta, r.nhx, r.hits) }
    ).ids

    // add back the sequences of the missing species that the full gene tree places within the orthogroup;
    // typed channels can only join records
    def ch_ids = val_skip_missing_species
        ? ch_orthogroup_ids
        : REINTEGRATE_SPECIES (
            ch_tree
                .map { meta, tree -> record(id: meta.id, meta: meta, tree: tree) }
                .join( ch_orthogroup_ids.map { meta, ids -> record(id: meta.id, ids: ids) }, by: 'id' )
                .map { r -> tuple(r.meta, r.tree, r.ids, val_species_tree) }
        ).ids

    // match the CDS of each gene with its orthogroup ids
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
