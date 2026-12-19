nextflow.enable.types = true

include { MAFFT_ALIGN as MAFFT_INITIAL } from '../../../modules/nf-core/mafft/align/main'
include { FASTTREE                     } from '../../../modules/nf-core/fasttree/main'

workflow BUILD_GENE_TREE {

    take:
    ch_fasta: Channel<Tuple>  // CDS, one per sequence: [ meta, fasta ]

    main:
    // initial alignment of all the CDS, with no added sequences or profile
    def ch_alignment = MAFFT_INITIAL (
        ch_fasta,
        tuple([:], []),
        tuple([:], []),
        tuple([:], []),
        tuple([:], []),
        tuple([:], []),
        false
    ).fas

    // initial gene tree
    def ch_tree = FASTTREE ( ch_alignment ).phylogeny

    emit:
    tree: Channel<Tuple> = ch_tree   // gene tree: [ meta, nwk ]
}
