nextflow.enable.types = true

include { MAFFT_ALIGN as MAFFT_FINAL } from '../../../modules/nf-core/mafft/align/main'
include { MACSE_REFINEALIGNMENT      } from '../../../modules/nf-core/macse/refinealignment/main'
include { IQTREE                     } from '../../../modules/nf-core/iqtree/main'

workflow INFER_PHYLOGENY {

    take:
    ch_fasta: Channel<Tuple>  // CDS of the selected isoforms, one per species: [ meta, fasta ]

    main:
    // final alignment of the CDS, with no added sequences or profile
    def ch_mafft = MAFFT_FINAL (
        ch_fasta,
        tuple([:], []),
        tuple([:], []),
        tuple([:], []),
        tuple([:], []),
        tuple([:], []),
        false
    ).fas

    // codon-aware refinement of the alignment
    def ch_alignment = MACSE_REFINEALIGNMENT ( ch_mafft ).nt

    // final phylogeny, with no starting tree or other optional inputs
    def ch_tree = IQTREE (
        ch_alignment.map { meta, alignment -> tuple(meta, alignment, []) },
        [], [], [], [], [], [], [], [], [], [], [], []
    ).phylogeny

    emit:
    alignment: Channel<Tuple> = ch_alignment  // codon-aware alignment, in nucleotides: [ meta, fas ]
    tree: Channel<Tuple>      = ch_tree       // final phylogeny: [ meta, treefile ]
}
