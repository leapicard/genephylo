/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
		IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// BLAST DATABASE
include { PREPARE_BLASTDB } from '../subworkflows/local/prepare_blastdb/main'

// INITIAL SEQUENCE RETRIEVAL
include { BLAST_BLASTN } from '../modules/nf-core/blast/blastn/main'
include { BLAST_TBLASTN } from '../modules/nf-core/blast/tblastn/main'
include { GAWK as FILTER_BLASTEXTRACT } from '../modules/nf-core/gawk/main'
include { BLAST_BLASTDBCMD } from '../modules/nf-core/blast/blastdbcmd/main'
include { SEQKIT_RMDUP } from '../modules/nf-core/seqkit/rmdup/main'
include { RENAME_SEQS } from '../modules/local/rename/seqs/main'

// INITIAL ALIGNMENT AND TREE
include { TD2_LONGORFS } from '../modules/nf-core/td2/longorfs/main'
include { GAWK as FILTER_CLEANORFS } from '../modules/nf-core/gawk/main'
include { MAFFT_ALIGN as MAFFT_INITIAL } from '../modules/nf-core/mafft/align/main'
include { FASTTREE } from '../modules/nf-core/fasttree/main'

// DUPLICATION AND ISOFORMS
include { TREERECS } from '../modules/nf-core/treerecs/main'
include { FILTER_ORTHOGROUP } from '../modules/local/filter/orthogroup/main'
include { SEQKIT_GREP } from '../modules/nf-core/seqkit/grep/main'
include { SEQKIT_TRANSLATE } from '../modules/nf-core/seqkit/translate/main'
include { GAWK as ISOSEL_BUILDMAP } from '../modules/nf-core/gawk/main'
include { ISOSEL } from '../modules/nf-core/isosel/main'
include { SEQKIT_SEQ as ISOSEL_IDS } from '../modules/nf-core/seqkit/seq/main'
include { SEQKIT_GREP as SEQKIT_GREP_ISOSEL } from '../modules/nf-core/seqkit/grep/main'

// FINAL ALIGNMENT AND TREE
include { MAFFT_ALIGN as MAFFT_FINAL } from '../modules/nf-core/mafft/align/main'
include { MACSE_REFINEALIGNMENT } from '../modules/nf-core/macse/refinealignment/main'
include { IQTREE } from '../modules/nf-core/iqtree/main'

// REPORTING
include { SEQKIT_STATS } from '../modules/nf-core/seqkit/stats/main'
include { MULTIQC } from '../modules/nf-core/multiqc/main'

// PIPELINE
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_genephylo_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
		RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow GENEPHYLO {

	take:
	ch_samplesheet              // channel: samplesheet read in from --input
	multiqc_config              // string: path to a custom MultiQC config (optional)
	multiqc_logo                // string: path to a custom MultiQC logo (optional)
	multiqc_methods_description // string: path to a custom methods description (optional)

	main:

	ch_versions = channel.empty()
	ch_multiqc_files = channel.empty()

	//
	// SUBWORKFLOW: build BLAST database for subsequent analyses (3 options)
	//

	PREPARE_BLASTDB (
		params.blastdb_option,
		params.blastdb_update,
		params.blastdb_build,
		params.blastdb_buildmap,
		params.blastdb_dir,
		params.blastdb_taxdb,
		params.blastdb_taxnames
	)
	ch_blastdb = PREPARE_BLASTDB.out.db

	//
	// SUBWORKFLOW: run BLAST on target sequences (2 options)
	//

	ch_blast_in = ch_samplesheet.map { meta, fasta -> tuple(meta, file(fasta)) }
	ch_blastdb_in = ch_blastdb.first()
	ch_blast_out = channel.empty()

	// 1. nt sequence: blastn
	if ( params.blast_type == 'nt' ) {

		BLAST_BLASTN( ch_blast_in, ch_blastdb_in, [], params.blast_taxids, [] )
		ch_blast_out = BLAST_BLASTN.out.txt

	}
	// 2. aa sequence: tblastn
	else if ( params.blast_type == 'aa' ) {

		BLAST_TBLASTN( ch_blast_in, ch_blastdb_in )
		ch_blast_out = BLAST_TBLASTN.out.txt

	}

	// get the first column of the blast results file
	FILTER_BLASTEXTRACT (
		ch_blast_out.map { meta, blastres -> tuple(meta, blastres, 'txt') },
		file("${projectDir}/assets/awk/blastextract.awk", checkIfExists: true),
		false
	)
	ch_accessions_out = FILTER_BLASTEXTRACT.out.output

	ch_extract_in = ch_accessions_out.map { meta, batch_file ->
		tuple(meta, null, batch_file)
	}

	BLAST_BLASTDBCMD(ch_extract_in, ch_blastdb_in)
	ch_extract_out = BLAST_BLASTDBCMD.out.fasta

	SEQKIT_RMDUP(ch_extract_out)
	ch_rmdup = SEQKIT_RMDUP.out.fastx

	// rename sequences as SPECIES|GENE|ACCESSION, with the scientific names BLAST read from taxdb,
	// or from the --blastdb_taxnames table when given
	ch_taxnames = params.blastdb_taxnames
		? channel.value(file(params.blastdb_taxnames, checkIfExists: true))
		: channel.value([])
	RENAME_SEQS( ch_rmdup.join(ch_blast_out), ch_taxnames )

	ch_orf_in = RENAME_SEQS.out.fasta

	TD2_LONGORFS(ch_orf_in, [ [:], [], [] ], [ [:], [] ])

	// keep only the CDS file (longest_orfs.cds) from the TD2.LongOrfs outputs
	ch_orf_cds = TD2_LONGORFS.out.orfs
		.map { meta, files -> tuple(meta, files.find { file -> file.name.endsWith('.cds') }) }

	// keep the longest ORF for each sequence and clean the sequence ids
	FILTER_CLEANORFS (
		ch_orf_cds.map { meta, cds -> tuple(meta, cds, 'fasta') },
		file("${projectDir}/assets/awk/cleanorfs.awk", checkIfExists: true),
		false
	)
	ch_aln_in = FILTER_CLEANORFS.out.output

	//
	// SUBWORKFLOW: phylo
	//

	// build initial alignment
	MAFFT_INITIAL (
		ch_aln_in, [ [:], [] ], [ [:], [] ], [ [:], [] ], [ [:], [] ], [ [:], [] ], false
		)

	ch_mafft_out = MAFFT_INITIAL.out.fas

	// build initial phylogenetic tree
	FASTTREE ( ch_mafft_out )

	ch_fasttree_out = FASTTREE.out.phylogeny
	ch_treerecs_in = ch_fasttree_out.map { meta, tree ->
		tuple(meta, tree, params.species_tree)
	}

	// tree reconciliation to identify orthogroups

	TREERECS ( ch_treerecs_in )

	ch_treerecs_out = TREERECS.out.rectree

	// extract the orthogroup for the gene of interest

	FILTER_ORTHOGROUP ( ch_treerecs_out )

	ch_grep_in = ch_aln_in
		.join(FILTER_ORTHOGROUP.out.ids)
		.multiMap { meta, fasta, ids ->
			sequence: tuple(meta, fasta)
			pattern:  ids
		}

	SEQKIT_GREP ( ch_grep_in.sequence, ch_grep_in.pattern, 'fa' )

	ch_orthogroup_out = SEQKIT_GREP.out.filter

	// isoform selection: keep the best-aligned sequence of each species with IsoSel

	// IsoSel works on proteins: translate the orthogroup CDS
	SEQKIT_TRANSLATE ( ch_orthogroup_out )

	// map each sequence to its species (first field of SPECIES|GENE|ACCESSION)
	ISOSEL_BUILDMAP (
		ch_orthogroup_out.map { meta, fasta -> tuple(meta, fasta, 'tsv') },
		file("${projectDir}/assets/awk/isosel_buildmap.awk", checkIfExists: true),
		false
	)

	ch_isosel_in = SEQKIT_TRANSLATE.out.fastx
		.join(ISOSEL_BUILDMAP.out.output)

	ISOSEL ( ch_isosel_in )

	// get the ids of the selected sequences and extract their CDS
	ISOSEL_IDS ( ISOSEL.out.filtered_fasta )

	ch_grep_isosel_in = ch_orthogroup_out
		.join(ISOSEL_IDS.out.fastx)
		.multiMap { meta, fasta, ids ->
			sequence: tuple(meta, fasta)
			pattern:  ids
		}

	SEQKIT_GREP_ISOSEL ( ch_grep_isosel_in.sequence, ch_grep_isosel_in.pattern, 'fa' )

	ch_isosel_out = SEQKIT_GREP_ISOSEL.out.filter

	MAFFT_FINAL (
		ch_isosel_out, [ [:], [] ], [ [:], [] ], [ [:], [] ], [ [:], [] ], [ [:], [] ], false
		)

	ch_macse_in = MAFFT_FINAL.out.fas

	MACSE_REFINEALIGNMENT ( ch_macse_in )

	ch_macse_out = MACSE_REFINEALIGNMENT.out.nt

	ch_iqtree_in = ch_macse_out
		.map { meta, alignment -> tuple(meta, alignment, []) }

	IQTREE (
	 	ch_iqtree_in, [], [], [], [], [], [], [], [], [], [], [], []
	 	)

	//
	// MODULE: number and length of the sequences kept at each step, one table per gene
	//
	ch_seqkit_stats_in = ch_rmdup
		.mix(
			RENAME_SEQS.out.fasta,
			ch_aln_in,
			ch_orthogroup_out,
			ch_isosel_out,
			ch_macse_out
		)
		.groupTuple()
		.map { meta, fastas -> tuple(meta, fastas.sort { fasta -> fasta.name }) }

	SEQKIT_STATS ( ch_seqkit_stats_in )

	ch_multiqc_files = ch_multiqc_files.mix(SEQKIT_STATS.out.stats.map { _meta, stats -> stats })

	// if ( params.tree_tool == "iqtree" ) {

	// }
	// else if ( params.tree_tool == "fasttree" ) {
	// 	ch_fasttree_in = ch_mafft_out.map { meta, alignment -> alignment }
	// }

    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name: 'nf_core_'  +  'genephylo_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

	//
	// MODULE: MultiQC
	//
	ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
	def ch_summary_params = paramsSummaryMap(parameters_schema: "nextflow_schema.json")
	def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
	ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
	def ch_multiqc_custom_methods_description = multiqc_methods_description
		? file(multiqc_methods_description, checkIfExists: true)
		: file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
	def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
	ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))

	MULTIQC (
		ch_multiqc_files.flatten().collect().map { files ->
			[
				[ id: 'genephylo' ],
				files,
				multiqc_config
					? file(multiqc_config, checkIfExists: true)
					: file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
				multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
				[],
				[],
			]
		}
	)

	emit:
	multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
	versions       = ch_versions.toList()                 // channel: [ path(versions.yml) ]

}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
		THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
