# nf-core/genephylo: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.0.0dev - [unreleased<!-- TODO nf-core: replace with date on release -->]

Initial release of nf-core/genephylo, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- [#10](https://github.com/nf-core/genephylo/pull/10) - Build the ETE3 taxonomy database only once per run, and add `--taxdump` to provide the NCBI taxdump locally (@charles-plessy)
- [#20](https://github.com/nf-core/genephylo/pull/20) - Local module to clean FASTA headers after the initial MAFFT alignment (@leapicard)
- [#22](https://github.com/nf-core/genephylo/pull/22) - Local gawk module to select the longest ORF and rename sequences (replacing `TD2_PREDICT`); FastTree and TreeRecs added to the pipeline (@leapicard)
- [#23](https://github.com/nf-core/genephylo/pull/23) - Orthogroup separation, selection and extraction; realignment with MAFFT, final codon-aware alignment with MACSE and final phylogeny with IQ-TREE (@leapicard)
- MultiQC report restored, with the software versions, the run parameters and the number and length of the sequences kept at each step for each gene (`seqkit stats`) (@leapicard)
- `--blastdb_taxdb` to give a local copy of NCBI's BLAST `taxdb` (@leapicard)
- `--blastdb_taxnames` to name species from a taxid/scientific name table instead of `taxdb`, which is then not used; the test profile uses it, so it no longer downloads `taxdb` (@leapicard)
- Isoform selection with IsoSel after orthogroup extraction: the orthogroup is translated with SeqKit, and IsoSel keeps the best-aligned sequence of each species before the final MAFFT alignment (@leapicard)

### `Changed`

- [#24](https://github.com/nf-core/genephylo/pull/24) - ETE modules report their version in the software versions report and use the Singularity image with Apptainer (@pmuskusv)
- [#29](https://github.com/nf-core/genephylo/pull/29) - BLAST database preparation moved into the local subworkflow `PREPARE_BLASTDB` (@pmuskusv)
- BLAST search, hit sequence extraction and deduplication moved into the local subworkflow `RETRIEVE_SEQUENCES`, which takes the search type, taxids and accession-extraction awk program as inputs (@leapicard)
- Local gawk modules `FILTER_BLASTEXTRACT` and `FILTER_CLEANORFS` replaced by the nf-core `GAWK` module, with their programs in `assets/awk/` (@leapicard)
- Species names now come from BLAST's `taxdb` (`-outfmt '6 sseqid staxids sscinames'`) instead of the ETE3 taxonomy database. `PREPARE_BLASTDB` places `taxdb` in the database folder for all three `--blastdb_option` values. `ETE_FILTER` is replaced by the Python-only `RENAME_SEQS`, and `ETE_TAXDB` and `--taxdump` are removed. This drops ete3, which fails to import under Python 3.13 (@leapicard)

### `Fixed`

- [#28](https://github.com/nf-core/genephylo/pull/28) - `ETE_TAXDB` now builds the taxonomy database from `--taxdump` when given, instead of always downloading it (@pmuskusv)

### `Dependencies`

- [#16](https://github.com/nf-core/genephylo/pull/16), [#18](https://github.com/nf-core/genephylo/pull/18), [#26](https://github.com/nf-core/genephylo/pull/26) - Updated pipeline template to [nf-core/tools 4.2.2](https://github.com/nf-core/tools/releases/tag/4.2.2) (minimum Nextflow `26.04.0`, nf-schema `3.0.0`)

### `Deprecated`

- Removed `--hook_url` (Slack/Teams notifications), following the nf-core template
