# nf-core/genephylo: Usage

## :warning: Please read this documentation on the nf-core website: [https://nf-co.re/genephylo/usage](https://nf-co.re/genephylo/usage)

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

nf-core/genephylo takes one seed sequence per gene of interest, finds its homologs in a BLAST database, assigns each homolog to a species, and builds a codon-aware alignment and a maximum-likelihood tree of the gene's orthogroup.

A run needs three inputs:

1. a [samplesheet](#samplesheet-input) with one seed sequence per gene;
2. a [BLAST database](#blast-database) to search, downloaded, built or already on disk;
3. a [species tree](#species-tree) whose leaves are the species codes the pipeline gives to the sequences.

## Samplesheet input

The samplesheet is a comma-separated file with a header row and one row per gene (not per sample). Use this parameter to specify its location:

```bash
--input '[path to samplesheet file]'
```

```csv title="samplesheet.csv"
id,fastafile
TSTG1,TSTG1_nt.fasta
TSTG2,TSTG2_nt.fasta
```

| Column      | Description                                                                                                                                                                                                                                                                                                             |
| ----------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `id`        | Gene name, without spaces and unique in the samplesheet. It names all the output files of that gene.                                                                                                                                                                                                                    |
| `fastafile` | FASTA file (`.fa`, `.fas` or `.fasta`) with the gene's seed sequence: a nucleotide coding sequence (searched with `blastn`) or a protein sequence (searched with `tblastn`). The type is detected for each gene: a seed is nucleotide when at least 90% of its letters are A, C, G, T, U or N, so one run can mix both. |

An [example samplesheet](../assets/samplesheet.csv) has been provided with the pipeline.

### Settings for each gene

Optional columns set the species tree and the BLAST search of each gene. Each one is named after the parameter it overrides for its gene. An empty cell, or a column left out, takes the value of the parameter, so a run can mix genes from different groups of species, each with its own tree and taxa:

```csv title="samplesheet.csv"
id,fastafile,species_tree,blast_taxids,blast_identity
TSTG1,TSTG1_nt.fasta,mammals.nwk,40674,
TSTG2,TSTG2_nt.fasta,birds.nwk,8782,70
TSTG3,TSTG3_nt.fasta,,,
```

| Column           | Overrides                                                                         |
| ---------------- | --------------------------------------------------------------------------------- |
| `species_tree`   | `--species_tree` (see [Species tree](#species-tree))                              |
| `blast_taxids`   | `--blast_taxids`: comma-separated taxids, in double quotes when there are several |
| `blast_identity` | `--blast_identity` (nucleotide seeds only)                                        |
| `blast_coverage` | `--blast_coverage`                                                                |
| `blast_evalue`   | `--blast_evalue`                                                                  |
| `blast_hits`     | `--blast_hits`                                                                    |

`--species_tree` can be left out when every gene gives its own tree.

## BLAST database

`--blastdb_option` selects where the database comes from:

| `--blastdb_option` | Database                                                                                                                                                                                                                                                                               |
| ------------------ | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `update` (default) | A pre-formatted NCBI database, downloaded at runtime. Set its name with `--blastdb_update` (default `core_nt`).                                                                                                                                                                        |
| `build`            | A custom database built from your own sequences: `--blastdb_build` is a nucleotide FASTA file, and `--blastdb_buildmap` maps each sequence id to its NCBI taxid (two columns, `accession taxid`, as for `makeblastdb -taxid_map`). Sequence ids must match those in the FASTA headers. |
| `current`          | An existing nucleotide database, given as the folder that contains it with `--blastdb_dir`. The database must carry taxids.                                                                                                                                                            |

The database is not saved in the results folder by default, as a downloaded NCBI database can be very large. To keep it, for example to reuse it in later runs with `--blastdb_option current`, add `--save_blastdb`: the database is then saved in `<OUTDIR>/blast/BLASTDB/`, and the taxonomy files, when downloaded separately, in `<OUTDIR>/blast/taxdb/`.

The search itself is tuned with `--blast_identity`, `--blast_coverage`, `--blast_evalue` and `--blast_hits`, and can be restricted to some taxa with `--blast_taxids`; samplesheet columns of the same names set them for a single gene (see [Settings for each gene](#settings-for-each-gene)). `--blast_identity` only applies to `blastn` (nucleotide seeds), as `tblastn` has no identity threshold. `--blast_taxids` also keeps the descendants of each taxid (e.g. `9443` for all primates). BLAST filters by taxid with NCBI's taxonomy file `taxonomy4blast.sqlite3`, which comes with `taxdb` and is used along with it. With `--blastdb_taxnames`, `taxdb` is not used: BLAST then ignores `--blast_taxids` and searches the whole database, unless the database folder holds `taxonomy4blast.sqlite3`. See the [parameter documentation](https://nf-co.re/genephylo/parameters) for details.

### Species names

Each BLAST hit is renamed `SPECIES|GENE|ACCESSION`, where `SPECIES` is a code built from the scientific name of the hit's taxid (see [Species tree](#species-tree)). The scientific names come from one of two sources:

- **NCBI's BLAST taxonomy files (`taxdb`), the default.** The pipeline downloads them at runtime: with the database for `update`, and separately for `build`, or for `current` when the database folder does not already contain `taxdb.btd` and `taxdb.bti`. A local copy given with `--blastdb_taxdb` is used instead, even when the database folder holds its own. To avoid the download, for example on compute nodes without internet access or to keep the same taxonomy across runs, download [`taxdb.tar.gz`](https://ftp.ncbi.nlm.nih.gov/blast/db/taxdb.tar.gz), extract it into a folder and pass that folder with `--blastdb_taxdb`.
- **A table of names, with `--blastdb_taxnames`.** A two-column, tab-separated file of taxid and scientific name. `taxdb` is then not used at all, and `--blastdb_taxdb` cannot be given as well. This suits custom databases (`build`), where the taxids of `--blastdb_buildmap` are known:

  ```tsv title="taxid_names.tsv"
  9606	Homo sapiens
  9615	Canis lupus familiaris
  ```

A taxid without a scientific name keeps its taxid as species code, and its sequences will then not match the species tree (see [Species missing from the species tree](#species-missing-from-the-species-tree)).

## Species tree

`--species_tree`, or the `species_tree` column of the samplesheet for a single gene (see [Settings for each gene](#settings-for-each-gene)), is a rooted species tree in Newick format, used by Treerecs to reconcile each gene tree and find the seed gene's orthogroup. Its leaf names must be the species codes the pipeline builds from the scientific names:

| Scientific name                        | Code                                        | Example                               |
| -------------------------------------- | ------------------------------------------- | ------------------------------------- |
| two words                              | first 3 letters of each                     | _Homo sapiens_ → `HOMSAP`             |
| three words                            | first 3, 2 and 1 letters                    | _Canis lupus familiaris_ → `CANLUF`   |
| hybrids (`x` between two parent names) | first 2 letters and 1 letter of each parent | _Bos taurus x Bos indicus_ → `BOTBOI` |
| other                                  | first 6 letters of the name, without spaces |                                       |

Two different names that give the same code get a numeric suffix (`HOMSAP1`). The codes given in a run are listed in `initial/<gene>_speciescodes.txt`; check them against the leaves of the species tree.

### Species missing from the species tree

Treerecs cannot reconcile a sequence whose species is not in the species tree. These sequences are always removed from the gene tree before Treerecs (`orthogroups/<gene>_pruned.log` lists them), and by default added back to the orthogroup afterwards if the full gene tree places them within it. Each one is placed in the tree of the other species' sequences: it is added back when, wherever this tree is rooted outside the orthogroup, its closest group of sequences is made of orthogroup sequences only. A sequence next to a paralog is left out, as is one on the branch between the orthogroup and the other sequences: it may be a paralog as well as an ortholog from an outgroup species. `orthogroups/<gene>_reintegrated.log` gives the decision for each sequence. The sequences added back then go through isoform selection with the others.

With `--skip_missing_species`, these sequences are left out of the orthogroup. To place every species with the reconciliation, add the missing species to the species tree.

## Coding sequences

TD2 keeps the open reading frames of at least `--min_orf_length` amino acids (90 by default): BLAST hits with no ORF that long are left out. Lower it for genes coding short proteins.

`--genetic_code` gives the [NCBI genetic code](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi) of the sequences (1, the standard code, by default), e.g. `--genetic_code 2` for vertebrate mitochondrial genes. It is used at every step that reads codons: the tblastn search (protein seeds), the ORFs found by TD2, the translation for IsoSel and the MACSE alignment. Codes 15, 32 and 33 are not supported.

## Orthogroup and isoform selection

Treerecs reconciles the FastTree gene tree with the species tree. FastTree gives each branch a local support between 0 and 1. With `--treerecs_threshold`, Treerecs first contracts the branches with a lower support, then resolves them with the fewest duplications and losses, so that poorly supported branches do not add duplications that split the orthogroup. When several resolutions are equally good, Treerecs picks one at random, so the reconciled tree, and possibly the orthogroup, can change from one run to the next. By default, no branch is contracted.

The orthogroup is that of the gene of the best BLAST hit found in the reconciled tree, usually the seed sequence itself when the database holds it. The seeds are the sequences named after that gene (the second field of `SPECIES|GENE|ACCESSION`), whatever the samplesheet `id`. At each duplication, the side with the most seeds is kept, and the other side too when it is mostly made of seeds, so that a few misannotated sequences do not split the orthogroup. When the hits have no gene name (`unknowngene`), the best hit is the only seed.

IsoSel then keeps one isoform per species in the orthogroup. With `--skip_isoform_selection`, every sequence of the orthogroup goes into the final alignment and tree, which may then hold several sequences per species. Use it when the database holds one isoform per gene.

## Final tree

IQ-TREE picks the best-fit substitution model with ModelFinder, unless `--iqtree_model` gives one (e.g. `--iqtree_model GTR+F+G4`). Each branch of the final tree gets two supports by default, written `SH-aLRT/UFBoot` in `<gene>.treefile`:

| Option            | Support                                                                            | Default |
| ----------------- | ---------------------------------------------------------------------------------- | ------- |
| `--iqtree_alrt`   | SH-aLRT test, number of replicates (`--alrt`)                                      | 1000    |
| `--iqtree_ufboot` | ultrafast bootstrap, number of replicates (`-B`, at least 1000)                    | 1000    |
| `--iqtree_abayes` | approximate Bayes test (`--abayes`), added between the SH-aLRT and UFBoot supports | off     |

Set `--iqtree_alrt` or `--iqtree_ufboot` to 0 to leave that support out. IQ-TREE runs with a fixed random seed, so that a rerun gives the same tree. The supports can still vary slightly from one run to the next (by a few points for UFBoot), as IQ-TREE picks its number of threads at run time.

> [!NOTE]
> These options reach IQ-TREE through `ext.args`. Setting `ext.args` for `IQTREE` in a custom config (see [Custom Tool Arguments](#custom-tool-arguments)) replaces them: give the model, supports and seed there too.

## Skipped genes

A gene that cannot go through the whole pipeline is skipped with a warning, and the other genes go on. A gene is skipped when it has:

- fewer than 3 sequences of species in the species tree after the BLAST search and ORF selection;
- fewer than 3 sequences in its orthogroup;
- fewer than 3 sequences after isoform selection.

IsoSel and IQ-TREE need at least 3 sequences. The skipped genes are listed at the end of the run and in `pipeline_info/skipped_genes.tsv`, with the step and the reason. The sequence counts of the steps they reached are still in the MultiQC report.

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run nf-core/genephylo \
   -profile docker \
   --input ./samplesheet.csv \
   --blastdb_option build \
   --blastdb_build ./sequences.fasta \
   --blastdb_buildmap ./taxid_map.txt \
   --species_tree ./species_tree.nwk \
   --outdir ./results
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run nf-core/genephylo -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
blastdb_option: 'build'
blastdb_build: './sequences.fasta'
blastdb_buildmap: './taxid_map.txt'
species_tree: './species_tree.nwk'
outdir: './results/'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull nf-core/genephylo
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [nf-core/genephylo releases page](https://github.com/nf-core/genephylo/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow `24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
