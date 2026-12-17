---
title: Contributing
markdownPlugin: checklist
---

# `nf-core/genephylo`: Contributing guidelines

Hi there!
Thanks for taking an interest in improving nf-core/genephylo.

This page describes the recommended nf-core way to contribute to both nf-core/genephylo and nf-core pipelines in general, including:

- [General contribution guidelines](#general-contribution-guidelines): common procedures or guides across all nf-core pipelines.
- [Pipeline-specific contribution guidelines](#pipeline-specific-contribution-guidelines): procedures or guides specific to the development conventions of nf-core/genephylo.

> [!NOTE]
> If you need help using or modifying nf-core/genephylo, ask on the nf-core Slack [#genephylo](https://nfcore.slack.com/channels/genephylo) channel ([join our Slack here](https://nf-co.re/join/slack)).

## General contribution guidelines

### Contribution quick start

To contribute code to any nf-core pipeline:

- [ ] Ensure you have Nextflow, nf-core tools, and nf-test installed. See the [nf-core/tools repository](https://github.com/nf-core/tools) for instructions.
- [ ] Check whether a GitHub [issue](https://github.com/nf-core/genephylo/issues) about your idea already exists. If an issue does not exist, create one so that others are aware you are working on it.
- [ ] [Fork](https://help.github.com/en/github/getting-started-with-github/fork-a-repo) the [nf-core/genephylo repository](https://github.com/nf-core/genephylo) to your GitHub account.
- [ ] Create a branch on your forked repository and make your changes following [pipeline conventions](#pipeline-contribution-conventions) (if applicable).
- [ ] To fix major bugs, name your branch `patch` and follow the [patch release](#patch-release) process.
- [ ] Update relevant documentation within the `docs/` folder, use nf-core/tools to update `nextflow_schema.json`, and update `CITATIONS.md`.
- [ ] Run and/or update tests. See [Testing](#testing) for more information.
- [ ] [Lint](#lint-tests) your code with nf-core/tools.
- [ ] Submit a pull request (PR) against the `dev` branch and request a review.

If you are not used to this workflow with Git, see the [GitHub documentation](https://help.github.com/en/github/collaborating-with-issues-and-pull-requests) or [Git resources](https://try.github.io/) for more information.

## Use of AI and LLMs

The nf-core stance on the use of AI and LLMs is that humans are still ultimately responsible for their submitted code, regardless of the tools they use.

If you’re using AI tools, try to stick by these guidelines:

- Keep PRs as small and focused as possible
- Avoid any unnecessary changes, such as moving or refactoring code (unless that is the explicit intention of the PR)
- Review all generated code yourself before opening a PR, and ensure that you understand it
- Engage with the community review process and expect to make revisions

For more detail, see the [blog post](https://nf-co.re/blog/2026/statement-on-ai) for a statement from the nf-core/core team.

### Getting help

For further information and help, see the [nf-core/genephylo documentation](https://nf-co.re/genephylo/usage) or ask on the nf-core [#genephylo](https://nfcore.slack.com/channels/genephylo) Slack channel ([join our Slack here](https://nf-co.re/join/slack)).

For specific questions about contributing to genephylo, ask directly in the [#genephylo channel](https://nfcore.slack.com/archives/C09T9QZPAAZ).

### GitHub Codespaces

You can contribute to nf-core/genephylo without installing a local development environment on your machine by using [GitHub Codespaces](https://github.com/codespaces).

[GitHub Codespaces](https://github.com/codespaces) is an online developer environment that runs in your browser, complete with VS Code and a terminal.
Most nf-core repositories include a devcontainer configuration, which creates a GitHub Codespaces environment specifically for Nextflow development.
The environment includes pre-installed nf-core tools, Nextflow, and a few other helpful utilities via a Docker container.

To get started, open the repository in [Codespaces](https://github.com/nf-core/genephylo/codespaces).

### Testing

Once you have made your changes, run the pipeline with nf-test to test them locally.
For additional information, use the `--verbose` flag to view the Nextflow console log output.

```bash
nf-test test --tag test --profile +docker --verbose
```

If you have added new functionality, ensure you update the test assertions in the `.nf.test` files in the `tests/` directory.
Update the snapshots with the following command:

```bash
nf-test test --tag test --profile +docker --verbose --update-snapshots
```

When you create a pull request with changes, GitHub Actions will run automatic tests.
Pull requests are typically reviewed when these tests are passing.

Two types of tests are typically run:

#### Lint tests

nf-core has a [set of guidelines](https://nf-co.re/docs/specifications/overview) which all pipelines must follow.
To enforce these, run linting with nf-core/tools:

```bash
nf-core pipelines lint <pipeline_directory>
```

If you encounter failures or warnings, follow the linked documentation printed to screen.
For more information about linting tests, see [nf-core/tools API documentation](https://nf-co.re/docs/nf-core-tools/api_reference/latest/pipeline_lint_tests/actions_awsfulltest).

#### Pipeline tests

Each nf-core pipeline should be set up with a minimal set of test data.
GitHub Actions runs the pipeline on this data to ensure it runs through and exits successfully.
If there are any failures then the automated tests fail.
These tests are run with the latest available version of Nextflow and the minimum required version specified in the pipeline code.

### Patch release

> [!WARNING]
> Only in the unlikely event of a release that contains a critical bug.

- [ ] Create a new branch `patch` on your fork based on `upstream/main` or `upstream/master`.
- [ ] Fix the bug and use nf-core/tools to bump the version to the next semantic version, for example, `1.2.3` → `1.2.4`.
- [ ] Open a Pull Request from `patch` directly to `main`/`master` with the changes.

### Pipeline contribution conventions

nf-core semi-standardises how you write code and other contributions to make the nf-core/genephylo code and processing logic more understandable for new contributors and to ensure quality.

#### Add a new pipeline step

To contribute a new step to the pipeline, follow the general nf-core coding procedure.
Please also refer to the [pipeline-specific contribution guidelines](#pipeline-specific-contribution-guidelines):

- [ ] Define the corresponding [input channel](#channel-naming-schemes) into your new process from the expected previous process channel.
- [ ] Install a module with nf-core/tools, or write a local module (see [default processes resource requirements](#default-processes-resource-requirements)), and add it to the target `<workflow>.nf`.
- [ ] Define the output channel if needed. Mix the version output channel into `ch_versions` and relevant files into `ch_multiqc`.
- [ ] Add new or updated parameters to `nextflow.config` with a [default value](#default-parameter-values).
- [ ] Add new or updated parameters and relevant help text to `nextflow_schema.json` with [nf-core/tools](#default-parameter-values).
- [ ] Add validation for relevant parameters to the pipeline utilisation section of `utils_nfcore_\_pipeline/main.nf` subworkflow.
- [ ] Perform local tests to validate that the new code works as expected.
  - [ ] If applicable, add a new test in the `tests` directory.
- [ ] Update `usage.md`, `output.md`, and `citation.md` as appropriate.
- [ ] [Lint](#lint-tests) the code with nf-core/tools.
- [ ] Update any diagrams or pipeline images as necessary.
- [ ] Update MultiQC config `assets/multiqc_config.yml` so relevant suffixes, file name cleanup, and module plots are in the appropriate order.
- [ ] If applicable, create a [MultiQC](https://seqera.io/multiqc/) module.
- [ ] Add a description of the output files and, if relevant, images from the MultiQC report to `docs/output.md`.

To update the minimum required Nextflow version, see the [Nextflow version bumping](#nextflow-version-bumping) section below. For more information about pipeline contributions, see [pipeline-specific contribution guidelines](#pipeline-specific-contribution-guidelines).

#### Channel naming schemes

Use the following naming schemes for channels to make the channel flow easier to understand:

- Initial process channel: `ch_output_from_<process>`
- Intermediate and terminal channels: `ch_<previousprocess>_for_<nextprocess>`

#### Default parameter values

Parameters should be initialised and defined with default values within the `params` scope in `nextflow.config`.
They should also be documented in the pipeline JSON schema.

To update `nextflow_schema.json`, run:

```bash
nf-core pipelines schema build
```

The schema builder interface that loads in your browser should automatically update the defaults in the parameter documentation.

#### Default processes resource requirements

If you write a local module, specify a default set of resource requirements for the process.

Sensible defaults for process resource requirements (CPUs, memory, time) should be defined in `conf/base.config`.
Specify these with generic `withLabel:` selectors, so they can be shared across multiple processes and steps of the pipeline.

nf-core provides a set of standard labels that you should follow where possible, as seen in the [nf-core pipeline template](https://github.com/nf-core/tools/blob/main/nf_core/pipeline-template/conf/base.config).
These labels define resource defaults for single-core processes, modules that require a GPU, and different levels of multi-core configurations with increasing memory requirements.

Values assigned within these labels can be dynamically passed to a tool using the `${task.cpus}` and `${task.memory}` Nextflow variables in the `script:` block of a module (see an example in the [modules repository](https://github.com/nf-core/modules/blob/bd1b6a40f55933d94b8c9ca94ec8c1ea0eaf4b82/modules/nf-core/samtools/bam2fq/main.nf#L30)).

#### Nextflow version bumping

If you use a new feature from core Nextflow, bump the minimum required Nextflow version in the pipeline with:

```bash
nf-core pipelines bump-version --nextflow . <min_nf_version>
```

#### Images and figures guidelines

If you update images or graphics, follow the nf-core [style guidelines](https://nf-co.re/docs/community/brand/workflow-schematics).

## Pipeline specific contribution guidelines

### Working from a fork

Nothing is pushed to the nf-core repositories directly: work on a fork and submit pull requests from it.

1. [Fork](https://docs.github.com/en/pull-requests/collaborating-with-pull-requests/working-with-forks/fork-a-repo) [nf-core/genephylo](https://github.com/nf-core/genephylo) to your GitHub account and clone your fork. Add the nf-core repository as a second remote, to get its latest changes:

   ```bash
   git clone https://github.com/<your-username>/genephylo.git
   cd genephylo
   git remote add upstream https://github.com/nf-core/genephylo.git
   ```

2. Start each change on a new branch from the up-to-date nf-core `dev` branch, not from your fork's `dev`, which may be behind:

   ```bash
   git fetch upstream
   git switch -c <branch-name> upstream/dev
   ```

3. Push the branch to your fork (`git push -u origin <branch-name>`) and open a pull request against the `dev` branch of nf-core/genephylo. Ask for a review on the [Slack `#genephylo` channel](https://nfcore.slack.com/archives/C09T9QZPAAZ).
4. To bring an open pull request up to date, merge the nf-core branch into it (`git fetch upstream && git merge upstream/dev`). Do not rebase or force-push a branch once its pull request is open: reviewers would lose track of what changed.

Test data works the same way, with a fork of [nf-core/test-datasets](https://github.com/nf-core/test-datasets): branch from `upstream/genephylo` and open the pull request against the `genephylo` branch.

### One gene per channel element

Each row of the samplesheet is a gene, and `meta.id` is the gene name. Every per-gene channel carries `[ meta, ... ]`: combine two of them with `join` (by `meta`), never by relying on the order in which elements arrive.

### Sequence names

From the species assignment step (`RENAME_SEQS`) onwards, sequences are named `SPECIES|GENE|ACCESSION`. Later steps depend on this format: `select_orthogroup.py` finds the seed gene in the `GENE` field, and `assets/awk/isosel_buildmap.awk` groups isoforms by the `SPECIES` field. Keep the format, or update these steps with it.

`SPECIES` is a code built from the scientific name by `make_code()` in `bin/rename_seqs.py`, and must match the leaves of the species tree. If you change how codes are built, update the rules in `docs/usage.md` and check that the test species tree (`mammals_sptree_codes.nwk` in nf-core/test-datasets) still matches.

### Local modules and helper programs

- Use an nf-core module when one exists. Put pipeline-specific modules in `modules/local/<tool>/<subtool>/`.
- Helper scripts go in `bin/`. Declare the packages a script needs in its module's `environment.yml`, with pinned versions, and use a container with the same versions (for example built from that file with [Seqera Containers](https://seqera.io/containers/)).
- Small text-processing steps use the nf-core `GAWK` module, imported under an alias that names the step (e.g. `FILTER_BLASTEXTRACT`), with the awk program in `assets/awk/`.
- nf-test tests are not required for local modules, as the pipeline test covers them, but you are welcome to add them.

### Reporting

If a new step removes or adds sequences, add its FASTA output to the `SEQKIT_STATS` input in `workflows/genephylo.nf`, so that the MultiQC report shows the number of sequences it keeps.

### Test data

The test profile uses the `genephylo` branch of [nf-core/test-datasets](https://github.com/nf-core/test-datasets/tree/genephylo): a small simulated BLAST database of 15 mammals, the matching species tree and taxid tables. Reuse it where possible. If new data is needed, keep it as small as possible, make sure it can be shared publicly, and describe how it was made in that branch's `README.md`. Like pipeline changes, test data is added through a pull request to the `genephylo` branch (see [Working from a fork](#working-from-a-fork)); ask for its review on the [Slack `#genephylo` channel](https://nfcore.slack.com/archives/C09T9QZPAAZ).
