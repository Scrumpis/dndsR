# dndsR
<!-- badges: start -->
[![R-CMD-check](https://github.com/Scrumpis/dndsR/actions/workflows/R-CMD-check.yaml/badge.svg?branch=main)](https://github.com/Scrumpis/dndsR/actions/workflows/R-CMD-check.yaml?query=branch%3Amain)
[![container](https://github.com/Scrumpis/dndsR/actions/workflows/container.yaml/badge.svg?branch=main)](https://github.com/Scrumpis/dndsR/actions/workflows/container.yaml?query=branch%3Amain)
[![regression](https://github.com/Scrumpis/dndsR/actions/workflows/regression.yaml/badge.svg?branch=main)](https://github.com/Scrumpis/dndsR/actions/workflows/regression.yaml?query=branch%3Amain)
[![install](https://github.com/Scrumpis/dndsR/actions/workflows/install.yaml/badge.svg?branch=main)](https://github.com/Scrumpis/dndsR/actions/workflows/install.yaml?query=branch%3Amain)
[![skill](https://github.com/Scrumpis/dndsR/actions/workflows/skill.yaml/badge.svg?branch=main)](https://github.com/Scrumpis/dndsR/actions/workflows/skill.yaml?query=branch%3Amain)
[![DOI](https://zenodo.org/badge/927389986.svg)](https://doi.org/10.5281/zenodo.23879469)
<!-- badges: end -->

**dndsR** calculates and analyzes dN/dS between orthologous genes in pairwise genome comparisons, starting from genome FASTA and GFF3 files. It is an R package you can call from R, and a command-line tool that runs in a container. It is meant to be easy to use, for researchers and for AI agents alike.

| Step | Command | R function |
|---|---|---|
| Split subgenomes or haplotypes (optional) | `dndsr split_comparisons` | `split_comparisons()` |
| Extract coding sequences | `dndsr extract_cds` | `extract_cds()` |
| Calculate dN/dS | `dndsr calculate_dnds` | `calculate_dnds()` |
| Add annotations | `dndsr append_annotations` | `append_annotations()` |
| InterPro, GO, or other term enrichment | `dndsr ipr_enrichment`, `go_enrichment`, `term_enrichment` | `ipr_enrichment()`, `go_enrichment()`, `term_enrichment()` |
| Enrichment adjusted for gene length and dS | `dndsr covariate_enrichment` | `covariate_enrichment()` |
| Genome ideogram | `dndsr dnds_ideogram` | `dnds_ideogram()` |
| Summaries, optionally by region | `dndsr dnds_summary` | `dnds_summary()` |
| Contrast comparisons | `dndsr dnds_contrast`, `dnds_state_contrast` | `dnds_contrast()`, `dnds_state_contrast()` |

## Quick start

On Linux with Singularity or Apptainer (replace `singularity` with `apptainer` if needed). This takes a few minutes and a 1.3 GB download. The commands install into your home directory. Until the v0.5.0 image is published and its digest added here, the digest below is the v0.4.0 image: it runs every pairwise command, but has neither HyPhy (for `phylo_busted`) nor KaKs_Calculator (for `--dnds-method` other than Comeron).

```
git clone --branch v0.5.0 https://github.com/Scrumpis/dndsR
cd dndsR
singularity pull dndsr.sif docker://scrumpis/dndsr@sha256:f1b42d9d338b406ec23daca1bb146ed0329db29d21a24a6871158996aa0572da
tools/dndsr-install install --engine singularity --sif dndsr.sif
export PATH="$HOME/.local/bin:$PATH"

dndsr example
cd dndsr_example
dndsr extract_cds -c comparison_file.txt
dndsr calculate_dnds -c comparison_file.txt -t 2
dndsr verify_example
```

The last command checks your results against independently established values and should end with `All 14 example checks passed.`

## Software validation

Every change is tested in CI before it is merged into `main`, and again on `main` after the merge (badges above; [testing strategy](docs/dev/TESTING.md)):

- **R-CMD-check**: `R CMD check` on Linux (R release, devel and the previous release), macOS and Windows.
- **container**: builds the release image from a clean checkout and, with every external program installed, runs the whole test suite (a skipped test fails the run), both R tutorials, and the documented installer, under Docker and Apptainer.
- **regression**: the full pipeline on 542 + 549 public *Arabidopsis* genes, compared byte for byte with a committed baseline.
- **install**: a clean conda install following [INSTALL.md](INSTALL.md), then the bundled example.
- **skill**: checks that the AI-agent skill and the tutorials agree with the code.

Expected values in the tests come from outside dndsR: hand calculation, and PAML, KaKs_Calculator and HyPhy run directly. Whole-genome comparisons with the previous release are rerun before a release that changes core code or dependencies. Evidence and its limits: [validation](docs/validation/README.md).

## Documentation

- [Getting started](docs/tutorials/getting-started.md): install, run the example, and read the results
- [Using dndsR from R](docs/tutorials/using-r.md)
- [Analyzing your own genomes](docs/tutorials/your-own-data.md)
- [A full analysis of public genomes](docs/tutorials/public-genomes.md), from downloads to a term list
- [Running dndsR for a publication](docs/publication-protocol.md): a checklist
- [Output files](docs/output-files.md)
- [Interpreting results](docs/interpretation.md): read this before drawing conclusions
- [Installation options](INSTALL.md): containers, conda, and R
- [How dndsR computes its results](docs/methods.md)
- [Validation evidence](docs/validation/README.md) and [known issues](docs/validation/known-issues.md)
- [Changes between versions](NEWS.md), and [rerunning results from v0.1.0 or v0.2.0](docs/migrating-to-0.3.md)

Use `dndsr --help` or `dndsr <command> --help` for every option.

## For AI agents

[skills/dndsr/SKILL.md](skills/dndsr/SKILL.md) is a portable [Agent Skill](https://agentskills.io) with tested commands, interpretation guidance, and limits. Claude Code and Codex find it automatically in this repository. Elsewhere, copy or link `skills/dndsr` to your agent's skills folder.

## Contributing

Bug reports and feature requests are welcome on the [issue tracker](https://github.com/Scrumpis/dndsR/issues). Developers should start with [CLAUDE.md](CLAUDE.md) and the [development runbook](docs/dev/RUNBOOK.md), whether or not they use AI tools.
