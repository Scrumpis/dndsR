# dndsR 0.5.1 release notes

Full list of changes: [NEWS.md](../../NEWS.md). dndsR 0.5.1 is the first release of the 0.5 series and includes everything listed here. (Version 0.5.0 was tagged but not released; 0.5.1 has the same analysis code, with corrected installation documents.)

**Upgrade if you used v0.2.0 to v0.4.0.** Silent data-integrity defects in those versions could mix up genes, genomes or names while a run reported success. They are fixed here, but upgrading does not repair files already written: [advisory](../advisories/gene-id-integrity.md).

**Pairwise defaults are unchanged.** `Comeron` stays the default estimator, and every default is as in v0.4.0. Results differ from v0.4.0 only where a defect occurred; the whole-genome comparison with v0.4.0 is under "Verification".

## Fixed

- **Data integrity** (advisory): sequence names that look like numbers or dates could become `NA` or other names in dN/dS tables; query and subject genome files with the same name were replaced by one genome; contig, comparison and contrast names such as `001` were rewritten when read; annotation merged unrelated GFF features whose IDs differ only by a type prefix; a stale `.fai` index beside a genome gave wrong CDS; GO and other terms on GFF3 features without an `ID` were ignored.
- **Output integrity**: a rerun could silently keep a CDS from an earlier genome, an annotated table from earlier dN/dS values, or an enrichment table from an earlier run. Now every step except `calculate_dnds` recomputes; `calculate_dnds` reuses a result only when its record matches its inputs, settings and software, and otherwise stops; every step checks the records of the files it reads back to the genomes; outputs are published all at once with a record, and files dndsR did not write are never written over. [Details](../output-files.md).
- **Gene and transcript names** always come from the GFF3 `ID`. Before, a GFF3 whose gene symbols were all unique was named by symbol, and annotation then missed those genes.
- **Header rows in comparison files** work in `calculate_dnds`. Before, a header was read as a comparison.
- **Sequence names DIAMOND cannot use** (whitespace, or an NCBI tag such as `gnl|`) stop with a clear message, instead of misleading errors or an empty table.
- `calculate_dnds` refuses `--dnds-method` values it does not support.

## New

- **Other dN/dS estimators**: `--dnds-method NG`, `LWL`, `LPB`, `MLWL`, `YN`, or `MYN`, through KaKs_Calculator 2.0.1 on the same alignments. Identical to KaKs_Calculator run directly; known differences from PAML are recorded. [Evidence](../validation/estimators.md).
- **Reliability flags**: `<comparison>_dnds_reliability.tsv` flags pairs with few codons, few synonymous differences, extreme dS, or dN/dS above 10. It changes no value. [Criteria](../output-files.md).
- **Selection tests across species, experimental**: `phylo_prepare` and `phylo_busted` (HyPhy BUSTED). The lineage-level commands `phylo_absrel`, `phylo_relax`, `phylo_branch_omega` (PAML codeml branch models) and `phylo_summarize` are in the package and documented as experimental, with less validation than BUSTED ([phylo-methods.md](../phylo-methods.md)). The wrappers reproduce the engines run directly. A simulation study on one five-taxon tree measured BUSTED's false positives and power and recommends `--multiple-hits Double` and three starts (`--extra-seeds 2,3`), reporting `p_best_fits_adj`. That calibration does not cover other trees or real data, and alignment errors remain the main source of false positives. [Methods and limits](../phylo-methods.md).
- **`--unique-pairs`** for multi-species comparison files: every step skips a repeated genome pair.
- **The image contains dndsR and every tool it uses**: DIAMOND, MAFFT, HyPhy 2.5.103, PAML 4.10.10 and KaKs_Calculator 2.0.1, so the phylogenetic commands and every estimator work with nothing else installed. Its dependencies are pinned: CRAN and Bioconductor 3.24 from dated snapshots, conda tools from an explicit lock, binaries by checksum, all checked at build time and listed in `/opt/dndsr-image-manifest/` ([tools/image-lock](../../tools/image-lock/README.md)). Against v0.4.0's image, Bioconductor moves from 3.23 to 3.24 (for example Biostrings 2.80.2 to 2.82.0); R stays 4.6.2.

## Disabled

- **The McDonald-Kreitman test** (`snp_file` and `snp_side` columns of a comparison file) is disabled in this release: known defects can give wrong counts without a warning. A comparison file with values in those columns stops with a message before any work; without them, nothing changes. The implementation, contributed and maintained by a collaborator, stays in the package for a later release. [Status](../mcdonald-kreitman.md).
- `dnds_state_contrast --level gene` stays disabled, as in v0.4.0.

## Known issue

- Two steps writing into the same output folder at the same moment (for example `term_enrichment`'s parallel query and subject jobs) can, rarely, stop with "... is part of an output that is being written, or whose writing was interrupted" although nothing is wrong. It fails safe: no file is accepted wrongly and no result changes. Run the step again. Other open issues: [known issues](../validation/known-issues.md).

## Verification

- Package tests, `R CMD check`, tutorial, safeguards and skill checks, in the pinned image: `tools/dev/check.sh --rcmd-check --regression` gave 350 tests, 0 failed, 0 skipped, and the fixture regression byte-identical. On the final analysis code (`45b1f93`, identical in 0.5.1), `check.sh` gave 355 tests, 0 failed, 0 errors, 0 skipped, and the package tests passed under a 4-CPU, 16 GB limit like CI's. GitHub CI passed every workflow: `R-CMD-check` on Ubuntu (release, devel, oldrel-1), macOS and Windows; `container` (Docker and Apptainer image tests, tutorials, package tests in the image, fixture regression, documented installer); `regression`; `install`; `skill`. On the 0.5.1 release commit (`61cbd1f`, the merge into `main`), every workflow passed; one R-devel run hit the intermittent refusal under "Known issue" and passed when rerun.
- The dependency lock is enforced: builds with a deliberately altered R or conda lock fail.
- Whole genomes against v0.4.0 (the public *A. thaliana*–*A. lyrata* pair and two unpublished pairs), with the candidate code in v0.4.0's image and in the new pinned image: every CDS, dN/dS table and annotated table is byte-identical to v0.4.0. The only difference is the intended one: a QC table names 84 chloroplast transcripts by their GFF ID. [Details](RELEASE-READINESS.md).
- The release image, pulled by its digest and built by the publish workflow from `61cbd1f` after the same container checks: from a clean home folder, the getting-started tutorial with Singularity and with Apptainer, every runnable block of the phylogenetic and lineage tutorials with no tool paths, the image alone, the R tutorials, a source archive without Git, and the packaged skill all passed. Its dependencies are those of the v0.5.0 build, apart from dndsR's version and an Ubuntu security update (libexpat1).
- The fixture regression runs in CI on every change to the code, byte for byte against a baseline. [Testing strategy](TESTING.md).

## Install

On Linux with Singularity or Apptainer; other routes are in [INSTALL.md](../../INSTALL.md).

```
git clone --branch v0.5.1 https://github.com/Scrumpis/dndsR
cd dndsR
singularity pull dndsr.sif docker://scrumpis/dndsr@sha256:4b504a265c2f31a94a79f9befa20199c52fc2c3205b8a367c1041c9d4da318d4
tools/dndsr-install install --engine singularity --sif dndsr.sif
```

The image contains dndsR 0.5.1, R 4.6.2, DIAMOND 2.1.14, MAFFT, HyPhy 2.5.103, PAML 4.10.10 and KaKs_Calculator 2.0.1. For an AI agent, unpack `dndsr-skill-v0.5.1.tar.gz` into its skills folder.

## Citation

Cite dndsR with its DOI, [10.5281/zenodo.23879469](https://doi.org/10.5281/zenodo.23879469), which resolves to the latest version, and give the version you used; details in [CITATION.cff](../../CITATION.cff).
