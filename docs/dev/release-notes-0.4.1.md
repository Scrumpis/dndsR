# dndsR 0.4.1 release notes

Draft until approved and tagged. Fill in the image digest once the publish workflow has run.

**A bug-fix release for silent data-integrity defects in v0.2.0 to v0.4.0. Please check earlier results.** In progress: the 2026-11-30 independent audit's findings are being added (items 5-6 so far). Advisory, with checks you can run: [gene-id-integrity](../advisories/gene-id-integrity.md).

## Fixed

1. Gene names that look like numbers or dates could be turned into `NA` or other values in dN/dS tables.
2. Query and subject genomes with the same file name: one genome was silently used for both. Now an error.
3. Contig, comparison, and contrast names such as `001` were rewritten when read, so regions could match nothing.
4. Unrelated GFF features with IDs like `gene-A` and `A` were merged in annotation, as happens for a few duplicated genes in public potato RefSeq. Each such gene now gets its own coordinates and terms; a name that fits two different features is left empty, with a warning naming it.
5. A stale `.fai` index beside a genome made `extract_cds` extract the wrong bases, even with `overwrite = TRUE` (v0.3.0 to v0.4.0, tested directly).
6. Terms on GFF3 features without an `ID` (often CDS or exon lines) were dropped from annotation (v0.3.0 to v0.4.0).

## What changes for you

- No method, default, or output column changes. Compared with v0.4.0 on the same inputs, CDS, dN/dS and annotated tables are byte-identical for a public genome pair and one further genome set, and the bundled example's downstream outputs differ only in the version number and timestamps.
- New errors where v0.4.0 mixed data up: shared genome file names (also a cached extraction left by v0.4.0); repeated sequence names already failed and now say why.
- Annotation of genes with colliding GFF IDs changes (corrected). A name that fits two different features is empty, with a warning.
- Percent-encoded IDs, IDs given only by `Name`, and Ensembl-style `gene:` prefixes are not handled by this release.
- A column of names or gene IDs that v0.4.0 would have rewritten is now text. A numeric comparison on such a column in `filter_expr` compares text.
- Upgrading does not repair files already written. Rerun from `extract_cds`, into a new folder.
- `NA` written as a contig or comparison name still means missing.
- If every gene of a table has an ambiguous name, `append_annotations` stops (it reports none found) instead of writing an empty table.
- Changed (corrected): functional terms on CDS or exon lines that have no `ID` of their own now reach their gene; before, they were ignored. Annotated tables change only for such GFFs.
- A `.fai` index beside a genome is no longer used or written; dndsR indexes each genome afresh in a temporary folder. A stale index gave wrong CDS before.
- Regenerate annotated tables and ideograms from v0.4.0 runs whatever the checks say: collisions are now resolved without a warning.
- Not fixed: percent-encoded GFF IDs are not matched by annotation (the run reports the genes not found); a v0.4.0 table whose wrong ID happens to be another real gene name cannot be detected.

## Install

See [INSTALL.md](../../INSTALL.md). Image digest: fill in at release.
