# dndsR 0.4.1 release notes

Draft until approved and tagged. Fill in the image digest once the publish workflow has run.

**A bug-fix release for silent data-integrity defects in v0.2.0 to v0.4.0. Please check earlier results.** Includes the corrections from the 2026-11-30 independent audit (items 5-10). Advisory, with checks you can run: [gene-id-integrity](../advisories/gene-id-integrity.md).

## Fixed

1. Gene names that look like numbers or dates could be turned into `NA` or other values in dN/dS tables.
2. Query and subject genomes with the same file name: one genome was silently used for both. Now an error.
3. Contig, comparison, and contrast names such as `001` were rewritten when read, so regions could match nothing.
4. Unrelated GFF features with IDs like `gene-A` and `A` were merged in annotation, as happens for a few duplicated genes in public potato RefSeq. Each such gene now gets its own coordinates and terms; a name that fits two different features is left empty, with a warning naming it.
5. A stale `.fai` index beside a genome made `extract_cds` extract the wrong bases, even with `overwrite = TRUE` (v0.3.0 to v0.4.0, tested directly).
6. Terms on GFF3 features without an `ID` (often CDS or exon lines) were dropped from annotation (v0.3.0 to v0.4.0).
7. Reused outputs from other inputs: a rerun could silently keep a CDS from an earlier genome, an annotated table from earlier dN/dS values, ideogram coordinates from an earlier GFF, or a dN/dS table made with other settings. Now every step except `calculate_dnds` recomputes, and `calculate_dnds` reuses only a result whose record matches exactly, and otherwise stops.
8. Empty reruns left earlier enrichment and summary tables in place. Now an empty result is a header-only table, with the reason in its record.
9. Batch contrasts joined genes of different genomes by name. Now they need the same focal genome and annotation, unless `assume_shared_ids = TRUE`.
10. The locale decided which of two equal-length isoforms was used. Now byte order does, on every machine.
11. A later step checked only the table it read, so a summary or enrichment could use an annotated table made from a dN/dS table, CDS or genome that had changed since. Now every step checks the whole chain of records back to the genomes, and the comparison file's current genomes as well as GFFs, and stops naming the step to rerun.
12. Inputs that changed while a step ran could produce a result recorded as made from the new input. Now each input is fingerprinted before use and before publication; any change publishes nothing.
13. A rerun could overwrite or remove files dndsR had not written: an existing file of an output's name on a first run, a file reached through a symbolic link, or user files in orthologr's alignment folder when the engine failed. Now an existing file is replaced only if it is positively identified as an earlier dndsR output (a table with exactly the header the step writes), no path leaves the output folder through a link, and orthologr works in a private staging folder.
14. `append_annotations` with an output file not ending in `.tsv` wrote its record over the annotation. Now every output has its own record.
15. Empty InterPro, term enrichment and state-contrast tables lacked columns of a full table, and InterPro wrote no table for an entry type with nothing reported; `covariate_enrichment` failed when no gene had dS above 0. Now each writes a header-only table with every column.
16. `calculate_dnds` did not identify a configured aligner (`aligner_path`) or kept alignment files, and refused a result when a default was spelled out. Now the executable used is identified by path, MD5 and version, settings are recorded with orthologr's defaults filled in, and every file of the result must be unchanged for reuse.
17. A rerun could still overwrite files through a symbolic link (the record's temporary file, logs, notices), replace a user's file beside a table that had the step's header, retire a recorded output the user had since replaced, or miss a genome that changed while a step ran or a comparison file naming a genome that no longer exists. Now a file without a record is never replaced, changed recorded files are left in place, every dependency is checked again before publication (by the path read), and a publication killed part-way is finished or undone by the next run, which keeps the backup rather than overwrite anything.

## What changes for you

- No method or default changes. Compared with v0.4.0 on the same inputs, CDS, dN/dS and annotated tables are byte-identical for a public genome pair and one further genome set, and the bundled example's downstream outputs differ only in the version number and timestamps.
- New errors where v0.4.0 mixed data up: shared genome file names (also a cached extraction left by v0.4.0); repeated sequence names already failed and now say why.
- Annotation of genes with colliding GFF IDs changes (corrected). A name that fits two different features is empty, with a warning.
- Percent-encoded IDs, IDs given only by `Name`, and Ensembl-style `gene:` prefixes are not handled by this release.
- A column of names or gene IDs that v0.4.0 would have rewritten is now text. A numeric comparison on such a column in `filter_expr` compares text.
- Upgrading does not repair files already written. Rerun from `extract_cds`, into a new folder.
- `calculate_dnds` no longer reuses v0.4.0 results (they have no record): rerun with `--overwrite`, or into a new folder. Later steps stop on tables without records, naming the step to rerun, and on records whose genomes, annotations or upstream tables have changed or moved since.
- Rerunning in a v0.4.0 output folder: a file without a record is never replaced, so the first step to meet one stops and names it. Use a new output folder (recommended: rerun from `extract_cds`), or move the old files.
- A comparison file must name genomes and GFFs that exist; later steps check them.
- No output column changes for tables with rows. Header-only tables for empty results now have every column of a full table (InterPro, term enrichment, state contrasts), and InterPro writes one for an entry type with nothing reported.
- An automatic contrast that a rerun skips (its query genomes now differ) is removed, with the reason in its record.
- `NA` written as a contig or comparison name still means missing.
- If every gene of a table has an ambiguous name, `append_annotations` stops (it reports none found) instead of writing an empty table.
- Changed (corrected): functional terms on CDS or exon lines that have no `ID` of their own now reach their gene; before, they were ignored. Annotated tables change only for such GFFs.
- A `.fai` index beside a genome is no longer used or written; dndsR indexes each genome afresh in a temporary folder. A stale index gave wrong CDS before.
- Regenerate annotated tables and ideograms from v0.4.0 runs whatever the checks say: collisions are now resolved without a warning.
- Not fixed: percent-encoded GFF IDs are not matched by annotation (the run reports the genes not found); a v0.4.0 table whose wrong ID happens to be another real gene name cannot be detected.

## Install

See [INSTALL.md](../../INSTALL.md). Image digest: fill in at release.
