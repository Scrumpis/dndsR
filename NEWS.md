# dndsR 0.4.1

Fixes defects in which a run succeeded while genes, genomes, sequences, names or annotations were wrong (v0.2.0 to v0.4.0). Check earlier results: `docs/advisories/gene-id-integrity.md`. No method or default changes; on the real genomes compared with v0.4.0, result tables are byte-identical. Fixes from the 2026-11-30 audit change outputs only where a defect occurred, and change how reruns and existing outputs are handled (below).

- Fixed: sequence names that look like numbers or dates could turn `query_id` or `subject_id` values into `NA` or other values. `calculate_dnds` now uses temporary identifiers inside and restores your names, never writes a table with an ID that is not an input name, and warns about an existing damaged table.
- Fixed: query and subject genome files with the same name were silently replaced by one genome. `extract_cds` and `calculate_dnds` now stop.
- Fixed: contig, comparison, and contrast names such as `001` or `007` were rewritten when read. Names are converted only where nothing changes.
- Fixed: annotation merged unrelated GFF features whose IDs differ only by a type prefix, giving genes each other's coordinates and terms (seen in public potato RefSeq). `append_annotations` and `dnds_ideogram` now keep such features apart, so each gene gets its own coordinates and terms; a name that fits two different features is left empty with a warning.
- **Changed (output integrity; same audit; maintainer decisions D1-D5, 2026-11-30).** Before, each command decided by itself whether an existing file could be reused, mostly by its existence alone, and wrote only what it had: a rerun could silently keep a CDS from an earlier genome, an annotated table from earlier dN/dS values, ideogram coordinates from an earlier GFF (even with `overwrite`), a dN/dS table from other settings (reported as "inputs unchanged"), or an enrichment or summary table from an earlier run when the new run found nothing (v0.3.0 and v0.4.0 affected, by direct test). Now:
  - every step except `calculate_dnds` recomputes on every run; `overwrite` is ignored there;
  - `calculate_dnds` reuses a result only when its new record (`<comparison>_dnds_record.json`) matches the CDS, genomes, annotations, effective settings and software, and otherwise **stops** and says what differs; a result from v0.4.0 or earlier (no record) is not reused: rerun with `--overwrite`;
  - before a step uses a file dndsR made, it checks that file, every input it was made from, and their records in turn, back to the genomes and annotations, and in batch mode that the records name the comparison file's current genomes and GFFs; anything changed, missing, or made by an earlier step version stops the run, naming the step to rerun;
  - inputs (by the path read, and where a link leads) and every upstream file and record checked are fingerprinted before a step reads them and again before it publishes; any change in between makes the step publish nothing; a comparison file naming a genome or GFF that does not exist or leaving one empty, or an incomplete record beside an input, stops the run;
  - every unit of output is staged, swapped in with a `*_record.json` (inputs, settings with defaults filled in, software and executables identified by their checksums, random-number state, counts, owned files), and rolled back on failure; files dndsR did not write are never written over or removed: not through symbolic links (records, logs and notices included), not on a first run (a file without a record is never replaced, whatever it contains; outputs of v0.4.0 must be moved, or a new folder used), not when a recorded output was changed or replaced by the user since (it is left in place), and not when the engine fails (orthologr now works in the staging folder); logs and notices are rewritten only if dndsR listed them unchanged (`.dndsr-files.json`); a lock stops a second process writing the same outputs, and the next run finishes or undoes a publication killed part-way (`<record>.pending`), keeping the backup if anything stands in the way, never following links inside it; a file whose publication is pending is not read as an input;
  - a step that finds nothing writes a header-only table with the columns of a full one (InterPro now per entry type), and its record says why; `covariate_enrichment` no longer stops with an error when no gene has dS above 0;
  - an automatic contrast that a rerun skips is retired, with the reason in its record; `append_annotations` to a file not ending in `.tsv` no longer overwrites it with its record;
  - batch `dnds_contrast` pairs two comparisons by gene ID only when their focal genome and annotation are the same; other automatic pairs are skipped and listed, explicit ones stop unless the new `assume_shared_ids = TRUE`;
  - equal-length isoforms are chosen by byte order of transcript names, the same on every machine (before, the locale decided; in the image, ICU collation);
  - `dnds_ideogram` renders in a private folder; with `dS_dN = TRUE` its kept intermediate is `<comp>_ideogram_dS_dN_input.tsv`.
  Details: `docs/output-files.md`. Results from unaffected inputs are unchanged (public fixture byte-identical).
- Fixed (found by an independent audit, 2026-11-30; v0.3.0 to v0.4.0 affected, by direct test): `extract_cds` read the genome through a `.fai` index beside the FASTA whenever one existed, so after a contig was edited, added or reordered it extracted the wrong bases, even with `overwrite = TRUE`; the CDS could still be in frame without stops, so the QC did not notice. dndsR now indexes the FASTA afresh in a private temporary folder on every run and never writes beside the genome, which may be read-only. `dnds_ideogram` reads chromosome lengths the same way. Results from genomes whose index was current are unchanged.
- Fixed (same audit; v0.3.0 to v0.4.0): `append_annotations` ignored GO, InterPro and other terms on GFF3 features without an `ID` (allowed for CDS and exons), so their genes lost those terms and enrichment universes were wrong, with no warning. Such a feature's terms now go to each of its parents; coordinates still come from features with IDs. Annotated tables change only for GFFs with term-bearing features lacking IDs.
- Fixed: repeated sequence names now give a clear error; `--out-prefix` and the chromosome-stripping patterns are kept as typed on the command line.

# dndsR 0.4.0

Nothing here changes an existing default, algorithm, or the content of an existing table.

- `go_enrichment` and `term_enrichment` now warn on every run that they do not adjust for gene length or dS, with the false-term rates measured in simulation. They record this, with their settings, in `<comparison>_go_enrichment_notice.json` or `<comparison>_term_enrichment_notice.json`.
- `term_enrichment` and `ipr_enrichment` now stop if `pos_threshold` is not one number. A text value such as `q0.95` used to be compared with dN/dS as text, so no gene was positive and the run looked like a real result with no terms.
- New `covariate_enrichment()` and `dndsr covariate_enrichment`: GO and InterPro enrichment adjusted for gene length and dS. It is opt-in, and adds output files only. `--pos-threshold` takes a number or a quantile such as `q0.95`, as in `go_enrichment`; the value used is in the `threshold` column. Its simulation evidence does not establish false discovery control in general, and it has not been validated for detecting real selection. Evidence: `docs/validation/enrichment-confounding.md`.
- `calculate_dnds` reports undefined, low-dS, high-dS, and outlier pairs, and says when fewer than 30 genes exceed 1. This is a message only.
- `extract_cds` explains a failure from a trans-spliced gene, such as plastid rps12 in a RefSeq GFF3, and suggests removing organelles.
- `split_comparisons --mode haplotype` warns above 8 labels, which may be scaffold numbers.
- `ipr_enrichment` no longer looks up the InterPro release when entries and tree are local or not used, so it works offline. It runs about 25 times faster, and `append_annotations` about 2.5 times, with byte-identical tables on the public pair.
- New evidence: estimator benchmark, ortholog comparison with OMA, and enrichment calibration by simulation. `go_enrichment`'s excess of false terms is larger than 0.3.0's documents said.

# dndsR 0.3.0

## Rerun earlier analyses

Defects in earlier versions can change results. Rerun analyses made with earlier versions, following `docs/migrating-to-0.3.md`. Between *A. thaliana* and *A. lyrata*, public genomes, every affected gene was wrong, and calls of dN/dS above 1 fell from 1,503 to 206: `docs/validation/public-genome.md`.

- **CDS assembly (all results).** With the default `group_by = "gene"`, multi-exon genes on the minus strand were assembled in the wrong exon order, and genes with several isoforms became chimeras of all isoforms. A designed gene with a true dN/dS near 0.11 was reported as 1.6. See `docs/validation/cds-extraction.md`.
- **Wrong-genome annotations (`append_annotations`).** A gene ID present in both genomes, as with tools that name genes `g1`, `g2`, and so on, took its terms and coordinates from the first genome read.
- **Empty annotations.** RefSeq-style IDs such as `gene-AT1G01010` were not matched, so `append_annotations` and `dnds_ideogram` found no annotations or coordinates. It now also stops if no IDs match.
- **Lost regions.** A headerless regions file lost its first region in `dnds_summary` and `dnds_contrast`.
- **False positives (`term_enrichment`, `ipr_enrichment`).** `min_pos` removed terms before multiple-testing correction, so a term's own outcome decided whether it counted as a test, and `p_adj` was far too small. Correction now spans every term meeting `min_total` (and `max_prop`), and `min_pos` only chooses which rows are written. Expect fewer significant terms. Evidence: `docs/validation/enrichment.md`.
- **Lost annotations (`append_annotations`, `dnds_ideogram`).** A `#` inside a GFF3 attribute, which is legal, cut off the rest of that line, and any terms on it, with no warning. Only a `#` at the start of a line is now a comment. Sequence after `##FASTA` is no longer read as features.

`extract_cds` regenerates old outputs automatically. `calculate_dnds` keeps an existing result but tells you it may be out of date. Add `--overwrite` to recalculate.

## New

- `dndsr example` and `dndsr verify_example` (`dndsr_example()` and `verify_example()` in R) run a designed example and check it against independently established values.
- `extract_cds` writes a QC table, and excludes CDS with in-frame stops or lengths not divisible by 3. `--keep-internal-stops true` keeps them.
- `calculate_dnds` records software versions, parameters, and input hashes, and notices when inputs have changed.
- New documentation: tutorials, output files, interpretation, and validation evidence. A portable Agent Skill is in `skills/dndsr/`.
- `tools/dndsr-install install --bind` makes other folders available in the container.
- Command names accept hyphens: `dndsr extract-cds`.
- `ipr_enrichment` works without internet access, using its bundled InterPro list, and says so.

## Behavior changes

- Failures now stop with an error and a nonzero exit code: a failed parallel worker, a missing input file, an unknown command, or an unknown option. These could previously look like success.
- `--warnings` defaults to `summary`, not `off`.
- Option values are kept as typed: `none` is no longer treated as unset (so `--fdr-method none` works), and names such as `007` and paths containing commas are preserved.
- `filter_expr` that cannot be evaluated is now an error in every command, instead of running unfiltered in some. Rows where it gives NA are removed.
- Each gene's CDS is its longest valid isoform.
- **Default changed: `go_enrichment` now corrects `p_adj` by BH**, once across every tested term in all requested ontologies, for each comparison and side. It was a copy of `raw_p`. New options keep the old or other behavior: `p_adjust = "none"` (`--p-adjust none`), and `adjust_scope = "per_ontology"` (`--adjust-scope per_ontology`). New columns `p_adjust_method`, `adjust_scope`, and `n_tested`. Expect far fewer terms at `p_adj` ≤ 0.05: on a public genome pair, 4 rather than 31. BH does not guarantee nominal error control under all conditions: under a null keeping dN/dS linked to gene length and dS, 9.5% of runs had a false term. Significant terms remain exploratory. Evidence: `docs/validation/enrichment.md`.
- **Default changed: `ipr_enrichment` now corrects once across all eligible InterPro entry types**, including with `method = "parent_child"`, which previously did not support this. `adjust_scope = "per_type"` (`--adjust-scope per_type`) keeps correction within each type. New column `adjust_scope`. On a public genome pair, 15 significant terms rather than 20.
- `go_enrichment` no longer stops with an error when an ontology has no positive genes.
- `go_enrichment`: `enrichment` now has the same definition as the other enrichment commands, the proportion among positives divided by the proportion among other genes.
- `ipr_enrichment` with `method = "parent_child"`: corrected the removal of genes explained by significant child terms, and terms with no parent or child in the tested set are now tested.
- `ipr_enrichment` with stratification: terms of unknown type are no longer tested in every stratum.
- `ipr_enrichment` and `term_enrichment`: new columns `p_adjust_method` and `n_tested`, the number of tests corrected for. It can exceed the number of rows written, so recalculating `p_adj` from the written rows will not match. A type with no positive genes counts toward `n_tested` under `adjust_scope = "global"`.
- `go_enrichment(include_definition = FALSE)` no longer stops with an error.
- `append_annotations`: terms percent-encoded as GFF3 allows, such as `GO%3A0000001`, are now recognized.
- `dnds_ideogram`: dN/dS exactly 1 no longer counts as positive, matching other commands.
- Annotation term patterns no longer match inside other identifiers, and `KEGG:K00001` and `K00001` are the same term.
- `dnds_state_contrast --level gene` is disabled and stops with an error, because it gave no meaningful result: a single table returned an odds ratio of 1 and p = 1 whatever the data.

## Dependencies

- The bundled Arial font is replaced with Liberation Sans Bold (SIL Open Font License). Plots look nearly the same.
- `tools/environment.yml` gives a tested conda installation.
- `orthologr` moved to `Suggests`, and `calculate_dnds` explains how to get it if missing. The orthologr patch is no longer needed.
- `tools/Dockerfile` pins its base image and tools, and installs dndsR into the image. It could not previously be rebuilt, because upstream orthologr had absorbed the patch.
