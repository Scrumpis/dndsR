# Output files

All outputs for a comparison go in `<output_dir>/<comparison_name>/`. Contrasts go in `<output_dir>/contrast/`. Tables are tab-separated.

## Records, reuse and empty results (v0.4.1)

Every unit of output (one genome's CDS, one comparison's dN/dS or annotated table, one comparison side's enrichment, one contrast) has a `*_record.json` beside it, written last:

| Field | Meaning |
|---|---|
| `step`, `step_version`, `record_version`, `status` | The command, the version of its output format and meaning, the record format, and `complete` |
| `inputs`, `input_paths` | MD5 (taken before the step read them) and path of every input file; paths inside the unit's folder are relative to it |
| `input_records`, `input_steps`, `input_targets` | For each input that is itself a dndsR output, the record that lists it and the step that made it; for every input, where its path led (a link's target; relative when it lies inside the output folder, so a moved folder still matches), which later steps check |
| `identities` | What else the result depends on: genome and annotation MD5s carried from earlier steps, software versions and executables (with MD5), resource releases and content MD5s, how gene IDs were matched (`gene_id_correspondence` in contrasts) |
| `settings` | Every setting that affects the result, after validation, with defaults filled in; a data frame given as a setting is recorded by the MD5 of its content |
| `rng` | The random-number generator and an MD5 of its state when the step started (bootstrap intervals depend on it; a session's generator is seeded first if it was not yet) |
| `counts` | What was found: rows kept, terms tested and reported, and for a table with no rows, or a unit that was retired, why (`status`) |
| `files` | The files this unit owns, with their MD5s |

- **Reuse.** Only `calculate_dnds` reuses a result, when its record matches the CDS, genomes, annotations, effective settings and software exactly, and every file it lists is unchanged; otherwise it stops and says what differs (`--overwrite` recomputes). Every other step recomputes on every run; `overwrite` is kept for compatibility and ignored there.
- **Checks before use.** Before a step reads a file that dndsR made, it checks the file against its record, and then every input of that record, and their records in turn (each of the step recorded for it), back to the genomes and annotations: each must exist with its recorded MD5, and each record must be complete and of the current format and step version. In batch mode the records must also name the comparison file's current genomes and GFFs, and every genome or GFF the comparison file names must exist. A record that lists the file but is incomplete, or a malformed record beside it, stops the run too. Anything else stops the run, naming the step to rerun; a summary or enrichment of an annotated table whose dN/dS table, CDS or genome has changed since is refused. Records hold absolute paths for inputs outside the unit's folder, so a moved genome is reported as missing: rerun from `extract_cds`. A file given to a command directly, with no record, is an external input: its record says so; a file that an interrupted or running publication is moving (`<record>.pending` beside it) is refused instead. Inputs are identified by the path the step reads; a path that is a symbolic link must still lead where it led, and the folders a step picks files from by name must still list the same files, when it publishes. Records of an earlier format (before this version) are refused: rerun the steps that made them.
- **Inputs that change during a run.** The MD5 of each input, and of every upstream file and record checked, is taken before the step reads them and again before publication; if any differs, nothing is published.
- **Replacing outputs.** A unit is written to a private staging folder, then swapped in for the files its previous record owned, with the record last; a failure restores the previous outputs. Engines that write to their working folder (orthologr's kept alignments and files of discarded sequences) run in the staging folder, so their files belong to the unit too. A file is replaced or retired only if it is the unit's own: listed by its previous record (of the same step) and unchanged since. A recorded file that has been changed or replaced since is left in place, with a warning, and stops the run if a new output would overwrite it. **A file without a record is never replaced, whatever it contains** (outputs of dndsR before v0.4.1 included): the step stops, naming the files, and nothing changes; move them, or use a new output folder. Nothing is written or removed through a symbolic link. Logs, notices and InterPro provenance, written beside the outputs, are listed in the folder's `.dndsr-files.json` (as being written, then with their MD5); one is rewritten only if that list holds it unchanged, or as being written by a run that was interrupted. A `<record>.lock` folder means another process is writing the unit, or one was interrupted: if none is running, remove the lock and run again. A publication interrupted part-way leaves `<record>.pending`, naming a backup folder; the next run of the unit uses it to finish the clean-up, or to put the previous files and record back, and stops instead, keeping the backup, if anything else now stands where they belong.
- **Units no longer produced.** An automatic contrast that a rerun skips (its query genomes now differ) is retired: its files are removed and its record says why. Enrichment units are per comparison side: running one side leaves the other side's results, whose record still describes the settings they were made with.
- **Empty results.** A table with nothing to report (no genes after filtering, no positive genes, no term reaching the thresholds, no InterPro entry type with a reported term, no matched genes in a contrast) is written with its header (the full set of columns of a non-empty table) only, and its record's `counts` says why.

## extract_cds

| File | Contents |
|---|---|
| `<genome>_CDS.fasta` | One CDS per gene (or per transcript with `--group-by tx`), named by ID |
| `<genome>_AA.fasta` | Translated proteins, with `--export-proteins` |
| `<genome>_CDS_qc.tsv` | One row per gene or transcript, including those not written |
| `*_extract_cds.log` | Log for each genome |

QC columns: `id`, `transcript` (the isoform used), `n_isoforms`, `length_nt`, `multiple_of_3`, `internal_stop` (in-frame stop; NA if the length is not a multiple of 3), `written`.

## calculate_dnds

`<comparison>_dnds.tsv` has one row per orthologous pair.

| Column | Meaning |
|---|---|
| `query_id`, `subject_id` | Reciprocal best hit pair |
| `dN` | Nonsynonymous substitutions per nonsynonymous site |
| `dS` | Synonymous substitutions per synonymous site |
| `dNdS` | dN divided by dS. NA where dS is 0 or the estimate is unavailable |
| `perc_identity` to `score_raw` | DIAMOND statistics for the protein alignment, including `q_len`, `s_len`, `qcov`, and `evalue` |

`<comparison>_dnds_provenance.json` records versions, parameters, and MD5 hashes of the CDS inputs.

## append_annotations

`<comparison>_dnds_annot.tsv` adds to the above: `q_attributes`, `s_attributes`, `q_<term>`, and `s_<term>` for terms found (`ipr`, `go`, `kegg`, `panther`, `pfam`, `tigrfam`, `cog`, plus any `--custom` patterns), and `q_gff_seqname`, `q_gff_start`, `q_gff_end` with their `s_` equivalents. `q_` means query and `s_` means subject.

## Enrichment

| Command | Table |
|---|---|
| `ipr_enrichment` | `<comparison>_<q or s>_IPR_<ENTRY_TYPE>_enrichment.tsv`, one per entry type |
| `term_enrichment` | `<comparison>_<q or s>_<TERM>_enrichment.tsv` |
| `go_enrichment` | `<comparison>_<q or s>_GO_<ontology>_topGO_<algorithm>_<statistic>.tsv` |
| `covariate_enrichment` | `<comparison>_<q or s>_<GO or IPR>_covariate_enrichment.tsv` |

Each command also writes a plot, and a log for each side. `go_enrichment` and `term_enrichment` also write `<comparison>_go_enrichment_notice.json` or `<comparison>_term_enrichment_notice.json`, with the calibration notice, the dndsR version, and the settings. Their tables do not change.

The tested groups: positive genes have `dNdS > pos_threshold` (default 1), and the rest are other genes passing the filter (`dNdS` not NA and below `max_dnds`, default 10).

- `ipr_enrichment` and `term_enrichment`: `pos_count`, `nonpos_count`, `pos_total`, `nonpos_total`, `total_count`, `odds_ratio`, `ci_lower`, `ci_upper`, `p_value` (one-sided Fisher's exact test, not corrected for multiple testing), `p_adj` (corrected by `p_adjust_method`), `p_adjust_method`, `n_tested`, `enrichment`, and in `ipr_enrichment` `adjust_scope`: `global` (one family across all eligible entry types, the default), `per_type`, `pooled` (with `stratify_by_type = FALSE`), or `none`.
- Correction spans every term meeting `min_total` and, for `ipr_enrichment`, `max_prop`. `n_tested` is that number. `min_pos` then chooses which rows are written, so a table usually has fewer rows than `n_tested`, and `p_adj` cannot be recalculated from the rows alone.
- `covariate_enrichment`: `term`, `term_type`, `ontology`, `term_name`, `threshold` (the dN/dS above which a gene is positive), `universe` and `pos_total` (annotated and positive genes in that universe), `total_count`, `pos_count`, `expected` (positive genes predicted from length and dS), `obs_over_expected`, `fisher_p` (without adjustment, for comparison, and not corrected), `p_value` (adjusted, not corrected), `p_adj` (BH across `n_tested` terms, in all ontologies of that table), `n_tested`, and `model`. `min_pos` chooses which rows are written, after correction.
- `go_enrichment`: `annotated`, `significant`, `raw_p` (topGO's p-value for the chosen `algorithm`, not corrected for multiple testing), `p_adj`, `p_adjust_method`, `adjust_scope`, `n_tested`, `enrichment`. By default `p_adj` is BH across every tested term in all requested ontologies, for one comparison and side, and `n_tested` counts them, so it exceeds a table's rows. With `adjust_scope` `per_ontology`, each ontology has its own family. With `p_adjust_method` `none`, **`p_adj` equals `raw_p`**, `adjust_scope` is `none`, and `n_tested` is still the family's size.
- `enrichment` everywhere is the proportion of positive genes with the term divided by the proportion of other genes with it.

## dnds_ideogram

`*_ideogram_input.tsv` (input with coordinates), and one SVG and PNG per side.

## dnds_summary

`<comparison>_dnds_summary.tsv` has `scope` (`global` or `regional`), `side`, `region_status` (`all`, `region`, or `background`), counts of rows removed (`n_removed_na`, `n_removed_ge_max`), `n`, `mean_dnds`, `median_dnds`, `sd_dnds`, `se_dnds`, `ci_lower`, `ci_upper`, and `p_value`. The `normal` CI uses mean ± 1.96 SE, which is too narrow for small `n`, so prefer `--ci-method bootstrap` there.

## dnds_contrast

`contrast/<contrast>_<mode>_<sides>_dnds_contrast.tsv` has `n` paired genes, `mean_dnds_A`, `mean_dnds_B`, `mean_delta` (A minus B), `delta_ci_lower`, `delta_ci_upper`, `wilcox_p_value` (paired signed-rank), `n_pos_A`, `n_pos_B`, `discordant_Apos_Bnon`, `discordant_Anon_Bpos`, `mcnemar_p_two_sided`, and `binom_p_A_gt_B_on_discordant`. No multiple-testing adjustment is applied across contrasts.

Genes of the two comparisons are paired by the focal gene ID. From v0.4.1, batch mode pairs two comparisons only when their focal sides are the same genome and annotation, as recorded when each table was made: automatic all-pairs contrasts skip and list pairs that differ, and an explicit contrast between them stops. `--assume-shared-ids` (`assume_shared_ids = TRUE`) allows it when the IDs are harmonized across genomes; the record's `gene_id_correspondence` then says the correspondence was assumed. In single mode without records, the record says it was not verified.

## dnds_state_contrast

`--level gene` is disabled, because its results were not meaningful. The default, `--level pairwise`, classifies each row as Positive, Neutral, or Purifying and compares groups given by a `group` column in `--dnds-table-file`. `<label>_dnds_state_contrasts.tsv` has `state`, `groupA`, `groupB`, `model`, `log_or`, `se`, `p_value`, `p_adj`, `odds_ratio` (A relative to B), `or_ci_lower`, and `or_ci_upper`.
