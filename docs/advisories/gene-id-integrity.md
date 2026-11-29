# Advisory: gene IDs can be silently altered in dN/dS tables (v0.2.0 to v0.4.0)

**Affected:** `calculate_dnds` in every release so far (v0.2.0, v0.3.0, v0.4.0). **Not yet released:** the fix.

## What happens

When sequence names look like numbers or dates (for example the *Glycine max* gene names `1-3-1A` and `100801599`), the `query_id` or `subject_id` columns of `<comparison>_dnds.tsv` can contain `NA` or altered values, **and the run reports success**. Other runs stop with `Can't join x$query_id with y$query_id due to incompatible types`.

One such name can damage other genes' IDs. In one real comparison every one of 17,164 `subject_id` values was `NA`.

- **Cause:** the dependency `orthologr` reads each pair's result with type guessing (`data.table::fread`) and stacks the pairs, so the type guessed for one name is applied to the others.
- **Not affected in the tests made:** dN, dS and the pairing itself matched a run with plain names. The damage is to the IDs.
- **Consequences:** genes lose or get wrong annotations; enrichment, ideograms, summaries and comparisons built from the table are wrong or incomplete. `append_annotations` stops only if no subject ID at all is found.
- **Also:** in these releases, later commands read dN/dS tables with R's default type conversion, which can change an ID column made entirely of number-like or `T`/`F` values (for example dropping leading zeros).

## Reproduce

`tools/dev/validation/orthologr-id-repro.R` (synthetic data; uses only `orthologr`). With one subject named `1-3-1` among `sb`, `sc`, `sd`, the result's subject IDs are `1-03-01`, `NA`, `NA`, `NA`. Reproduced in the v0.2.0 image (orthologr 0.4.2) and the v0.3.0 and v0.4.0 images (orthologr 0.4.3).

## Check your results

Every `query_id` and `subject_id` must be the first word of a header in the CDS files that were compared. From R:

```r
check <- function(table, query_cds, subject_cds) {
  ids <- function(f) sub("^>([^[:space:]]*).*$", "\\1", grep("^>", readLines(f), value = TRUE))
  t <- read.delim(table, colClasses = "character", quote = "", comment.char = "", na.strings = NULL)
  c(rows = nrow(t), bad_query = sum(!t$query_id %in% ids(query_cds)), bad_subject = sum(!t$subject_id %in% ids(subject_cds)))
}
check("X/X_dnds.tsv", "X/query_CDS.fasta", "X/subject_CDS.fasta")
```

Both `bad_` counts must be 0. If they are not, do not use that table or anything derived from it.

## What to do

- **Until a fixed release:** give such sequences a letter prefix in both CDS files before `calculate_dnds` (and keep the mapping to restore the names for annotation), then run the check.
- **Development code:** `calculate_dnds` gives every sequence a temporary identifier, restores your original names in all outputs, checks them, and warns when an existing table looks damaged. No renaming is needed.
