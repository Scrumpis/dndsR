# Advisory: gene IDs can be silently altered in dN/dS tables (v0.2.0 to v0.4.0)

**Affected (verified):** `calculate_dnds` in v0.2.0, v0.3.0 and v0.4.0 (v0.1.0 calls the same dependency and was not tested). **Not yet released:** the fix.

## What happens

When sequence names look like numbers or dates (for example the *Glycine max* gene names `1-3-1A` and `100801599`), the `query_id` or `subject_id` columns of `<comparison>_dnds.tsv` can contain `NA` or altered values, **and the run reports success**. Other runs stop with `Can't join x$query_id with y$query_id due to incompatible types`.

One such name can damage other genes' IDs. In one real comparison every one of 17,164 `subject_id` values was `NA`.

- **Cause:** the dependency `orthologr` reads each pair's result with type guessing (`data.table::fread`) and stacks the pairs, so the type guessed for one name is applied to the others.
- **Not affected in the tests made:** dN, dS and the pairing itself matched a run with plain names. The damage is to the IDs.
- **Consequences:** genes lose or get wrong annotations; enrichment, ideograms, summaries and comparisons built from the table are wrong or incomplete. `append_annotations` (v0.3.0, v0.4.0) stops only if no query ID or no subject ID at all is found; partial losses pass with a message.
- **Also:** in these releases, later commands read dN/dS tables with R's default type conversion, which can change an ID column made entirely of number-like or `T`/`F` values (for example dropping leading zeros).

## Reproduce

`tools/dev/validation/orthologr-id-repro.R` (synthetic data; uses only `orthologr`). With one subject named `1-3-1` among `sb`, `sc`, `sd`, the result's subject IDs are `1-03-01`, `NA`, `NA`, `NA`. Reproduced in the v0.2.0 image (orthologr 0.4.2) and the v0.3.0 and v0.4.0 images (orthologr 0.4.3).

## A second defect: two genomes with the same file name (batch mode)

In the same releases tested (code inspected in v0.4.0, reproduced on development code before the fix), `extract_cds` with a comparison file silently skips the second genome when query and subject FASTA files have the same file name in different folders: both sides of the comparison then use one genome. **If your query and subject files shared a name, rename one and rerun from `extract_cds`.**

## Check your results

Every `query_id` and `subject_id` must be the first word of a header in the CDS files that were compared. From R:

```r
check <- function(table, query_cds, subject_cds) {
  ids <- function(f) sub("^>([^[:space:]]*).*$", "\\1", grep("^>", readLines(f), value = TRUE))
  t <- read.delim(table, colClasses = "character", quote = "", comment.char = "", na.strings = character())
  stopifnot(c("query_id", "subject_id") %in% names(t), nrow(t) > 0)
  c(rows = nrow(t), bad_query = sum(!t$query_id %in% ids(query_cds)), bad_subject = sum(!t$subject_id %in% ids(subject_cds)))
}
check("X/X_dnds.tsv", "X/query_CDS.fasta", "X/subject_CDS.fasta")
```

Both `bad_` counts must be 0. If they are not, do not use that table or anything derived from it. **Passing is necessary, not sufficient:** an ID changed into another gene's name (for example `007` into `7` when both exist), swapped or missing rows cannot be detected this way. If your names look like numbers or dates, rerun from the original inputs.

## What to do

- **Until a fixed release:** give such sequences a letter prefix in both CDS files before `calculate_dnds` (and keep the mapping to restore the names for annotation), then run the check.
- **Development code:** `calculate_dnds` gives every sequence a temporary identifier, restores your original names in the tables, codon alignments and discarded-sequence files, checks them, and warns when an existing table has IDs not found in the inputs. No renaming is needed. Workarounds in released versions: if you add a prefix, add it to **every** name in both files (prefixing only some can collide), and apply the same mapping to annotation.
