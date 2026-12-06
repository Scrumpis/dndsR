# Advisory: silent data-integrity defects in dndsR v0.2.0 to v0.4.0 (fixed in v0.5.0)

Four defects let a run succeed while genes, genomes, or names were mixed up. Upgrading does **not** repair files already written: check, then rerun from the original genomes and GFFs.

| # | Trigger | What is wrong | Verified in |
|---|---|---|---|
| 1 | Sequence names that look like numbers or dates (*Glycine max* `1-3-1A`, `100801599`) | `query_id` or `subject_id` values in `_dnds.tsv` are `NA` or altered | v0.2.0, v0.3.0, v0.4.0 |
| 2 | Query and subject genome FASTA files have the same file name, ignoring the last extension (`a/genome.fa`, `b/genome.fasta`) | `extract_cds` writes **one** genome and uses it for both sides | v0.2.0, v0.3.0, v0.4.0 |
| 3 | Contig, comparison, or contrast names that change when read as a value (`001`, `007`, `1e5`, `T`) | names are renamed; a region on contig `001` can match no gene | v0.4.0 (reproduced) |
| 4 | Two unrelated features whose GFF IDs differ only by a type prefix (`gene-A` and `A`) | annotation merges them; both genes get wrong coordinates and terms | v0.4.0 (reproduced; occurs in public RefSeq annotation) |

v0.1.0 has the same file-naming code as defect 2 and calls the same dependency as defect 1; it was not run.

## 1. Gene IDs (`calculate_dnds`)

- **Cause:** the dependency `orthologr` guesses each pair's column types (`data.table::fread`). One unusual name can turn other genes' IDs into `NA`. Some runs stop with `Can't join x$query_id with y$query_id due to incompatible types` instead.
- **Not changed in the tests made:** dN, dS, and the pairing.
- **Downstream:** lost or wrong annotations, and so wrong enrichment, ideograms, regional summaries, and contrasts.

## 2. Same file name (`extract_cds`)

- Batch mode (`-c`): both sides are the **query** genome. Single mode: the query genome, or with `--overwrite` the **subject** genome.
- `calculate_dnds` then succeeds: in the reproduction all 34 genes paired with themselves, with dN = 0 and dS = 0.
- **Downstream:** every value from that comparison is meaningless.
- `calculate_dnds` given two different CDS files with one name stopped with "No orthologs could be found": loud, not silent.

## 3 and 4. Names and GFF IDs

- Affects commands that read comparison, contrast, region (BED) or FASTA index files and annotated tables (3), and `append_annotations` and `dnds_ideogram` (4).
- **This happens in real annotation.** In public potato RefSeq, exon 2 of one transcript (`exon-NM_001288286.1-2`) shares a key with a duplicated gene's transcript (`rna-NM_001288286.1-2`): copies of `LOC102596766` and `LOC102585603` are affected. Many RefSeq genomes have similar collisions among tRNA genes, which never appear in dN/dS tables.
- Percent-encoded GFF IDs (`ID=a%2Cb`) are still not matched by annotation; the run says how many genes were not found. Not fixed.

## Check your results

```r
# 1. Every ID must be the first word of a header in the CDS file that was compared.
check_ids <- function(table, query_cds, subject_cds) {
  ids <- function(f) sub("^>([^[:space:]]*).*$", "\\1", grep("^>", readLines(f), value = TRUE))
  t <- read.delim(table, colClasses = "character", quote = "", comment.char = "", na.strings = character())
  stopifnot(c("query_id", "subject_id") %in% names(t), nrow(t) > 0)
  c(rows = nrow(t), bad_query = sum(!t$query_id %in% ids(query_cds)), bad_subject = sum(!t$subject_id %in% ids(subject_cds)),
    self_pairs = sum(t$query_id == t$subject_id))
}
# 2. TRUE means the two genomes shared one extracted file.
shared_name <- function(query_fasta, subject_fasta) {
  stem <- function(f) tools::file_path_sans_ext(basename(f))
  stem(query_fasta) == stem(subject_fasta) & normalizePath(query_fasta) != normalizePath(subject_fasta)
}
# 3. Names that would be rewritten. Give it contig names, comparison names, or contrast names.
renamed <- function(x) Filter(function(v) { y <- type.convert(v, as.is = TRUE); is.na(y) || !identical(as.character(y), v) }, unique(x[!is.na(x) & x != "NA"]))
# 4. Gene IDs that collide once the type prefix is removed.
collides <- function(gff) {
  g <- read.delim(gff, header = FALSE, comment.char = "#", quote = "", colClasses = "character")
  g <- g[g[[3]] %in% c("gene", "pseudogene", "mRNA", "transcript"), ]
  id <- unique(sub(";.*", "", sub(".*(^|;)ID=", "", g[[9]][grepl("(^|;)ID=", g[[9]])])))
  key <- sub("^(gene|rna|transcript|cds|exon)-", "", id)
  id[key %in% key[duplicated(key)]]
}
check_ids("X/X_dnds.tsv", "X/query_CDS.fasta", "X/subject_CDS.fasta")
shared_name("a/genome.fasta", "b/genome.fasta")
renamed(read.delim("genome.fasta.fai", header = FALSE, colClasses = "character")[[1]])
collides("genome.gff3")
```

- **1:** `bad_query` and `bad_subject` must be 0. Passing is necessary, **not sufficient**: a name turned into another real name (`007` into `7`) or swapped rows cannot be detected. If your names look like numbers or dates, rerun.
- **2:** test the genome paths of every comparison you ran. A folder holding one `*_CDS.fasta` for two species, or a table that is almost all self-pairs, points the same way.
- **3:** an empty result means no name was at risk.
- **4:** this check looks only at gene and transcript lines, and lists a normal RefSeq parent and child (`gene-X`, `rna-X`) too; it can miss collisions through exon lines, as in potato. **No check of an old table is reliable for defect 4**, and v0.5.0 resolves most collisions without a warning. Regenerate every annotated table and ideogram with v0.5.0, in a new folder, and compare the annotation columns with the old ones.

## What to do

- **With v0.5.0:** rerun affected comparisons from `extract_cds`, in a new output folder (v0.5.0 does not write over files it did not record). Defect 2 now stops with a message: rename one genome file. Defect 4 needs no renaming: rerun `append_annotations`. Only a name that fits two different features comes out empty, with a warning.
- **Containers:** the published images contain the dndsR of their release, so images up to v0.4.0 carry the defects. Use the image of v0.5.0 or a later release, or install such a release from a clone (`tools/dndsr-install`). A separate v0.4.1 was planned and not released (2026-12-03): its fixes are all in v0.5.0.
- **If you cannot upgrade yet:** give every sequence a letter prefix in both CDS files (and map it back for annotation); give genome files distinct names; use contig and comparison names that start with a letter.
