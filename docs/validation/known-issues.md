# Known issues

Open issues that affect results or use. Fixed defects are in [NEWS](../../NEWS.md).

## Scientific

| Issue | Status | What to do |
|---|---|---|
| `dnds_state_contrast --level gene`: confirmed by running that a single table gives no effect by construction (log odds 0, p = 1), and that genes in separate files are not combined. See `docs/dev/state-contrast-design.md` | **Disabled: stops with an error.** Redesign is a scientific decision | Use `--level pairwise` with a `group` column |
| `dnds_state_contrast` regions use a different coordinate convention from `dnds_summary`: BED starts are not converted | Documented in its help | Check your coordinates |
| Zero-cell state contrasts produce no row, shrinking the multiple-testing family; mixed-model warnings are suppressed | Open | Treat `dnds_state_contrast` results as exploratory |
| Default CDS with a first exon of nonzero GFF phase (partial genes) are not trimmed to frame | Open; they are often excluded by the in-frame stop check. Rare in RefSeq: 7 of 39,161 *A. lyrata* transcripts, 0 *A. thaliana*, 4 *C. rubella*, and 8 *B. rapa* | Count them: [publication protocol](../publication-protocol.md) |
| `split_comparisons --mode haplotype` treats any trailing `_<number>` as a haplotype, so `scaffold_12` becomes haplotype 12 | Open. It warns above 8 labels | Check the labels it reports |
| `go_enrichment`, `ipr_enrichment`, and `term_enrichment` do not correct for gene length, dS, annotation completeness, or dependence between genes. Under simulated evolution with no link to annotation, false terms reached 43% of `go_enrichment` runs and 70% for Fisher's test on GO. See [enrichment-confounding.md](enrichment-confounding.md) | Defaults unchanged. Both `go_enrichment` and `term_enrichment` warn on every run and record it in a `_notice.json` file. `covariate_enrichment` adjusts for length and dS, and was confirmed on new seeds and a held-out pair | Report terms from `covariate_enrichment`. See [interpretation](../interpretation.md) |
| Default `go_enrichment` exceeds 5% under the null that keeps dN/dS linked to gene length and dS: 9.5% (7.0–12.8) of runs have a false term, on a real genome pair, and 1% under the other two nulls. One broad term, extracellular region, accounts for most of it, and 3.0% without it. See [enrichment calibration](enrichment.md#go-enrichment) | Accepted for v0.3.0 by the maintainer. Later simulation shows a larger excess; see the row above | BH does not guarantee nominal error control under all conditions. Treat significant terms as exploratory, not as validated evidence of selection. Check the genes' lengths and dS |
| `adjust_scope = "per_type"` in `ipr_enrichment` and `"per_ontology"` in `go_enrichment` correct each table separately, with higher rates across tables, as does `term_enrichment` across its term types | Documented | Do not pool these tables as corrected together. The defaults of `ipr_enrichment` and `go_enrichment` span all their tables |
| A dN/dS has no uncertainty attached, and `Comeron95` truncates undefined terms without flagging them | Open; see `docs/dev/ROADMAP-1.0.md` | See [interpretation](../interpretation.md) |
| Fixed 1.96 in normal confidence intervals; dependence between genes; no adjustment across contrasts | Documented | See [interpretation](../interpretation.md) |

Interpretation limits and the estimator's bias are covered in [interpretation](../interpretation.md) and [estimator validation](estimators.md).

## Software

| Issue | Status |
|---|---|
| v0.2.0 to v0.4.0 can alter gene IDs that look like numbers or dates (fixed in development code; not yet released) | Check old tables: [advisory](../advisories/gene-id-integrity.md) |
| v0.2.0 to v0.4.0: batch `extract_cds` silently merges two genomes with the same file name (fixed in development code) | Give query and subject files different names |
| GFF3 IDs that differ only by a type prefix (`gene-A` and `A`) are merged by annotation, and percent-encoded IDs (`a%2Cb`) are decoded by extraction but not by annotation | Open. Avoid such IDs; check unmatched-gene messages |
| Contig, region, comparison, contrast and orthogroup names that look like numbers (`001`, `007`) or `NA` are still read with type guessing by several commands, so `001` and `1` can merge | Open. Use names that start with a letter |
| The published image, `v0.2.0`, predates this code. It works with the current code on the tested example. A new image is needed for each release | Needs maintainer approval to publish |
| What was run on which route is in [installation](installation.md) | See there |
| A `git pull` in the clone reinstalls dndsR automatically on the next run, so the analysis version can change silently. Provenance records the version | Open; pin a tag for production analyses |
| `--threads` gives `append_annotations` no speedup, and `extract_cds` and the enrichment commands use at most 2 workers per comparison. See [thread scaling](performance.md) | Open |
| `calculate_dnds` needs about 1 GB per core. Called from an R session that already ran the workflow, 32 cores was killed at 96 GB with an unclear error | Open; use fewer cores or a fresh session |
| Windows runs sequentially and has not been tested | Open |

## Sequence names

Tested on a designed two-gene genome compared with itself through `extract_cds` and `calculate_dnds` (DIAMOND 2.1.14, orthologr 0.4.3, v0.4.0 image), with gene IDs `g<c>1` and `g<c>2` for each character `<c>`, at the commit that adds this section:

| Names | Result before the check | Now |
|---|---|---|
| Containing a space or tab | Failed: "could not be translated properly" or "No orthologs could be found" | `extract_cds` stops and names them |
| Starting with an NCBI database tag: `gnl\|JCVI\|g1`, `ref\|g1\|`, `sp\|P1\|g1` | Failed: "Please check the correct path to Comeron" | `extract_cds` and `calculate_dnds` stop and name them |
| `gi\|1\|ref\|g1` | **No error, and an empty dN/dS table** | Stopped, as above |
| `lcl\|g1`, `x\|g1`, and `\| / \ ; & $ `` ` `` ' " ( ) < > * ? [ ] { } ! # ~ ^ + = , @ % :` inside a name | Both pairs found, names intact | Unchanged |

Other NCBI tags from NCBI's documented list (`tr`, `gb`, `emb`, `dbj`, and others) are refused too; they were not each tested. In the *A. thaliana* RefSeq annotation, 3,912 transcript IDs start with `rna-gnl|JCVI|`, but none of them has a CDS, so no CDS name is affected; gene IDs there and in *A. lyrata* contain none of these characters. `calculate_dnds` checks only the first word of each name, because text after whitespace in a FASTA header is a description; whether such descriptions work has not been tested.
