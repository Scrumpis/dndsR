# dndsR commands

Every command is also an R function with the same name and options, except `example`, which is `dndsr_example()`. `phylo_prepare` takes `--orthogroup-file`, `--species-tree-file`, `--foreground-file`, one of `--genome-file` or `--cds-file`, and optionally `--gene-tree-dir`, `--gene-tree-mode`, `--run-name` (default `prepared`), `--min-taxa`, `--terminal-stops`, `--mafft-strategy`, and `--mafft`. `phylo_busted` takes `--prepared-dir`, or `--alignment-dir`, `--species-tree-file`, and `--foreground-file`; and optionally `--gene-tree-dir`, `--gene-tree-mode`, `--run-name` (default `busted`), `--seed`, `--extra-seeds`, `--hyphy-cpu`, `--hyphy`, and HyPhy's settings (`--srv`, `--multiple-hits`, `--rates`, `--syn-rates`, `--error-sink`). Outputs go in `<output_dir>/<run_name>/`. Use `dndsr <command> --help` for arguments.

| Command | Documented purpose |
|---|---|
| `split_comparisons` | Split genomes by subgenome or haplotype and write a new comparison file |
| `extract_cds` | Extract CDS or proteins from FASTA and GFF3 |
| `calculate_dnds` | Calculate dN/dS with `orthologr`. `--dnds-method` is `Comeron` (default), `NG`, `LWL`, `LPB`, `MLWL`, `YN`, or `MYN`; the others need KaKs_Calculator, which images up to v0.4.0 lack. From v0.5.0 it also runs an experimental McDonald-Kreitman test when the comparison row has `snp_file` and `snp_side` |
| `append_annotations` | Add GFF attributes and coordinates to dN/dS results |
| `ipr_enrichment` | InterPro term enrichment under positive selection |
| `go_enrichment` | Gene Ontology enrichment with topGO |
| `term_enrichment` | Enrichment of other terms, such as KEGG or PANTHER |
| `covariate_enrichment` | GO and InterPro enrichment adjusted for gene length and dS. `--pos-threshold` takes a number or a quantile such as `q0.95` |
| `dnds_ideogram` | Ideogram of binned dN/dS across a genome |
| `dnds_summary` | dN/dS distributions and statistics, optionally by region |
| `dnds_contrast` | Contrasts between comparisons |
| `dnds_state_contrast` | Contrasts of selection states between groups; `--level gene` is disabled |
| `phylo_prepare` | Codon alignments and labelled trees from genomes or CDS and orthogroups. Experimental, v0.5.0 and later; needs MAFFT |
| `phylo_busted` | HyPhy BUSTED tests across species on chosen branches, corrected across orthogroups. Experimental, v0.5.0 and later; needs HyPhy 2.5.103 |
| `phylo_branch_omega` | PAML codeml branch models: one omega per branch (free-ratio), foreground against background (two-ratio), with likelihood-ratio tests. Experimental, development code; needs PAML 4.10.10 (`--codeml`) |
| `phylo_absrel` | HyPhy aBSREL: episodic positive selection per branch (`--branches all` or `foreground`), with per-gene and per-lineage corrections. Experimental, development code; needs HyPhy 2.5.103 |
| `phylo_relax` | HyPhy RELAX: relaxation (`k < 1`) or intensification (`k > 1`) of selection on test against reference branches (column `set` in the foreground file). Experimental, development code; needs HyPhy 2.5.103 |
| `phylo_summarize` | Lineage tables from the three runs above: pooled omega, coverage, diagnostics, matched lineage pairs, and branch identifiers for joining lineage traits. Experimental, development code |
| `phylo_example` | Copy a bundled phylogenetic example (`--type genomes`, the default, or `alignments`) |
| `verify_phylo_example` | Check a phylogenetic example against its design and HyPhy run directly |
| `example` | Copy the bundled example to a folder |
| `verify_example` | Check example results against independent values |

## Global options

| Option | Meaning |
|---|---|
| `-c`, `--comparison-file` | Comparison file for batch mode |
| `-t`, `--threads` | Workers |
| `-o`, `--output-dir` | Output directory |
| `-v`, `--verbose` | Verbose logging |
| `-w`, `--warnings` | `off`, `summary`, or `all` |
| `--unique-pairs` | v0.5.0 and later. With `-c`, skip a row that repeats an earlier genome pair (same FASTA and GFF files), in either order, unless it carries its own McDonald-Kreitman inputs. Give it to every step of one analysis |

Option and command names accept `-` or `_` as separators. Unknown options are errors.

## Comparison file

Whitespace-delimited with one comparison per row: `comparison_name query_fasta query_gff subject_fasta subject_gff`, with optional development-code columns `snp_file` and `snp_side` (`query` or `subject`), which turn on the McDonald-Kreitman test; in a file without a header they are columns 6 and 7. Paths containing spaces must be double-quoted.

```
sp1_v_sp2 ./path_to/sp1.fasta ./path_to/sp1.gff ./path_to/sp2.fasta ./path_to/sp2.gff
```

The default `calculate_dnds` output path, from the code, is `<output_dir>/<comparison_name>/<comparison_name>_dnds.tsv`. With `snp_file`, also `<comparison_name>_mk.tsv` and `<comparison_name>_mk_pooled.tsv` there.
