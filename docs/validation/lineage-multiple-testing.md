# Multiple testing in the lineage outputs: mixture study (results)

Status: **follow-up to study B, run once to the design fixed before running ([design and audit of definitions](../dev/lineage-multiple-testing.md), commit `48aa75d`).** It answers the maintainer's item 3 of 2026-11-22. Criteria were not changed after results. Recommendations at the end are for the maintainer to decide; no code or default has changed because of them.

**Corrected 2026-11-28 after an independent recomputation (Codex), which reproduced all stage 2 rows and both decisions.** Numbers are unchanged unless stated. Read every "controls" below as *meets the preregistered false-discovery-proportion criterion in these simulations* (upper bound at most 7.5% at q = 5%). It is an observed proportion with a gene-bootstrap interval, not a theorem and not an estimate of the false discovery rate over repeated studies. BH's guarantee needs valid null p-values and independence or a suitable positive dependence (PRDS); this study establishes neither. `p_bh_lineage` families are formed by the exact `species_tree_branches` label: a combined label such as `n2+n5` is its own family and is not added to `n2` or `n5`.

## Runs

| | |
|---|---|
| Frozen library | commit `48aa75d`, image `dndsr_v0.4.0_sha256-f1b42d9d.sif`, HyPhy 2.5.103, PAML 4.10.10 |
| Q-MIX-T8b | cell BMIX without corruption, 8 taxa, 1,000 genes, seed 331; 111 genes selected on t1, t2 and their stem (classes 0.05/0.3/10); aBSREL and branch models on the true alignments |
| Q-MIXh-T8b | cell BMIXh (BMIX's selection with BE3h's homologous indels), seed 332, 1,000 genes, 87 selected; realigned by `phylo_prepare`; aBSREL and branch models |
| Q-MIXh-T8b, true alignment | the same 1,000 genes, aBSREL on their true alignments (diagnostic arm) |
| Nodes | Intel Xeon Gold 6148 only; Slurm 21579083 (2 tasks), 21581106 |
| Cost | 47.2 core-hours allocated (ceiling 50) |
| Summary | `tools/dev/validation/lineage-mt-summary.R`; tables `data/lineage_multiple_testing_{fdr,families}.tsv` |

Truth: a gene is selected or not (`genes.tsv`); a branch test is true only on a foreground branch (from `sim/branch_truth.tsv`) of a selected gene. Each selected gene has 3 true branch tests and 10 null ones.

## False-discovery proportion and power at 0.05

FDP with a 95% gene-bootstrap interval (2,000 resamples, seed 1). **Controls**: upper bound at most 0.075; **fails**: lower bound above 0.05; otherwise inconclusive. Power is the share of true genes, or true foreground branch tests, discovered.

| Output | Error-free (Q-MIX) | Realigned indels (Q-MIXh) | Same genes, true alignment |
|---|---|---|---|
| aBSREL `p_bh_lineage`, all families pooled | 181 disc., FDP 1.1% (0-2.9), **controls**; power 53.8% | 248, 46.8% (40.0-54.1), **fails**; 50.6% | 119, 0.8% (0-2.9), **controls**; 45.2% |
| aBSREL gene `p_adj` | 86, 2.3% (0-6.0), **controls**; 75.7% | 170, 58.2% (50.9-65.4), **fails**; 81.6% | 59, 3.4% (0-8.6), inconclusive; 65.5% |
| M3 (exploratory): one BH family over all branch tests | 129, 2.3% (0-5.4), controls; 37.8% | 231, 55.0% (48.0-62.3), fails; 39.8% | 84, 2.4% (0-6.1), controls; 31.4% |
| aBSREL `p_holm` per branch (a within-gene correction, for context) | 202, 6.9% (3.6-10.9), inconclusive; 56.5% | 365, 60.0%, fails; 55.9% | 161, 11.2% (6.3-16.9), fails; 54.8% |
| aBSREL gene `p_value`, unadjusted (for context) | 118, 10.2% (5.1-16.2), fails; 95.5% | 262, 68.7%, fails; 94.3% | 96, 15.6%, fails; 93.1% |
| aBSREL `p_raw`, unadjusted (for context) | 520, 46.0%, fails; 84.4% | 996, 78.3%, fails; 82.8% | 465, 54.4%, fails; 81.2% |
| branch models `p_adj_two_vs_m0` | 109, 3.7% (0.8-7.7), inconclusive; 94.6% | 69, 1.4% (0-4.9), **controls**; 78.2% | (not run) |
| branch models `p_adj_fg_omega_gt1` | 0 discoveries; power 0% | 0; 0% | (not run) |

The unadjusted outputs and `p_holm` are not designed to control the false-discovery rate across genes; they are shown so the effect of each correction is visible.

### `p_bh_lineage` per family

| Lineage family | Error-free | Realigned indels | True alignment |
|---|---|---|---|
| t1 (true alternative) | 71 disc., 1 false, FDP 1.4% (0-4.6), controls; power 63% | 67, 13 false, 19.4% (10.1-30.0), fails; 62% | 46, 1 false, 2.2% (0-7.5), inconclusive; 52% |
| t2 (true alternative) | 68, 0 false, controls; 61% | 68, 10 false, 14.7% (6.8-23.8), fails; 67% | 55, 0 false, controls; 63% |
| n3, their stem (true alternative) | 42, 1 false, 2.4% (0-8.1), inconclusive; 37% | 23, 3 false, 13.0% (0-27.8), inconclusive; 23% | 18, 0 false, controls; 21% |
| 10 families with no alternative: any rejection | 0 of 10 (95% CI 0-31%) | **10 of 10** (69-100%), 4-17 false discoveries each | 0 of 10 (0-31%) |

## Answers to the design's questions

- **M1, error-free alignments.** `p_bh_lineage`'s pooled discoveries meet the criterion; per family, t1 and t2 meet it and the stem (n3) is inconclusive. Pooling separate BH families carries no general guarantee; here no all-null family rejected and the pooled proportion was low. Gene `p_adj` controls false discoveries over genes. The branch models' `p_adj_two_vs_m0` is inconclusive (point estimate 3.7%, upper bound 7.7%, just over the 7.5% limit). `p_adj_fg_omega_gt1` made no discoveries, and the reason for this zero power is not established: the selected branches' mean ω is 1.12, only just above 1 (an earlier text wrongly said it did not exceed 1).
- **M1, realigned indels.** Every aBSREL output fails. About half of `p_bh_lineage`'s and `p_adj`'s discoveries are false, and every lineage without selection rejects something. On the true alignments of the same genes, both corrected outputs return to near 1-3%. The paired true-alignment arm strongly implicates realignment error, which leaves `p_raw` anticonservative; BH's usual guarantee cannot be invoked for such p-values. The branch models' `p_adj_two_vs_m0` controls under the same error (1.4%), with power reduced from 95% to 78%.
- **M2, power.** At 8 taxa, `p_bh_lineage` finds 61-63% of true terminal-branch tests and 37% of the stem's. Gene `p_adj` finds 76% of selected genes, and `p_adj_two_vs_m0` 95%. The branch models are told the foreground in advance; aBSREL searches every branch.
- **M3 (exploratory).** One BH family over all 13,000 branch tests had an observed false-discovery proportion of 3 of 129 (2.3%) on error-free data, and found 38% of true branch tests against 54% for the per-lineage families. That is the price of not choosing lineages in advance.

## Which quantity answers which question

Proposed wording for the user documentation, conditional on correct alignments, valid null p-values and the multiple-testing assumptions:

| Question | Output | Correction across genes |
|---|---|---|
| Is this gene under episodic selection on some branch? (gene level) | aBSREL gene `p_adj` | included (BH over tested genes); `p_value` is uncorrected across genes |
| Does ω on the pre-specified foreground differ from the background in this gene, in either direction? (gene level, foreground chosen in advance) | branch models `p_adj_two_vs_m0` | included |
| In which genes is lineage X selected, for a lineage chosen in advance? (branch level) | `p_bh_lineage` within lineage X's family | included (BH within the family) |
| Which branches of which genes, with no lineage chosen in advance? (exploratory) | no current output guarantees it. Pooled `p_bh_lineage` held here only because null lineages were silent; M3, one BH family over all branch tests, is the candidate that met this study's criterion (not implemented) | — |
| Is this branch of this gene selected, as a single planned test? | `p_raw` | none; use only for one pre-specified test |

`p_holm` corrects only across branches within one gene; it is not a cross-gene correction. The counts in `absrel_n_sig_lineage` use `p_bh_lineage`, so they count discoveries from separate lineage-label families. They are not estimates of the number of selected genes, and summing them across lineages is exploratory.

## Limits

One cell design per condition: 8 taxa, 300 codons, 10% of genes selected on 3 of 13 branches, one indel process, 1,000 genes. Other selection rates, tree sizes or patterns of dependence between genes may differ. The branch models were not run on the true alignments of Q-MIXh. Masking was not run (it was a separate sensitivity analysis in study B). This is one run per cell.

## Recommendations for the maintainer (not implemented)

1. **Documentation only (no behaviour change).** Replace "no output is recommended for lineage counts yet" with the table above; state that every aBSREL output examined, corrected or not, failed the criterion on these indel-realigned alignments, while the branch models' `p_adj_two_vs_m0` met it (`p_adj_fg_omega_gt1` made no discovery, which is not evidence of useful control); keep the alignment-check warning's wording that an unflagged gene is not shown to be aligned correctly.
2. **Optional new output (a behaviour change, needs approval).** Add M3, one BH family over all branch tests of all genes, as a new column (for example `p_bh_all_branches`) for exploratory analyses without a pre-chosen lineage. It would change no existing column.
3. **Rename nothing, change no default.** The definitions of `p_holm`, `p_value` and `p_adj` stay as they are. Their documentation is corrected to say that HyPhy's `p_holm` omits Holm's running maximum, and that the gene `p_value` is Hochberg's global test rather than Bonferroni's.

## Stage 2: one family over every gene-by-branch test (results)

*Implementation note (2026-11-28, after this study):* the development code now writes this exact P-BH family as `p_bh_all_branches` in aBSREL's `_branches.tsv`, without changing existing values. Statements below that nothing is implemented describe the study as run.

Run to the [stage 2 design](../dev/lineage-multiple-testing.md#stage-2-hypothesis-families-and-candidate-corrections-design-approved-2026-11-23-fixed-before-running), fixed before the new results were read. No behaviour or default has changed. **Independent check (Codex, 2026-11-28):** all 45 rows' counts and proportions reproduced with separate code, intervals within 0.9 points with an independent bootstrap, no judgement changed, and the family confirmed (each tested edge once, combined labels as single tests).

**Conditions.** aBSREL (HyPhy 2.5.103) with every branch tested, 300 codons, homologous indels where realigned, 10% of genes selected. Fixed-foreground mixtures (t1, t2 and their stem, ω 10 on 10% of sites): Q-MIX and Q-MIXh on its true alignment (8 taxa, 1,000 genes), C-M8 (8 taxa, 1,000), C-M16 (16 taxa, 500). Random-lineage mixtures (one branch with probability 0.7, two with 0.3): Q2-V8 (8 taxa, 1,000), Q2-V16 (16 taxa, 500). Q-MIX and Q-MIXh-true were already seen in stage 1 (M3) when stage 2 was designed; the other four data sets were not. "Realigned" sets are the same genes aligned by `phylo_prepare` (MAFFT); they are reported and not judged by the rule.

**Family.** Every gene-by-branch `p_raw` of one aBSREL run: all orthogroups with status `tested`, all branches with a p-value, including branches that combine two species-tree branches (`n2+n5`). `tools/dev/validation/lineage-mt2-summary.R` applies `p.adjust(..., "BH")` to exactly that vector. dndsR has no column computing it.

Each cell: discoveries; false-discovery proportion % (95% gene-bootstrap interval); power %. Unmarked cells **meet the criterion** (upper bound at most 7.5%). Where a set has no false discovery, the bootstrap interval is degenerate (0.0-0.0): that is the observed proportion, not a bound on the true rate.

| Data set | P-BH | P-BY | P-BB | `p_bh_lineage`, pooled | gene `p_adj` |
|---|---|---|---|---|---|
| Q-MIX-T8b (333 true of 13,000) | 129; 2.3 (0.0-5.4); 37.8 | 67; 0.0 (0.0-0.0); 20.1 | 128; 1.6 (0.0-4.0); 37.8 | 181; 1.1 (0.0-2.9); 53.8 | 86; 2.3 (0.0-6.0); 75.7 |
| Q-MIXh-T8b, true (261 of 13,000) | 84; 2.4 (0.0-6.1); 31.4 | 33; 0.0 (0.0-0.0); 12.6 | 81; 3.7 (0.0-8.3) *inconclusive*; 29.9 | 119; 0.8 (0.0-2.9); 45.2 | 59; 3.4 (0.0-8.6) *inconclusive*; 65.5 |
| C-M8, true (282 of 13,000) | 89; 1.1 (0.0-3.8); 31.2 | 43; 0.0 (0.0-0.0); 15.2 | 85; 1.2 (0.0-4.2); 29.8 | 137; 0.0 (0.0-0.0); 48.6 | 61; 0.0 (0.0-0.0); 64.9 |
| C-M16, true (111 of 14,500) | 30; 0.0 (0.0-0.0); 27.0 | 17; 0.0 (0.0-0.0); 15.3 | 32; 0.0 (0.0-0.0); 28.8 | 48; 2.1 (0.0-7.1); 42.3 | 23; 0.0 (0.0-0.0); 62.2 |
| Q2-V8 (125 of 13,000) | 56; 1.8 (0.0-6.2); 44.0 | 22; 0.0 (0.0-0.0); 17.6 | 56; 1.8 (0.0-6.2); 44.0 | 65; 4.6 (0.0-10.9) *inconclusive*; 49.6 | 52; 1.9 (0.0-6.6); 50.5 |
| Q2-V16 (64 of 14,500) | 22; 0.0 (0.0-0.0); 34.4 | 12; 0.0 (0.0-0.0); 18.8 | 20; 0.0 (0.0-0.0); 31.2 | 27; 0.0 (0.0-0.0); 42.2 | 19; 0.0 (0.0-0.0); 38.8 |
| Q-MIXh-T8b, realigned | 231; 55.0 (48.0-62.3) **fails**; 39.8 | 92; 48.9 (38.1-59.6) **fails**; 18.0 | 234; 52.6 (45.4-59.9) **fails**; 42.5 | 248; 46.8 (40.0-54.1) **fails**; 50.6 | 170; 58.2 (50.9-65.4) **fails**; 81.6 |
| C-M8, realigned | 208; 47.6 (40.2-55.9) **fails**; 38.7 | 97; 41.2 (30.6-52.4) **fails**; 20.2 | 212; 45.3 (37.9-53.5) **fails**; 41.1 | 243; 40.7 (33.9-48.6) **fails**; 51.1 | 156; 51.9 (44.6-60.0) **fails**; 79.8 |
| C-M16, realigned | 153; 73.9 (65.8-82.6) **fails**; 36.0 | 68; 63.2 (50.6-76.6) **fails**; 22.5 | 147; 73.5 (65.3-82.2) **fails**; 35.1 | 178; 67.4 (59.4-76.2) **fails**; 52.3 | 114; 75.4 (67.5-83.0) **fails**; 75.7 |

P-BB's average false-discovery proportion within selected genes was 0-4.2% on true alignments and 54-78% realigned. Per lineage, `p_bh_lineage` made no rejection in any lineage family without selection on true alignments, and rejected in 10 of 10, 10 of 10 and 23 of 26 such families when realigned. Tables: `data/lineage_multiple_testing_stage2_{fdr,families}.tsv`.

**Outcome of the preregistered rule.** P-BH and P-BY meet the criterion on all six true-alignment data sets; P-BB is inconclusive on one. Mean power over the six: P-BH 34.3%, P-BB 33.6%, P-BY 16.6%. The rule proposes **P-BH** as a candidate optional column. Pooled `p_bh_lineage` was not a candidate (pooling separate families carries no general guarantee, and it was inconclusive on Q2-V8), although it found more.

**What this does and does not show.** This is empirical support for one BH family under these simulated conditions. It is not a general guarantee: BH's guarantee needs valid p-values and independent or positively dependent tests; branch tests of one gene share an alignment and tree; genes were simulated independently; one indel process, gene length, selection strength and selected share were used; at most 16 taxa.

## Why the tested corrections fail on realigned data (post hoc, exploratory)

`tools/dev/validation/mt-realign-diagnosis.R`, on C-M8 and C-M16, where the same genes were analysed on MAFFT (A0), PRANK codon (A1) and true (T) alignments. Tables: `data/lineage_mt_realignment_{null,bh,disagree}.tsv`. Written after the results above were seen; no threshold is chosen from it.

**The underlying null tests are miscalibrated, mostly in the extreme tail.** Share of null branch tests below each `p_raw`:

| Unit, alignment | 0.05 | 0.01 | 0.001 | 1e-5 |
|---|---:|---:|---:|---:|
| C-M8, true | 2.0% | 0.42% | 0.024% | 0 |
| C-M8, PRANK | 3.0% | 0.90% | 0.14% | 0 |
| C-M8, MAFFT | 5.8% | 2.5% | 0.83% | 0.23% |
| C-M16, true | 1.7% | 0.33% | 0.007% | 0 |
| C-M16, PRANK | 2.8% | 0.85% | 0.19% | 0.014% |
| C-M16, MAFFT | 5.6% | 2.6% | 1.0% | 0.24% |

Shares are at or below each value, over all null branch tests. At 0.05 the MAFFT rate is close to nominal; at 0.001 it is 8 to 10 times nominal, and still 0.84% and 1.0% when only wholly null genes are counted, so truth labelling of selected genes does not explain it (branch mapping was checked and had no mismatch). Corrections over thousands of tests work in this tail, and their usual guarantees do not apply to such p-values. Other thresholds or a recalibration of `p_raw` have not been tried.

**False calls occur despite high global alignment accuracy.** Median codon pair accuracy, one value per gene, was 0.994 and 0.995 for genes with a false BH discovery (C-M8, C-M16) against 0.998 and 0.997 for all genes. False discoveries were fitted as a very small class of sites with very large ω (median largest ω 827 and 2,753 at proportions 1.8% and 1.7%), true discoveries as ω about 25-30 on about 7% of sites. These are fitted values. That a few misaligned codons are being read as substitutions is a hypothesis: no individual alignment was inspected site by site or repaired and reanalysed, and a few false discoveries occurred in perfectly aligned genes.

**One BH family on PRANK alignments** still made 11 of 108 (C-M8) and 7 of 36 (C-M16) discoveries false (point estimates; this post hoc table has no interval).

### Diagnostics and safeguards

| Candidate | What was measured | Conclusion |
|---|---|---|
| Existing `dissimilar_windows` warning | flagged 2 and 9 genes, every one with a false discovery, out of 92 and 99 such genes | specific here, but misses over 90%. Keep it; never read its absence as support |
| Disagreement between MAFFT and PRANK alignments of the same gene (needs no truth) | ranks genes with a false discovery above others with AUC 0.81 and 0.79 | promising as a diagnostic, not a filter: the groups overlap (median share of residue pairs disagreeing, false-discovery genes against others: 0.64% against 0.23% in C-M8, 0.54% against 0.26% in C-M16). Needs a prospective study before any threshold |
| Very large ω on a very small proportion | describes false discoveries in these data | not validated as a filter; strong selection on few sites would look alike |

**Limitations to state with the release (recommendation):** every aBSREL output, at any correction, assumes the alignment is correct; in C-M16 most branch discoveries were false despite high global alignment accuracy; no warning in dndsR shows a gene's alignment is correct; inspect the alignment of every reported gene.
