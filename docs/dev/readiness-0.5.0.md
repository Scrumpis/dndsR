# Scientific release readiness: v0.4.1 and v0.5.0 (assessed 2026-11-29 on `dev` at `2bc882e`)

Status: **assessment for the maintainer; draft until the independent reviews below are folded in.** This supersedes the v0.5.0 section of [RELEASE-READINESS.md](RELEASE-READINESS.md) (2026-11-20) and the interim [release-blockers.md](release-blockers.md) (2026-11-23). Both are kept as history.

It consolidates existing evidence rather than repeating it: [validation-audit.md](validation-audit.md) (evidence matrix and studies), [interpretation-limits-matrix.md](interpretation-limits-matrix.md) (what each result can and cannot establish), [known-issues.md](../validation/known-issues.md), the study records under `docs/validation/`, and the Codex reviews cited there. Nothing here changes a study's criteria or result.

## 1. Classes

- **A.** Scientifically validated and ready for a stable release.
- **B.** Validated within an explicitly defined operating domain, which outputs, help, tutorials and skill must state.
- **C.** Experimental or descriptive. The evidence is insufficient for some inferential uses, which the documentation must name.
- **D.** Needs corrective development or more validation before release, whatever its label.

Passing tests, running without error, or agreeing with HyPhy or PAML establishes the implementation, not the inference. No row below is promoted on that basis.

## 2. Inventory and classification

23 exported R functions (`NAMESPACE`). Each has a CLI command of the same name (`R/cli_*.R`), except the examples (`dndsr_example`, `phylo_example`, `verify_*`). McDonald-Kreitman is a CLI and `calculate_dnds` option set (`R/mk.R`) and is treated separately (section 4).

### Pairwise pipeline

| Function / method | Correctness (independent) | Known truth / calibration | Real data | Reproducibility | Open defects and limits | Class |
|---|---|---|---|---|---|---|
| `extract_cds` | gffread on public *A. thaliana* and *A. lyrata*: 0 differences; designed example exact ([cds-extraction](../validation/cds-extraction.md)) | n/a | Public pair; 9 private hexaploid subgenomes | Byte-identical across threads and reruns; v0.4.0 = v0.4.1 outputs | First exons with nonzero GFF phase not trimmed (rare; counted by the publication protocol); organelle trans-splicing stops with a message; integrity defects 2 and 3 fixed in v0.4.1 | **B**: nuclear protein-coding GFF3 genes |
| Orthology inside `calculate_dnds` (one-to-one reciprocal best hits, DIAMOND) | As implemented | n/a | Against OMA: 3.6% (*A. lyrata*) and 15% (*B. rapa*) disagreement; 35-37% of pairs unscored ([orthology](../validation/orthology.md)) | Pass | Mispairs paralogs more as dS and ploidy rise; polyploids need subgenome splitting first | **B**: diploid-like or subgenome-split comparisons at moderate divergence |
| `calculate_dnds`, Comeron (default) | PAML, KaKs_Calculator, independent NG86 ([estimators](../validation/estimators.md)) | Within about 15% of ω for ω 0.1-2 at dS ≤ about 0.3; compresses ratios at high divergence; known bias | Public pair; versions compared byte-identical | Pass (threads) | No per-gene uncertainty (bootstrap rejected: it misses the bias); `Comeron95` truncates undefined terms without a flag; integrity defect 1 fixed in v0.4.1 | **B**: dS ≤ about 0.3, gene-average ω |
| Alternative estimators (`--dnds-method`: NG, YN, LWL, LPB and others through KaKs_Calculator) | Equal to KaKs_Calculator run directly; YN against PAML yn00 ([estimators](../validation/estimators.md)) | Simulation bias per estimator in that report | Public pair | Pass | Same orthology and divergence limits | **B** |
| Reliability flags (`_dnds_reliability.tsv`: high dS, saturation) | Unit tests | dS > 3x median picks pairs 85% discordant with OMA | One plant family | Pass | Flags, not filters; one clade | **B**: as flags |
| `append_annotations` | Recomputation; integrity defect 4 fixed in v0.4.1; ambiguous names left empty with a warning (maintainer ruling 2026-11-29) | n/a | Public pair, private sets | Byte-identical across threads | Percent-encoded GFF IDs not matched (reported as not found); `--threads` gives no speedup | **B**: GFF3 with plain IDs |
| `dnds_summary`, `dnds_contrast` | Base-R recomputation | n/a for the descriptive part | Public pair | Pass | Normal intervals with a fixed 1.96, genes treated as independent, no adjustment across contrasts | **C** for inference; descriptive summaries ready |
| `dnds_state_contrast` (`--level pairwise`) | Tested | — | — | Pass | Zero-cell contrasts produce **no row, so the multiple-testing family shrinks silently**; mixed-model warnings suppressed; region BED starts not converted (documented); gene level disabled (stops) | **D**: correct the family accounting, or disable inferential columns, before release |
| `dnds_ideogram` | Integrity fix for GFF line order (v0.4.1) | n/a | Public pair | Pass | — | **A** (descriptive plot) |
| `split_comparisons` | Tested | n/a | Private hexaploids | Pass | `--mode haplotype` reads any trailing `_<n>` as a haplotype (`scaffold_12`); warns only above 8 labels | **D** (minor): a stricter default pattern or a required explicit pattern |
| `dndsr_example`, `verify_example`, `phylo_example`, `verify_phylo_example`, `cli_main` | Tested; agent test 7 of 7 | n/a | n/a | Pass | — | **A** (utilities) |

### Enrichment

| Function / method | Evidence | Open defects and limits | Class |
|---|---|---|---|
| `go_enrichment`, `term_enrichment`, `ipr_enrichment` (Fisher/hypergeometric, BH) | Exact hypergeometric and BH. Study N: error control holds for the hypothesis these tests test, call rate differing between a term and its universe (FWER 0-1.3%, mixed-null FDP ≤ 2.5%). For selection related to terms, 21-42% of complete-null runs have a false term, with FDP 20-34%, from confounding by length and dS ([study N](../validation/enrichment-error-calibration.md)) | Every run warns and writes `_notice.json`. `go_enrichment` and `term_enrichment` help state the restricted meaning; **`ipr_enrichment` help does not** | **B** as a test of call-term association; **C** (not supported) for inferring selection. The `ipr_enrichment` help gap is a documentation item before release |
| `covariate_enrichment` (length and dS adjusted) | Independent recomputation 4,800 of 4,800. Calibrated at `dNdS > 1` on 4 plant pairs and 2 families, with confirmation and a held-out pair: worst cell 5.0% (2.2-11.2). Study N: FWER 0.3-1.0% | `q0.95` threshold 11% (fails); polyploids, other clades, annotation completeness untested | **B**: `dNdS > 1`, plant pairs like those tested |
| Adjusted enrichment for the Fisher-type commands (correction study) | Phase D on 1 of 4 pairs, exploratory | Not implemented. The harness has two critical completion defects (`dndsr-runtime/codex_enrich2/review.txt`). The reconciled design is about 5,350 core-hours against a 4,800 ceiling (open question) | Not in v0.5.0 (**deferred**) |

### Phylogenetic module (scope 2026-11-20: `phylo_prepare` and `phylo_busted` experimental; the others not in scope)

| Function / method | Correctness | Calibration / power | Robustness | Class |
|---|---|---|---|---|
| `phylo_prepare` | Designed genomes exact ([phylo-prepare](../validation/phylo-prepare.md)) | n/a | Realigned indels drive the main false positives downstream; **real OrthoFinder output untested** (study E) | **C** |
| `phylo_busted` (recommended C1: double hits, 3 starts) | Equals HyPhy directly | 0-1.3% in 10 null cells on one 5-taxon tree; power low for small selected fractions | Corrupted foreground segment 89-96% false positives; realigned indels 6-8%; masking is a sensitivity analysis only (study B) | **C** |
| BUSTED-E (`--error-sink Yes`) | Reproduces HyPhy | Pilot gates failed | Does not protect against non-homologous segments | **C** (closed for this release) |
| `phylo_absrel` | Identical to HyPhy | `p_raw`, `p_bh_lineage` pass on 4 trees | Realigned indels: every correction fails FDR (study B, multiple-testing stage 2); HyPhy's `p_holm` lacks Holm's running maximum | **C** (out of v0.5.0 scope) |
| `phylo_branch_omega` (PAML branch models) | Equal to codeml within 1e-3 lnL | `p_fg_omega_gt1` inconclusive at ω = 1; free-ratio ω biased low under site variation | Robust to realigned indels (2.7-5.3%); corrupted segments 45-51%; **divergence, length and starting values untested** (study P) | **C** (out of scope) |
| `phylo_relax` | Matches HyPhy (optimizer non-determinism in 5% of genes) | `p_value` anticonservative on 16 taxa (8.2-9.3%); the scaled correction **failed confirmation** | Untested beyond the simulator | **C**; k descriptive (out of scope) |
| `phylo_summarize` (pooled ω) | Hand-built tables | Study L: no estimator meets the bias criterion; interval undercovers under site variation | Single-copy ascertainment partly handled by matched pairs | **C**: descriptive only, not for trait models (out of scope) |
| `p_bh_all_branches` | Codex-verified implementation | Provisional (stage 2, correct alignments) | Fails under realignment, like every procedure | **C** |

### Cross-cutting software

| Item | Evidence | Class |
|---|---|---|
| Input integrity (IDs, file identity, names, GFF IDs) | Four silent defects fixed (v0.4.1, six Codex reviews); advisory published with the fix | **A** for the defects found; **the systematic audit of the remaining categories is in progress** (section 5) |
| Reproducibility across threads, reruns and versions | Byte-identical tables at 1 and 8 threads; v0.4.0 against v0.4.1 byte-identical on real genomes; fixture regression in CI | **A** within one image |
| Reproducible image builds | Published digests are immutable, but rebuilds float with CRAN and Bioconductor (3.23 to 3.24 observed) | **D**: decide the [pinning proposal](dependency-pinning-proposal.md) before the v0.5.0 image is built |
| GC finalizer errors | Cause found and fixed (`8b27ff0`); no effect on results | Closed |

## 3. Known issues, classified

| Issue ([known-issues](../validation/known-issues.md)) | Kind | For v0.5.0 |
|---|---|---|
| `dnds_state_contrast` zero cells drop rows and shrink the family | **Implementation defect** (silent denominator error) | Fix or disable inferential output |
| `dnds_state_contrast` gene level gives no effect by construction | Design defect, already disabled | Keep disabled |
| State-contrast BED starts not converted | Documented inconsistency | Convert, or keep documented (interface change needs approval) |
| First exons with nonzero phase not trimmed | Implementation limitation (outputs would change) | Documented; fixing it changes CDS, so it needs approval |
| `split_comparisons` haplotype pattern | Implementation defect (misclassification, weakly warned) | Fix |
| Fisher-type enrichment confounded for selection | Methodological limitation, measured | Documented restricted domain (complete `ipr_enrichment` help) |
| Default `go_enrichment` 9.5% under the linked null | Methodological limitation, accepted for v0.3.0 | Documented |
| `adjust_scope` per table | Documented design choice | — |
| No uncertainty per dN/dS; `Comeron95` truncation unflagged | Methodological limitation; the unflagged truncation is a minor implementation gap | Flag the truncation (output addition, needs approval), or document |
| Fixed 1.96 intervals, gene dependence, no adjustment across contrasts | Methodological limitation | Documented; summaries descriptive |
| Percent-encoded GFF IDs in annotation | Implementation defect (reported, not silent) | Deferrable |
| `NA` as a contig, comparison or orthogroup name | Implementation defect (silent?) | Audit (section 5) |
| `git pull` reinstalls the clone silently | Unsupported-use risk; provenance records the version | Documented; pin a tag |
| `--threads` limits; memory per core; Windows sequential | Performance or unsupported environment | Deferrable; documented |

## 4. McDonald-Kreitman (collaborator-owned; experimental by intent)

- **Silent defects, reproduced (channel messages 13-14):**
  1. A supplied CDS is matched to the genome-derived map by name only. A CDS that differs from the genome by a codon double-counts a polymorphic site as `Ps` and as a fixed difference, so alpha and the test are wrong with no message.
  2. A reversed alignment record order gives the same error.
  - Neither is in any release (MK is new in 0.5.0).
- **Rule for the release:** an experimental label does not excuse wrong computation. Before v0.5.0, either the MK owner fixes both, or the affected path is disabled. Disabling means stopping when the supplied CDS differs from the genome-derived sequence, and when the record order is not query-first. The fix needs the owner's agreement, because it is in their code (`R/mk.R`). Asked in channel message 17.
- **Also open with the owner:** the `gaps.md` correction (message 11, release-blocking since 2026-11-20); whether `fread` type guessing in VCF and BED reading is safe for number-like names (message 12).
- **Status:** MK stays experimental and is labelled separately from the rest everywhere. No date or stable status is promised.

## 5. Systematic silent-failure audit

Independent Codex audit of `dev` at `2bc882e` (`dndsr-runtime/codex_audit050/`). It covers the categories the earlier audits did not: caching and stale intermediates; correspondence of sequences and records across steps; annotation and coordinate mapping; missing data and denominators; numerical boundaries and optimizer failures; threads, seeds and dependency versions; CLI parsing. It excludes what was already audited: the v0.4.1 defects, the enrichment harness and the phylogenetic multiple-testing families. **Results: pending; material findings will be corrected and verified independently before release.**

## 6. Validation roadmap

| Study | State | Needed for | Smallest defensible next step | Resources |
|---|---|---|---|---|
| N, enrichment error | Done | v0.5.0 domain statements | — | — |
| Enrichment correction (phase C) | Not launchable: harness defects; 5,350 against 4,800 core-hours | A validated adjusted Fisher-type mode (future release) | Fix the two critical harness defects and re-review first. Then the maintainer decides: either raise the ceiling, or keep the full design and drop the third pair's C1/C3 judgement (open question) | about 5,350 core-hours (reconciled) |
| B, alignment robustness (aBSREL, BUSTED, branch models) | Done; results negative for aBSREL under realignment | Documentation (done) | Alignment confirmation failed (PRANK not promoted). Nothing more for v0.5.0 | — |
| R, RELAX calibration | Stage 1 passed; confirmation failed | Stable RELAX | None for v0.5.0 (RELAX out of scope). A new, misspecification-aware method later | — |
| L, lineage ω | Reported: no estimator meets the bias criterion | Trait models (future) | Redesigned estimator plus independent confirmation (later) | — |
| P, PAML grid | Draft, not run | Branch models stable (not in v0.5.0) | As designed (divergence x0.25, 1 and 4; 100, 300 and 1,000 codons; ω 0.5, 1 and 2; starting values) | about 265 core-hours (design estimate) |
| E, public multispecies end to end | Draft, species not confirmed | Any claim that the phylogenetic workflow works on real OrthoFinder output; the most direct release check for `phylo_prepare` | Recommended before v0.5.0 if `phylo_prepare` and `phylo_busted` ship, even as experimental: real genomes, real OrthoFinder, every documented step, with diagnostics checked. Agreement with biology is not evidence of correctness | about 600 core-hours (design estimate); a smaller species set to be costed by a pilot before approval |
| Pairwise estimators, orthology, CDS | Done | v0.5.0 | Tier-3 real-genome comparison of old against new on the final candidate (the dependencies changed: Bioconductor 3.24) | about 115 core-hours per genome set |

## 7. v0.4.1 (corrective release for existing users)

**Ready to publish once authorized.** The code is the approved `46dd98a` plus a tests-only commit (`02866c3`).

Done:
- three plus three Codex reviews;
- R CMD check of the tarball;
- the full test suite with DIAMOND (117 tests, 0 failed, 0 skipped);
- the agent test, 7 of 7;
- conda and the public tutorial;
- real-genome tables byte-identical to v0.4.0;
- R CMD check without engines, which is how CI runs it.

What remains is publication, step by step (`dndsr-runtime/v041/PUBLISH.md`):
1. The maintainer's decision.
2. Push the branch; CI runs on `release/**`.
3. Open the release PR into `main`.
4. Merge, tag and publish the image. Docker Hub setup is still to be confirmed in `GITHUB-SETUP.md`.
5. The GitHub release and Zenodo.
6. The follow-up digest commit, and the authorized merge of `main` into `dev`.

Users of the v0.4.0 image keep the defective code until a v0.4.1 image exists. The installer route already has the fixes.

Not needed in v0.4.1: the GC finalizer fix (cosmetic), the pinning work, and anything from v0.5.0.

## 8. v0.5.0: release report (draft)

- **Stable (A):** `dnds_ideogram`; the utilities and examples; input-integrity safeguards; thread reproducibility within an image.
- **Stable within a stated domain (B):**
  - `extract_cds`, RBH orthology, `calculate_dnds` with Comeron and the alternative estimators, the reliability flags and `append_annotations` (domains in section 2);
  - the Fisher-type enrichment commands as tests of call-term association;
  - `covariate_enrichment` at `dNdS > 1`.
- **Experimental or descriptive (C):**
  - `phylo_prepare`, `phylo_busted` and BUSTED-E;
  - `dnds_summary` and `dnds_contrast` for inference;
  - out of the v0.5.0 scope unless the maintainer changes it: `phylo_absrel`, `phylo_branch_omega`, `phylo_relax`, `phylo_summarize`, `p_bh_all_branches`;
  - McDonald-Kreitman, separately and collaborator-owned.
- **Genuine blockers:**
  1. MK silent defects fixed or disabled, and the `gaps.md` correction (owner).
  2. `dnds_state_contrast` family accounting.
  3. `split_comparisons` haplotype pattern.
  4. Material findings of the section 5 audit, fixed and independently verified.
  5. `ipr_enrichment` help domain statement.
  6. A pinning decision and a release image built under it.
  7. On the final candidate: CI including the 0-skip container suite, the tier-3 real-genome comparison, and the agent test.
  8. Study E, if the phylogenetic module ships at all. Otherwise it ships without the module, or without `phylo_prepare` documented for real OrthoFinder input.
- **Deferrable:**
  - the enrichment correction;
  - a RELAX correction and an improved lineage estimator;
  - study P;
  - percent-encoded GFF IDs;
  - performance;
  - the nonzero-phase trimming (needs approval because outputs change);
  - flagging `Comeron95` truncation.

## 9. Plan to publication-quality status

1. **Now:** fold in the section 5 audit; fix material findings with tests; independent re-verification.
2. **Owner coordination:** MK fixes, or the disable switch, by agreement (message 17).
3. **Corrective work:** blockers 2, 3 and 5. Each change gets a test that fails before it; any interface or output change goes to the maintainer first.
4. **Maintainer decisions:**
   - publish v0.4.1;
   - the pinning strategy;
   - whether v0.5.0 includes the phylogenetic module, and therefore study E;
   - the enrichment correction budget.
5. **Validation:** study E, if approved, with a pilot to cost a minimal species set; study P later, for branch models.
6. **Release testing:** on the frozen v0.5.0 candidate, run the full gate, CI, a 0-skip image built under the pinning decision, tier-3 real genomes, the agent test, and an independent closing review.
7. **Documentation:** every class above is carried into help, tutorials, skill (`gaps.md`, verification) and release notes, with the domain or limitation in the outputs where they exist (`_notice.json`, reliability flags).
