# Enrichment methods paper: preparatory checks and the final confirmatory design (for approval; not launched)

Written 2026-12-04, after the maintainer approved the refined hypotheses, the eight-figure plan (subject to this design), *D. melanogaster*–*D. simulans* as the non-plant pair, the bounded GOglm diagnostic, one bounded redesign of the uncertainty-aware method, and the two preparatory checks (about 10 core-hours, GOglm diagnostic included). **The confirmatory campaign is not launched and waits for approval of this design.** Everything here is study tooling under `tools/dev/validation/`. None of it is in dndsR or in the v0.5.0 release candidate. Earlier documents: [enrichment-paper-design.md](enrichment-paper-design.md), [enrichment-paper-pilot.md](enrichment-paper-pilot.md).

**Status of every result in this document: exploratory development on the AtAl pair.** The pilot, these checks, and any tuning so far used only AtAl. No held-out pair or the Drosophila pair has been simulated or analysed.

## 1. Preparatory checks (run 2026-12-04)

**Budget.** Both checks used 8.3 core-hours of the approved 10:
- the GOglm diagnostic, job 22326633: 32 runs, mean 198 s;
- the count-test checks, job 22326632: 100 runs, mean 236 s;
- the independent refit and summaries: under 0.2 core-hours.

The GOglm diagnostic was included in the budget, as the maintainer asked to clarify.

Code: `enrich-paper-goglm-diag.R`, `enrich-paper-methods.R` (with the changes listed in its header), `enrich-paper-cb-refit.py`, and `enrich-paper-pilot-summary.R`. The image was dndsR v0.4.0 (`sha256:f1b42d9d...`), as in the pilot.

### 1a. GOglm: why the published comparator fails here (hypotheses fixed before running)

The same model, `membership ~ Sig.stat + log(length)`, was fitted to each of 1,490 InterPro terms. It was tested four ways in 32 null genomes: 20 exact-label genomes with the 0/1 call, and 12 `bylen` genomes with the continuous statistic.

| Test of the same coefficient | Null genomes with ≥ 1 BH discovery | Discoveries per genome |
|---|---|---|
| Quasibinomial Wald t (GOglm as published, equal to `goglm()`) | **31 of 32** | 0–38 |
| Binomial Wald z (dispersion fixed at 1) | 19 of 32 | 0–29 |
| Binomial likelihood-ratio test | **0 of 32** | 0 |
| Firth-penalized likelihood-ratio test | 1 of 32 | 0–3 |
| Fisher's exact test (call only; reference) | 2 of 20 | 0–1 |

**Conclusion (development data).** The model is not the cause. The excess comes from the **Wald approximation for rare category membership** (hypothesis 2): terms have 10–300 members among about 20,000 genes. The **quasibinomial dispersion** (hypothesis 1) makes it worse. For a 0/1 response the dispersion estimate is not meaningful: it was 0.85–0.91, below 1, which shrinks the standard errors, and fixing it at 1 removes about half of the excess. Small-sample bias of the coefficient (hypothesis 3, the Firth fit) is not needed to explain it. The likelihood-ratio test of the same model is calibrated in all 32 runs.

**Consequence for the design.** GOglm enters the comparison twice: as published (Wald), and with the likelihood-ratio test of the same model (GOglm-LRT). The first shows what users of the published tool get. The second keeps a fair, model-based comparator. H6 stands as a development finding and is to be confirmed on the held-out pairs.

### 1b. The conditional count test: variance repaired, independently reimplemented, calibrated over 40 runs

- **Variance fix.** The projected score variance for large terms cancelled numerically. It now uses the complement of the term when the term is larger than half the universe. Across all 100 genomes, the only terms without a p-value are the three GO ontology roots (GO:0008150, GO:0003674, GO:0005575). Each contains the whole universe and has nothing to test, so they are correctly untested. The summary script marks GO runs of the count tests "not ok" only because of these three roots.
- **Independent reimplementation.** `enrich-paper-cb-refit.py` shares no code with the R version. It is numpy only, with its own spline basis, its own IRLS with offset, and explicit residualization in place of R's closed form. It reproduced R's `cb_len` p-values for all 1,490 InterPro terms in three genomes (`tlds`, `bylen`, `spikeds`), with maximum |Δp| = 5 × 10⁻⁷ (the rounding of R's output) and the same overdispersion estimate (ρ = 0.082–0.085).
- **Calibration and power** (AtAl, 40 runs per null cell, 20 in the planted cell; Wilson 95% intervals; full table in `checks_summary_summary.tsv` in the run directory):

| Method | `bylen` null, GO / IPR | `tlds` null, GO / IPR | `spikeds_0.05_3`, IPR: power | FDP (unrelated) |
|---|---|---|---|---|
| Fisher | 27 / 15 of 40 | 25 / 14 | 0.17 | 0.26 |
| `pb_floor` | 2 / 0 | 1 / 0 | 0.06 | 0 |
| `cmh_10x10` | 2 / 0 | 1 / 0 | 0.09 | 0 |
| `matched` | 5 / 1 | 4 / 1 | 0.12 | 0 |
| **`cb_len`** | **1 / 1** | **3 / 1** | **0.26** | 0.036 |
| `cb_kap` (κ-weighted sites, κ = 2) | 1 / 0 | 1 / 0 | 0.24 | 0.026 |
| `cb_lenD` (+ log total substitutions) | 13 / 11 | 20 / 39 | 0.75 | 0.35 |
| `nb_sd` (Nd given observed Sd) | 20 / 21 | 21 / 28 | 0.58 | 0.42 |
| `soft` (pilot form) | 40 / 40 | 40 / 40 | 1.0 | 0.52 |
| **`soft_cond`** (the one redesign) | **1 / 0** | **1 / 0** | **0.09** | 0.031 |
| `oracle_call` (Fisher on the true call) | 2 / 0 | 2 / 0 | 0.60 | 0.006 |

What this shows, at the development stage only:
- The pilot direction holds at 40 runs. `cb_len` is near the oracle's rate in the nulls: 1–3 of 40, with upper Wilson bounds of 13–20%. Its power under `spikeds` is 0.26, against 0.06–0.12 for the call-based adjustments, in the same 20 genomes. It **does not yet establish calibration**: an upper bound of 20% is far from the 7.5% criterion (section 8). **The apparent power gain is not a confirmed effect.**
- The κ-weighted variant behaves like `cb_len`. Site definition is therefore not a sensitive choice in AtAl, though it may be in genomes with stronger transition bias.
- **The redesigned uncertainty-aware test, `soft_cond`, is calibrated but weak** (power 0.09). It uses each gene's posterior probability that its proportion of nonsynonymous substitutions exceeds the length-expected value, summed over a term and compared with its exact beta-binomial null moments. As the approval allowed one redesign only, it is **final**: it enters the study as the uncertainty-aware arm, its low power is reported, and no further variant is developed. The pilot `soft` failure is reported too.
- The two "conditioning on divergence" variants fail again, now in 40 runs. `cb_lenD` gives 39 of 40 in `tlds` IPR, and `nb_sd` gives 21–28 of 40. These are negative results to report.

## 2. Final hypotheses (confirmatory unless marked)

- **H1.** Naive tests of thresholded pairwise calls are anticonservative for the selection question. The excess grows with the length and dS gradient of the call rate.
- **H2.** Every call-based adjustment for dS (model-based, stratified, or matched) controls dS-driven false enrichment at the cost of power when selection coincides with low dS. A binary call with length and estimated dS cannot tell the two cases apart.
- **H3.** A test of nonsynonymous excess conditional on each gene's total substitutions, adjusted for length, is calibrated in the `bylen` and `tlds` nulls. It has more power than the best call-based adjustment under `spikeds`. Conditioning on estimated divergence (total substitutions or observed Sd as covariates) is not calibrated.
- **H4.** H3 holds only within a divergence range. Outside it, multiple hits and synonymous saturation make the conditional test miscalibrated (section 3.3). The study reports where.
- **H5.** Annotation density can create false enrichment as an artifact and also carry genuine associations with ω. The two cannot be separated from density alone, so results are reported for two named estimands (section 4).
- **H6.** The published GOglm Wald test is anticonservative for rare category membership whatever its statistic, while the likelihood-ratio test of the same model is not. This is supported on development data (section 1a) and is to be confirmed on held-out pairs.
- **Exploratory, not confirmatory:** the behaviour of `soft_cond`, `cb_kap`, and the Drosophila demonstration (section 7).

## 3. Mathematical rationale of the conditional count test

### 3.1 The argument

Take gene g, with N_g nonsynonymous and S_g synonymous sites, total divergence time t_g (both lineages), and a gene-specific mutation-rate multiplier μ_g. Assume neutral synonymous substitution and no multiple hits. Then the observed differences are independent Poisson counts:

Nd_g ~ Poisson(ω_g μ_g N_g t_g),  Sd_g ~ Poisson(μ_g S_g t_g).

Given their sum D_g = Nd_g + Sd_g, the standard Poisson result gives

Nd_g | D_g ~ Binomial(D_g, p_g),  logit p_g = log ω_g + log(N_g / S_g).

**The product μ_g t_g cancels.** The conditional distribution does not depend on the divergence time of the pair, on the gene's mutation rate, or on any factor that multiplies both rates. A gene with half the dS but the same ω has the same p_g. It only carries less information (a smaller D_g).

A binary call cannot do this. Its probability, P(estimated dN/dS > 1), depends on t_g, through the noise of the estimate at low dS, as well as on ω_g. Adjusting the call for estimated dS removes the noise effect, and with it any true signal that happens to lie in low-dS genes (H2).

### 3.2 The test, and how it handles the issues the maintainer listed

- **Model and test.** Under the null, log ω_g = f(log length_g), where f is a natural cubic spline with 3 degrees of freedom and log(N_g/S_g) is an offset. The test asks whether members of term T have a shifted ω: log ω_g = f(·) + β·1[g ∈ T]. It is the efficient score test for β, U = Σ_g 1[g∈T](Nd_g − D_g p̂_g). Its variance is projected off the nuisance fit, so estimating f does not distort it. The test is one-sided (β > 0) and BH-adjusted within each family.
- **Effective substitution opportunities.** N_g and S_g are Nei–Gojobori site counts (κ = 1). If the transition/transversion ratio κ is not 1, the true ratio of opportunities differs by codon composition. That shifts the offset gene by gene and could bias a term whose genes differ in composition. `cb_kap` uses κ-weighted sites, with κ = 2, the value used in simulation. In AtAl the two agree (section 1b). The study runs both, so the sensitivity can be measured.
- **Mutation-spectrum variation.** A gene-level rate multiplier cancels exactly. Spectrum differences that change the *ratio* of nonsynonymous to synonymous mutation opportunities do not cancel, beyond what κ captures. Examples are GC content, CpG context, and GC-biased gene conversion. Such differences act like an offset error. The study's codon model includes κ but not context-dependent mutation, so this is a stated limitation. Real-data checks report each term's GC3 profile beside its result.
- **Zero-information genes.** A gene with D_g = 0 contributes a binomial with zero trials. Its score contribution is 0 and its weight D_g p_g(1−p_g) is 0. Such genes neither bias the test nor inflate its variance; they only reduce the effective sample size. Low-dS genes are therefore weighted by their information automatically. Call-based tests, by contrast, give them noisy calls with full weight.
- **Heterogeneous constraint.** ω varies among genes beyond the length trend. That makes the counts overdispersed relative to the binomial. The test uses beta-binomial variance D_g p_g(1−p_g)[1 + (D_g − 1)ρ], with ρ estimated by moments from genes with D_g > 1 (ρ ≈ 0.08 in AtAl). Heterogeneity that is correlated with term membership is the signal the test looks for (section 4). Variation of ω within a gene is averaged over sites, weighted by their opportunities.

### 3.3 Where the argument breaks down (the conditions H4 and the design test)

1. **Multiple hits and saturation.** Observed differences undercount substitutions, and more so at synonymous sites, where the rate is higher. As divergence rises, Nd/D rises at a fixed ω, so p_g depends on t_g again. Fast-evolving genes and terms would then look like high-ω genes. The test is tested at ×0.5, ×1, and ×2 the divergence of each development pair.
2. **Synonymous selection.** Codon-usage selection lowers the synonymous rate, most in highly expressed genes. That raises p_g and makes highly expressed categories, such as ribosomal proteins, look less constrained than they are. This matters in *Drosophila*, which has strong codon bias (section 7).
3. **Gene-level heterogeneity beyond a single ρ.** If overdispersion changes with length or D, the variance is wrong for some terms. The study reports calibration by term size and by the mean D of a term.
4. **Correlated observations.**
   - Paralogous members of a term, gene conversion, and alignment errors shared within gene families violate independence across genes.
   - Linked genes share t, which cancels, but they may share local mutation spectra, which do not.
   - Overlapping GO terms are positively dependent; BH is used under that dependence.
5. **Alignment, orthology, and annotation errors** add spurious nonsynonymous differences. The test trusts the counts, so it is not protected against such errors. This is the artifact condition of section 5.3.
6. **Very close pairs.** Fixed differences include segregating polymorphism, and slightly deleterious polymorphism inflates ω at short divergence (Mugal et al. 2014, 2020). Conditioning does not remove this, because it changes ω itself, not its estimation. It is a limitation for pairs with dS of order 10 × π_S.

### 3.4 Estimand

The test estimates whether the **mean nonsynonymous-to-synonymous substitution rate ratio** of a term's genes exceeds that of genes of similar length. The mean is weighted by substitution opportunities and taken over both lineages. Under the alternative estimand (section 4), the comparison is also with genes of similar annotation density.

That is **relative selective constraint**: a term can be elevated because of relaxed constraint, because of positive selection at some sites, or because of both. It is not a test of positive selection, and it does not test ω > 1. The paper will not describe its discoveries as "positively selected" categories. A ratio above 1 alone would not prove positive selection either (scientific-integrity rule).

## 4. Annotation density: two estimands, reported side by side (H5)

Annotation density a_g is the number of GO and InterPro terms of a gene. It can be associated with ω for two different reasons.
- **Artifact.** Poorly annotated genes are more often lineage-specific, mispredicted, or misaligned, and so carry spurious nonsynonymous differences.
- **Biology.** Well-studied genes are often broadly expressed and more constrained, so poorly annotated genes truly evolve faster.

Neither the data nor the model can separate the two from a_g alone. The study therefore reports two estimands:
- **E_L:** excess relative to genes of similar length. This is the primary estimand: the length adjustment is about estimation, and it answers "are these genes faster-evolving than comparable genes?".
- **E_LA:** excess relative to genes of similar length and annotation density. This asks whether the term is special beyond being sparsely annotated.

Every method is run under both, wherever its form allows.

## 5. Simulation design

### 5.1 Generators (as in the pilot, except where noted)

- **Exact labels** (calls drawn from fitted call probabilities, no sequences): N0, N1 at three strengths, N1r, TL. These are for call-based methods only.
- **Estimator labels with counts** (sequences simulated under a codon model with κ = 2; dndsR's Comeron estimates and Nei–Gojobori counts from the same pairs):
  - nulls `long`, `bylen`, `tlds`;
  - planted `spike` and `spikeds` at shares 0.05 and 0.2, with ω = 3 in the planted genes.

### 5.2 Divergence

Each development pair is run at ×0.5, ×1, and ×2 its observed divergence (H4). Held-out pairs are run at their own divergence.

### 5.3 Annotation-density generators (new; three conditions × two strengths)

Each condition acts on sequences *before* estimation, so calls and counts both see it.

| Condition | True ω | Artifact | Truth under E_L | Truth under E_LA |
|---|---|---|---|---|
| **AD-art** (artifact only) | Independent of a_g | Genes in the lowest density quartile receive extra nonsynonymous changes: Poisson(λ) per affected gene, with a share s of affected genes declining with a_g. Two strengths: (s = 0.05, λ = 2) and (s = 0.15, λ = 4) | **No term is elevated** | No term is elevated |
| **AD-sel** (true selection only) | log ω_g = log ω₀ + γ·(rank-standardized −a_g), γ ∈ {0.2, 0.5} | None | Terms rich in low-density genes **are** elevated | No term is elevated beyond density |
| **AD-both** | As AD-sel | As AD-art | Elevated (but inflated by the artifact) | No term is elevated |

In each condition one additional cell plants five InterPro terms at ω = 3 (share 0.05). It measures power under each estimand's adjustment.

**What the conditions test.** In AD-art, any discovery is false under both estimands. That shows which methods are fooled by count artifacts; the count test is expected to be fooled, which is a limitation to report. In AD-sel, E_L discoveries are true and E_LA discoveries are false. That shows what density adjustment removes. AD-both shows that the two causes cannot be separated, which is the H5 claim.

### 5.4 Methods (frozen before held-out data)

| Family | Methods |
|---|---|
| Naive | Fisher; topGO `weight01` |
| Call-based, adjusted | `pb_floor` (= dndsR `covariate_enrichment`); `cmh_10x10`; `matched` (length × dS × annotation richness) |
| Published comparators | GOseq (length PWF, and fitted-probability PWF), from its own package; GOglm as published (continuous statistic, quasibinomial Wald); **GOglm-LRT** (the same model, likelihood-ratio test) |
| Count-based | **`cb_len` (primary)**; `cb_kap` (κ-weighted sites); `cb_lenD` and `nb_sd` (instructive failures) |
| Uncertainty-aware | `soft_cond` (final); `soft` (pilot failure, reported) |
| Reference | `oracle_call` |

All settings are fixed as they are now, with the code hash recorded at freeze (section 6).

## 6. Development, freeze, and held-out evaluation

- **Development (already used):**
  - AtAl: pilot seeds 7,100,000+; check seeds 7,200,000+; saved exact-label genomes 980,000+ and 986,000+;
  - the tomato–potato pair (SlSt), not yet used, for divergence scaling.

  All tuning so far is on AtAl. Development results are reported as development results.
- **Freeze.** Before any held-out label is generated:
  - commit the methods, the generators and the summary script, with their hashes in a freeze record (`docs/dev/enrichment-paper-freeze.md`);
  - fix the seeds (new, non-overlapping blocks);
  - commit the Drosophila category definitions (section 7) and the success criteria (section 8).

  After the freeze, nothing in a method may change. A change forced by a bug is made in a new version, both versions are reported, and the held-out runs are repeated with new seeds. Results are not chosen between versions.
- **Held-out:**
  - three plant clades outside Brassicaceae and Solanaceae, by the existing eligibility order (Rosaceae, Fabaceae, Poaceae, Salicaceae, Malvaceae, Cucurbitaceae);
  - *D. melanogaster*–*D. simulans* for simulation (approved non-plant pair) and for the real-data demonstration.

  No held-out pair has been simulated or analysed. **The confirmatory datasets are never used to tune a method.**
- **Negative results** (failed methods, failed cells, failed divergences) appear in the figures and tables, not only in the supplement.

## 7. *Drosophila* real-data demonstration: categories frozen now

The real-data demonstration is a sanity check against literature expectations. **These expectations are biological tendencies, not ground truth**, and they are about relative constraint (section 3.4). Definitions are frozen here, before any Drosophila data are processed. The annotation source is to be pinned at freeze: the FlyBase release, its GO association file, and the genome and annotation versions of both species.

| # | Category | Definition (frozen) | Expectation | Literature basis |
|---|---|---|---|---|
| C1 | Seminal fluid proteins | The high-confidence Sfp list of Wigby et al. 2020, mapped to FlyBase IDs of the pinned release | Elevated (least constrained of all) | Swanson et al. 2001; Haerty et al. 2007; Wigby et al. 2020 |
| C2 | Sperm competition and female post-mating response | GO:0046692 sperm competition; GO:0045924 regulation of female receptivity (with descendants) | Elevated | Haerty et al. 2007 |
| C3 | Pathogen recognition | GO:0038187 pattern recognition receptor activity; GO:0002221 pattern recognition receptor signaling pathway | Elevated relative to the genome; recognition and signalling faster than effectors | Sackton et al. 2007 |
| C4 | Antiviral defence | GO:0051607 defense response to virus, plus the RNAi genes *AGO2*, *Dcr-2*, and *r2d2* | Elevated | Obbard et al. 2006, 2009 |
| C5 | Antibacterial effectors | GO:0019731 antibacterial humoral response | No strong expectation (contrast with C3) | Sackton et al. 2007 |
| C6 | Mitotic machinery | GO:0007052 mitotic spindle organization; GO:0000070 mitotic sister chromatid segregation | Constrained (not elevated). Known exception: centromeric proteins such as Cid, analysed separately and not removed | Malik & Henikoff 2001; Drosophila 12 Genomes Consortium 2007 |
| C7 | Neural function | GO:0007268 chemical synaptic transmission; GO:0007399 nervous system development | Constrained | Drosophila 12 Genomes Consortium 2007; Larracuente et al. 2008 |
| C8 | Ribosome | GO:0003735 structural constituent of ribosome | Constrained; **but codon-usage selection biases the count test toward elevation here (section 3.3, point 2)**, so C8 is also a check on that breakdown | Drosophila 12 Genomes Consortium 2007 |

GO IDs were checked against QuickGO on 2026-12-04; each is current, not obsolete, and in the stated aspect.

**Reported:** for every method, each category's signed statistic and adjusted p, with its dS, length, and GC3 profile. These are concordance counts against the expectations, without a pass/fail threshold and without any tuning. **Unexpected results are reported**, not explained away. If the GO annotation of the pinned release lacks a category, that is reported and no substitute is chosen afterwards.

## 8. Replication counts, uncertainty, and success criteria (fixed now)

| Cell type | Runs | Interval | Criterion |
|---|---|---|---|
| Each null (`long`, `bylen`, `tlds`; AD-art; AD-sel and AD-both under E_LA) × pair × divergence | 300 | Wilson 95% on the share of runs with ≥ 1 false BH discovery; about ±2.5 points at 5% | **Calibrated** if the rate is ≤ 5% and its upper bound ≤ 7.5% |
| Each planted cell | 150 | Bootstrap over runs for power, FDP, and their differences | Power and FDP (strict and unrelated) reported. Methods are compared **paired on the same genomes** (paired bootstrap; McNemar on any-false) |
| Exact-label cells (N0, N1 ×3, N1r, TL), each development pair | 300 | Wilson | As above |

**H3 is supported only if all of the following hold:**
1. `cb_len` is calibrated in every null cell of every pair at ×1 divergence.
2. Its power under `spikeds` is at least its power under `spike` minus 0.05.
3. Its power exceeds that of the best calibrated call-based method under `spikeds` by at least 0.05, with the paired 95% interval of the difference above 0.

Otherwise H3 is reported as not supported, partly supported, or failed in specific cells. **H4** is described, not tested against a threshold: calibration by divergence, with the first divergence at which the criterion fails. **H6** requires GOglm (Wald) not calibrated and GOglm-LRT calibrated in the held-out nulls.

## 9. Figures (the approved plan, made concrete)

1. **The problem.** Call rate against length and dS deciles in real pairs across divergences.
2. **Size of the error.** Naive tests by pair and divergence.
3. **Sources of false enrichment, separated.** Exact against estimator labels; the threshold; **annotation density** (AD-art, AD-sel, AD-both under E_L and E_LA).
4. **The dS dilemma (central figure).** Error under `tlds` against power under `spikeds`, every method, paired. Failed variants are shown.
5. **Divergence and breakdowns.** Calibration and power at ×0.5, ×1, and ×2. Calibration by term size and by mean D.
6. **External validation and comparators.** Held-out pairs, with GOglm Wald against GOglm-LRT. Failed cells are shown.
7. **Drosophila demonstration.** The C1–C8 categories by method, with dS, length, and GC3 profiles.
8. **Box: recommendations,** including when pairwise enrichment should not be attempted, and the estimand of the count test ("relative constraint, not positive selection").

## 10. Stopping rules

- **Futility.** If, after the first 100 runs of a null cell, the lower Wilson bound of `cb_len`'s rate exceeds 5%, that arm is stopped for that pair. It is reported as failed and is not redesigned.
- **No new methods.** One redesign of the uncertainty-aware method was allowed; it was `soft_cond`, so there are no more. Methods found failing in held-out data are reported as failing.
- **No extension without approval.** No divergence points, pairs, or generators beyond this design without approval. A cell that fails is not rerun with new seeds to obtain a better result.
- **Budget cap.** The campaign stops at 2,800 core-hours. If the projected total exceeds it, the lower-priority items are cut, in the order given in section 11, and the cut is reported.

## 11. Computational budget

Measured costs: about 170 s to simulate a genome and about 60 s for all non-GOglm methods. GOglm on InterPro, with the Wald and LRT tests, adds about 150 s. GOglm on GO adds about 400 s.

| Component | Runs | Core-hours |
|---|---|---|
| Estimator-label cells: 10 pair × divergence settings, each with 3 nulls × 300 and 4 planted × 150 | 15,000 | 1,600 |
| GOglm on GO: 100 runs per null cell at the six development settings | 1,800 (subset) | 200 |
| Annotation-density cells: AtAl and SlSt at ×1; 3 conditions × 2 strengths × (null 300 + planted 150) | 5,400 | 580 |
| Exact-label cells | about 10,800 | 90 |
| Drosophila and held-out pair preparation (dndsR runs and annotation) | — | about 70 |
| Reserve (about 10%) | — | 250 |
| **Total** | | **about 2,800** |

**Lean alternative: about 1,900 core-hours.** It drops GOglm on GO (−200), the SlSt divergence scaling (two settings × 1,500 runs, −320), and the AD planted cells (−195), and keeps 150 rather than 300 runs in the AD nulls (−190). These are also the cut order under the budget cap.

## 12. Novelty: structured search (2026-12-04) and what may be claimed

**Protocol.**
- Europe PMC REST search, which covers PubMed/MEDLINE, PMC full text, and preprints.
- Fixed queries in four themes, listed below with their hit counts on 2026-12-04.
- For each query, the 15 most-cited results were screened by title, plus direct searches for candidate prior work found in that screen or known from the earlier passes.
- **Limits.** This is a structured search, not a full systematic review: abstracts of all hits were not screened, Google Scholar and Web of Science were not searched, and the full-text queries are noisy. A citation-forward search from the key papers listed below is still needed before the introduction is written.

| Theme | Queries (hits) | Relevant prior work found |
|---|---|---|
| Threshold-free selection tests on gene sets | "dN/dS" "gene set" "rank" test selection (484); gene-set/pathway + selection title queries (9) | GSSA (Serra et al. 2011); Nielsen et al. 2005 (rank tests over GO); 2DNS (Daub et al. 2015, GBE); Vedanayagam et al. 2015 (pathway-level selection in *Drosophila*) |
| Conditional substitution-count models | conditional binomial nonsynonymous synonymous (118); Fisher exact test + numbers of substitutions (27) | **Zhang, Kumar & Nei 1997** (MBE): exact small-sample tests of nonsynonymous against synonymous counts, i.e. conditioning on the total, for single genes. **SnIPRE** (Eilertson et al. 2012): Poisson random-effects models of counts with gene covariates (polymorphism and divergence). **dNdScv** (Martincorena et al. 2017): Poisson/negative-binomial models of N and S counts with covariates, including group-level dN/dS. Obbard et al. 2009 |
| Low-dS estimation artifacts and time dependence | "time dependence" "dN/dS" (25); dN/dS low divergence bias (51) | Mugal et al. 2014 and 2020 (MBE): temporal dynamics of dN/dS and the inflation of ω in closely related species; Wong et al. 2004 (accuracy of methods); Rocha et al. 2006 (time dependence in bacteria; known from earlier passes) |
| Bias in gene-set inference from evolutionary scans | GO + positive selection + gene length (271); Ka/Ks + GO + false positive (118); "storytelling" (1) | **Pavlidis et al. 2012** (MBE, "A critical assessment of storytelling"): GO categories from genomic scans are prone to false narratives; validation is needed. Kosiol et al. 2008 (length controls in GO enrichment of selection); GOseq (Young et al. 2010); Gowinda (Kofler & Schlötterer 2012); GOglm (Mi et al. 2012) |

**What this changes.**
- **Conditioning on total substitutions is classical.** Exact tests that condition a gene's nonsynonymous count on its total date at least to Zhang, Kumar & Nei 1997. Count models with covariates and overdispersion exist (SnIPRE, dNdScv). **The paper must not claim the conditional count test as a new method.**
- Gene-set selection tests without thresholds exist (GSSA, Nielsen et al. 2005, 2DNS).
- That GO enrichment of genomic scans can mislead is established in general (Pavlidis et al. 2012), and so is length bias (GOseq, Gowinda, GOglm).

**What appears new** (no counter-example found; to be rechecked by the citation-forward search):
1. The quantified failure of thresholded *pairwise* dN/dS calls under estimator-noise nulls (H1).
2. The structural identifiability limit of call-based dS adjustment (H2), shown across model-based, stratified, and matched adjustments.
3. The explicit demonstration that conditioning on total substitutions removes the divergence nuisance where conditioning on estimated divergence does not, applied to gene-set enrichment, with its divergence limit (H3, H4). The new element is the application and the comparison, not the principle.
4. The calibration of published comparators in this domain, including the GOglm Wald failure and its cause (H6).
5. The annotation-density non-identifiability with two explicit estimands (H5).

**The framing therefore becomes** "a diagnosis and a calibrated comparison, with a classical conditioning principle shown to resolve the dS dilemma within limits". It is not "a new test".

## 13. Decisions for the maintainer

1. Approve this design as the confirmatory protocol, or ask for changes, before the freeze record is written.
2. Annotation density: E_L as the primary estimand with E_LA beside it (recommendation), or the reverse.
3. GOglm: carry both the published Wald form and GOglm-LRT (recommendation), or only one.
4. Budget: full (about 2,800 core-hours) or lean (about 1,900).
5. The pinned Drosophila releases (FlyBase and *D. simulans* assembly) are to be chosen at freeze. The category definitions above are frozen as written unless the maintainer changes them now.

## References cited here (verified through Europe PMC, 2026-12-04)

- Daub JT et al. 2015 *Genome Biol Evol* doi:10.1093/gbe/evv083
- Drosophila 12 Genomes Consortium 2007 *Nature* doi:10.1038/nature06341
- Eilertson KE, Booth JG, Bustamante CD 2012 *PLoS Comput Biol* doi:10.1371/journal.pcbi.1002806
- Haerty W et al. 2007 *Genetics* doi:10.1534/genetics.107.078865
- Kofler R, Schlötterer C 2012 *Bioinformatics* doi:10.1093/bioinformatics/bts315
- Larracuente AM et al. 2008 *Trends Genet* doi:10.1016/j.tig.2007.12.001
- Malik HS, Henikoff S 2001 *Genetics* doi:10.1093/genetics/157.3.1293
- Martincorena I et al. 2017 *Cell* doi:10.1016/j.cell.2017.09.042
- Mugal CF, Wolf JBW, Kaj I 2014 *Mol Biol Evol*, "Why time matters"
- Mugal CF et al. 2020 *Mol Biol Evol* doi:10.1093/molbev/msz203
- Obbard DJ et al. 2006 *Curr Biol* doi:10.1016/j.cub.2006.01.065
- Obbard DJ et al. 2009 *PLoS Genet* doi:10.1371/journal.pgen.1000698
- Pavlidis P et al. 2012 *Mol Biol Evol*, "A critical assessment of storytelling"
- Sackton TB et al. 2007 *Nat Genet* doi:10.1038/ng.2007.60
- Swanson WJ et al. 2001 *PNAS* doi:10.1073/pnas.131568198
- Wigby S et al. 2020 *Phil Trans R Soc B* doi:10.1098/rstb.2020.0072
- Young MD et al. 2010 *Genome Biol* doi:10.1186/gb-2010-11-2-r14
- Zhang J, Kumar S, Nei M 1997 *Mol Biol Evol* doi:10.1093/oxfordjournals.molbev.a025743

Earlier-pass references (GSSA, Nielsen et al. 2005, GOglm, Kosiol et al. 2008, Rocha et al. 2006, Wong et al. 2004) are in [enrichment-paper-design.md](enrichment-paper-design.md).
