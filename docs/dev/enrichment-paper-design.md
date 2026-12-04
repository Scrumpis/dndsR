# Methods paper: bias in functional enrichment of pairwise dN/dS calls (design for approval)

**Update 2026-12-04:** the approved pilot has run; results, refined hypotheses, the full design and its budget: [enrichment-paper-pilot.md](enrichment-paper-pilot.md). The GOglm defect of section 3.4 is diagnosed and repaired there.

Status: **proposal for the maintainer's approval (2026-12-03). Nothing here has been run for the paper.** Written at the maintainer's request: "a methods-forward paper on the statistical biases of pairwise dN/dS-based functional enrichment and their correction, with dndsR as the implementation", with "a targeted literature and novelty assessment", the recovery of "the existing enrichment experiments, their limitations, the exact definition of the reported 70% false-enrichment frequency, calibration results, power, and failed conditions", the dS-conditioning question, comparators, a narrative, a figure outline, and a minimum experimental design. "Do not launch the new manuscript experiments yet." It replaces [methods-paper-concept.md](methods-paper-concept.md) (an interpretation-agent benchmark) as the publication target, and it supersedes the unlaunched phase C of [enrichment-correction-study.md](enrichment-correction-study.md) if approved (section 6).

Public-safe: public genomes and simulations only.

## 1. The scientific question

A common analysis: estimate dN/dS for each 1:1 ortholog pair between two genomes, call genes with dN/dS > 1 (or in the top quantile) "under positive selection", and test GO, InterPro or pathway terms for over-representation among the called genes. **Does that procedure find functions enriched for selection, or functions enriched for genes whose ratio is noisy?**

Three linked claims to test:

1. **The call is confounded.** For a pairwise estimate, P(dN/dS > 1) depends strongly on gene length and on dS, through estimation noise, independent of selection. Terms whose genes are short or slowly evolving then appear enriched. The bias runs in the *opposite* direction from the length bias known for likelihood-ratio tests of selection, where long genes have more power.
2. **Standard enrichment tests are valid for the wrong hypothesis.** Fisher-type tests (and topGO) test whether the call rate differs between a term and its universe. Under confounding that hypothesis is true, so the tests are "right" while the biological conclusion is wrong. This is not a multiple-testing failure.
3. **Correcting for it is not free, and conditioning on dS is the hard part.** dS is part of the ratio. Adjusting for estimated dS removes noise-driven false terms, but it also removes genuine signal when selected genes differ in dS. A term-level test built on the call cannot separate these two cases. A test that models the substitution counts themselves may be able to, and that is the paper's methodological question.

## 2. Literature and novelty (targeted search, 2026-12-03)

The searches were targeted, not systematic. "Not found" means not found in them.

| Work | What it does | Relation to this paper |
|---|---|---|
| Young et al. 2010, *Genome Biol* 11:R14 (GOseq) | RNA-seq: differential-expression power rises with transcript length, so long-gene categories look enriched; corrected with a probability weighting function and the Wallenius distribution | The template: a selection bias in the gene list, removed by weighting the null. Here the bias has another source (estimator noise, not power), another direction (short, low-dS genes), and a second covariate that is part of the statistic |
| Mi et al. 2012, *PLoS ONE* 7:e46128 (GOglm) | Logistic regression of DE significance on category membership with length as covariate; avoids dichotomizing | Comparator; its covariate-in-regression idea is close to ours. Not designed for a covariate that is a component of the outcome |
| Derbyshire, Harper & Lopez-Ruiz 2021, *GBE* evab167 | 12 *Botrytis* genomes; site models; transcription factors enriched among positively selected genes, "still apparent after two complementary controls for detection bias due to sequence length" | The usual concern in selection scans: **long** genes have more power under codeml-type tests. Our bias is pairwise-ratio noise favouring **short** and **low-dS** genes. Shows that length control is expected practice, but in the other direction from ours |
| del Amparo et al. 2021, *Brief Bioinform* 22:bbaa431 | Review of biases in dN/dS estimation (codon usage, recombination, and others) and methods that correct them | Covers estimation bias per gene, not the downstream enrichment step. Our contribution starts where it stops |
| Mugal, Wolf & Kaj 2014, *MBE* 31:212 | dN/dS at short time scales: bias from polymorphism, and large random error for short genes and low divergence | Mechanism for claim 1 at shallow divergence; no enrichment analysis |
| Kryazhimskiy & Plotkin 2008, *PLoS Genet* | dN/dS within populations does not follow the between-species expectations | Context for very shallow pairs |
| Meta-analysis of positively selected genes in human brain (PMC3622023) | Reports enrichment "to some extent affected by the gene length bias" | Shows the problem is recognised ad hoc, without a calibrated correction |

**What dndsR's existing results establish beyond this work** (evidence in section 3):

- The bias, measured with the real estimator on real gene tables. Labels come from simulated codon evolution with omega unrelated to annotation, and the call rate falls from 2.2% to 0.14% across length quintiles, as in the real data (3.1% to 0.09%).
- Its size: Fisher-type tests report a false term in up to 70% of null genomes at *A. thaliana*–*A. lyrata*, and topGO's default in 43%.
- The decomposition: the excess is confounding, not multiple-testing failure (study N, exact labels).
- A selected and confirmed correction, on new seeds and a held-out family, with an independent reimplementation.
- Dependence on divergence: largest at shallow pairs, where most published pairwise scans are done.

**Not found in the search, so the claimed novelty:** a calibrated, simulation-validated treatment of enrichment among **pairwise dN/dS calls** that (i) shows the bias favours short and low-dS genes, (ii) separates confounding from multiple testing, and (iii) confronts the circularity of adjusting for dS. Claim (iii) is open (section 4). It would make the paper more than "goseq for dN/dS".

**Before writing, a systematic search is needed.** Web of Science or Scopus for "dN/dS" or "Ka/Ks" combined with "enrichment", "GO" and "bias"; citations of GOseq and GOglm in evolutionary journals; and tools (KaKs_Calculator pipelines, PosiGene, FUSTr, VESPA). The aim is to find any prior correction and to quantify how common the naive procedure is: a sample of, say, 50 recent papers coded for divergence, threshold and whether length or dS was controlled. That count is the paper's motivation figure. Literature review only; no compute.

## 3. What the existing experiments show (recovered, with their limits)

All on public genomes; evidence pages in `docs/validation/`.

### 3.1 The "70%" figure, exactly

- **Source:** [enrichment-confounding.md](../validation/enrichment-confounding.md), selection runs (seeds from 100,000; image `dndsr_v0.2.0`).
- **Definition:** in a null scenario (omega drawn without regard to any term), the share of simulated genomes in which **at least one term** is significant at BH 0.05. Every discovery is false under a complete null, so this is both the family-wise error rate and the FDR (FDR = P(V > 0)).
- **The cell:** Fisher's test (equal to `term_enrichment`, `ipr_enrichment` and classic GO) gave **69.8%**, GO terms, *A. thaliana*–*A. lyrata* (AtAl), scenario `bylen`: omega scaled by the gene's length decile, labels from dndsR's real Comeron estimator on sequences evolved under a codon model.
- **It is the worst of 36 cells**, so it is a maximum, not a typical value. Other cells: 8 of 36 above 5% for Fisher. topGO's `weight01` default: 43.0% (33.7–52.8) on the clean `bylen` null at AtAl, 3.3% on `long`. AtCr: 5.0% and 0%. AtBr: 0% and 11.1%, few runs.
- **Replicated on new seeds:** 65.3% (57.4–72.5) at the same cell. Across all 1,300 AtAl confirmation null runs, Fisher's rate was 24.7%.
- **On a held-out pair** (tomato–potato, Solanaceae, UniProt terms), Fisher's worst cell is 7.5%: **the excess depends strongly on the pair.**
- **Wording for the paper:** "up to 70% of null genomes, in the worst of 36 settings; about 25% averaged over the AtAl null settings; under 8% in a held-out pair". Never "70%" alone.

### 3.2 Decomposition (study N, [enrichment-error-calibration.md](../validation/enrichment-error-calibration.md))

Exact labels with known probabilities, at AtAl.

- **Exchangeable labels (N0):** every test controlled. Fisher 1.3%, topGO 0/100, `covariate_enrichment` 0.3–1.0%.
- **Covariate-driven labels (N1):** Fisher 33.0% (GO) and 41.7% (InterPro), topGO 21%. Fisher's false terms have a median true relative risk of 5 (GO) and 9.8 (InterPro). `covariate_enrichment` 0.3–1.0%; `cmh_10x10` 2%.
- **Mixed nulls:** Fisher's FDP 20–34% against at most 1.7%.
- **Power at small spikes (2–5% of a term's genes):** under 18% for every test. This is a weak-signal regime: it shows the tests are similar, not that any test is powerful.

### 3.3 Correction, selection and confirmation ([enrichment-confounding.md](../validation/enrichment-confounding.md))

- **Selection:** 10 candidates were fixed before any run, with a rule fixed before results (at most 5% in every null cell; then highest power). Eligible: `pb_floor` (2.7% worst) and `cmh_10x10` (2.3%). Chosen: `pb_floor`, as `covariate_enrichment`. A logistic model of the call on splines of log length and log dS; Poisson-binomial tail per term; probability floor of 0.1 × the positive rate.
- **Failed candidates, reported:** `pb_len` (length only) 11.6%; `pb_len_ds` without the floor 36.2%; `pb_add3` 27.6%; `pb_rich` 37.2%; `cmh_5x5` 9.0%; a length/dS filter 9.7%. An interaction model was dropped in the pilot because the fits separated. **Without the floor, every logistic variant fails when positives are few.**
- **Confirmation on new seeds:** worst 5.0% (2.2–11.2), exactly at the limit; 0.6% over 3,900 null runs. A follow-up of 1,000 runs in that cell gave 1.2% (0.7–2.1).
- **Held-out pair (tomato–potato):** worst 2.5%; power above Fisher's at low spike shares (61% against 47% at share 0.1, omega 1.5).
- **Reproduction:** an independent Python refit agrees in all 4,800 comparisons. Note: the refit's first version diverged, and that was a bug in the check.
- **Real term lists (illustrative only):** at AtAl, 9 GO terms under Fisher, 0 under the correction; 24 InterPro terms, 16 kept. One external comparison (defensin-like family neutral in Mondragón-Palomino et al. 2017) was chosen after seeing the result, so it supports rather than validates.

### 3.4 Failed or unestablished conditions (must be reported)

- **`q0.95` threshold:** `covariate_enrichment` 11.0% (6.3–18.6) at AtAl. Not calibrated.
- **Divergent pairs:** at *B. rapa* (3 genes above 1) and *Prunus*–*Malus* (0), nothing can be called, so every method "passes" trivially. Power collapses with divergence whatever the method.
- **Phase D of the correction study** (exploratory, AtAl only; run at half the designed counts, 100 runs per null cell; full table, not frozen: `dndsr-runtime/enrich-corr/harness-test/sumD-AtAl_*.tsv`, to be regenerated with the frozen summary before any use). It found new failures for the shipped method:
  - **Annotation-density dependence (N1r):** when the call also depends on how many terms a gene has, `pb_floor` reaches 22% (GO) and 13% (InterPro) at a 10% positive share, and `cmh_10x10` 30%. Only `goseq_both` came close (18% GO). Annotation richness is a plausible real confounder (well-studied genes are longer and more conserved). No candidate controls it.
  - **Fisher** reaches 97–100% in several confounded exact cells.
  - **GOglm, as implemented here (a score test),** is at 99–100% even under exchangeable labels (N0). That is almost certainly a defect in our adaptation, not evidence about GOglm. It must be fixed or dropped before any comparison is reported.
- **Earlier defects in the study tooling** (all recorded in the study design): incomplete files counted as complete; an exact generator that cannot be fitted with few positives; overlapping seed ranges.

### 3.5 The dS-conditioning question: what phase D already shows (exploratory)

The maintainer asked whether conditioning on estimated dS introduces bias, given its relationship with the estimated ratio. Two of phase D's generators were designed for this ([enrichment-correction-study.md](enrichment-correction-study.md), Q2), and they pull in opposite directions:

| Generator (AtAl, dN/dS > 1, 100 or 50 runs) | What is true | Fisher | `pb_len` (length only) | `pb_floor` (length + dS) | `cmh_10x10` |
|---|---|---:|---:|---:|---:|
| **TL**: terms whose genes have lower true dS, omega unchanged (exact labels, 10% positives) | No term is enriched for selection: a test must **not** call them | 100% any false term (GO) | **49–97%** | **1%** | 4–5% |
| **tlds**: the same with the real estimator | Same | 69% (GO), 44% (IPR) | 2% | 0% | 1–2% |
| **spikeds**: 5% of a term's genes get omega 3 **and** lower dS | The term **is** enriched for selection: a test should call it | power 26%, FDP 21% | power **41%** | power **8%** | power 14% |

- **Adjusting for dS is necessary:** without it, terms of slowly evolving genes are called (TL).
- **It also costs real signal:** when selection and low dS coincide in a term, the dS-adjusted test loses most of its power (spikeds).
- **The two cases are indistinguishable** to any test that sees only the call, length and estimated dS. Both give a term with more calls and lower dS than its universe.
- This is a structural limit of threshold-based enrichment, not a tuning problem. It is also the strongest motivation for the count-based approach in section 4. These are development runs on one pair, so they motivate the design; they are not results.

## 4. Approaches to compare

| Class | Method | Why |
|---|---|---|
| Naive | Fisher/hypergeometric; topGO `weight01` | What users run; dndsR's defaults |
| Call-based, covariate-weighted | `covariate_enrichment` (`pb_floor`); `cmh_10x10`; GOseq with a PWF on length and on the fitted probability; GOglm (fixed) | The published family of corrections (GOseq, GOglm) and ours |
| **Count-based (new)** | Per gene, the substitution counts the ratio is built from: synonymous and nonsynonymous differences and sites (dndsR already records NG86 sites and differences in `_dnds_reliability.tsv`). Test per term whether nonsynonymous differences are in excess **given** synonymous differences, sites and length: a Poisson or negative-binomial GLM with offset log(N sites), with the gene's synonymous count (or a smooth of it) as covariate and the term indicator as the effect | Uses all genes, not a thresholded subset; no ratio, so no division by a noisy dS. The conditioning on dS becomes conditioning on an observed count, whose noise the model represents. Whether this separates TL from spikeds is the key question |
| **Uncertainty-aware** | Per-gene posterior or bootstrap P(omega > 1) (from the same counts, or codon-model likelihood per pair), summed per term against its expectation; or a rank test on a shrunken omega | Replaces the hard threshold that creates the noise selection |
| **Covariate-matched** | Each term's genes matched to background genes on length, dS and annotation density; the call rate compared within matched sets (permutation) | Model-free; transparent; a check on the parametric methods |
| Reference | Oracle (true probabilities, where the generator knows them) | Upper bound on power |

**Hypotheses for the paper, fixed before running:**

- H1: naive tests are anticonservative for the selection question in proportion to the length and dS gradient of the call rate.
- H2: call-based adjustment controls error under TL-type confounding but loses power under spikeds-type signal.
- H3: the count-based and uncertainty-aware tests control error under TL **and** retain power under spikeds better than call-based adjustment.

H3 may fail. If no method can separate the two cases, the paper reports that as a limit of pairwise designs, with guidance (report term lists only with their dS profile; use multi-species branch-site tests). That is still a useful result.

## 5. Narrative and figures

**Title (working):** "Functional enrichment of pairwise dN/dS outliers reflects estimation noise: diagnosis, calibration and correction".

1. **Fig. 1, the problem.** Call rate against length and dS deciles in real pairs across divergences. Literature survey: how often the naive procedure is used, and at what divergences.
2. **Fig. 2, the size of the error.** Probability of any false term under estimator-noise nulls, by pair and divergence, for the naive tests (the 70% maximum shown in context, with the held-out 7.5%).
3. **Fig. 3, decomposition.** Exchangeable labels (all tests valid) against covariate-driven labels (naive tests fail); relative risk of the false terms: correct answers to the wrong question.
4. **Fig. 4, the dS dilemma.** TL against spikeds for every method: error under TL on one axis, power under spikeds on the other. Call-based methods sit on a trade-off line; the question is whether count-based ones leave it.
5. **Fig. 5, calibration on held-out clades.** Every method, every confirmation pair, complete nulls and mixed nulls, with intervals. Failed cells shown, not hidden (annotation density, quantile thresholds, divergent pairs).
6. **Fig. 6, real data.** Side-by-side term lists on public pairs, each term with its dS and length profile and stability under sensitivity runs. Illustrative; not calibration evidence.
7. **Box: recommendations.** When pairwise enrichment can be trusted, what to report, and the diagnostic (does the call depend on length and dS?), with its validated sensitivity.

dndsR is the implementation: one command per method, every run recorded; the simulator and the benchmark are released as part of the paper.

## 6. Minimum experimental design (for approval; nothing launched)

It reuses the corrected phase C machinery (`enrich-corr-*`, with the six defects of the accounting fixed) and replaces the infeasible confirmation of [enrichment-correction-study.md](enrichment-correction-study.md).

| Component | Minimum |
|---|---|
| **Pairs** | Development: AtAl and tomato–potato (already used). Held-out confirmation: **three clades outside Brassicaceae and Solanaceae**, chosen by the eligibility rule already written (at least 50 genes with 1 < dN/dS < 10, the annotation gate, query family unused), in the fixed order Rosaceae, Fabaceae, Poaceae, Salicaceae, Malvaceae, Cucurbitaceae. At least one non-plant pair (for example *Drosophila melanogaster*–*D. simulans*, or human–macaque), so the claims are not plant-specific; it would be added to the order before any pair is built |
| **Divergence** | Each pair at its own divergence, plus the simulator's ×0.5 and ×2 scaling, so the claims are stated by dS range |
| **Generators** | N0; N1 at three strengths; N1r (annotation density); TL; estimator `long`, `bylen`, `tlds`; planted `spike` and `spikeds` at shares 0.05 and 0.2. The dS dilemma (TL against spikeds) is the primary contrast |
| **Methods** | Section 4: naive (2), call-based (4), count-based (1), uncertainty-aware (1), matched (1), oracle |
| **Null calibration** | 300 runs per complete-null cell (Wilson interval about ±2.5 points at 5%); criterion: at most 5%, upper bound at most 7.5% |
| **Power and FDR** | 150 runs per planted cell; FDP at most 5%; power against the oracle |
| **Held-out rule** | Methods and the count model frozen on development pairs, with their code hash, before any confirmation pair's labels are generated. Seeds in a new, non-overlapping range |
| **Real-data demonstrations** | Every confirmation pair's real term lists under each method, with term dS and length profiles and the sensitivity runs. Illustrative |
| **Independent checks** | Count-based model reimplemented outside R (as `covariate-refit.py` did); GOseq run from its own package |
| **Literature survey** | Coded sample of published pairwise-enrichment studies (section 2) |

**Cost (to be measured by a pilot before approval of the full runs):** the earlier per-run times (135 core-seconds exact labels, 483 estimator labels, all candidates) suggest about 1,500–2,500 core-hours for development and confirmation at these counts with fewer cells than the old design. The count-based and matched methods add little per run. A pilot of 20 runs per generator on AtAl, about 10 core-hours, would fix the estimate. **Not launched.**

**Decisions for the maintainer:**

1. The scientific question and the three hypotheses (sections 1 and 4).
2. Whether this design supersedes the unlaunched phase C of the correction study.
3. The non-plant pair.
4. The budget, after the pilot.
5. Whether GOglm is fixed (score-test defect) or dropped as a comparator.

## 7. Limits stated in advance

- Simulations use one omega per gene, no indels or recombination, and stationary codon usage. The estimator labels inherit the real estimator; the exact labels test the logic.
- Genes are treated as independent; tandem families are tested only in part (`rotate`).
- A planted "true" term is true only in simulation. No method here is evidence of selection in real genomes; real term lists are leads.
- Divergent pairs carry so few calls that calibration there is uninformative, and the paper must say so rather than count them as passes.
