# Enrichment methods paper: feasibility and costing pilot (results), refined hypotheses and full design for approval

> **Superseded for the design (2026-12-04, later):** the preparatory checks, final hypotheses, mathematical rationale and confirmatory design are in [enrichment-paper-final-design.md](enrichment-paper-final-design.md). This file keeps the pilot record.

Status: **pilot run once (approved 2026-12-04, "approximately 10 core-hours"); 12.0 core-hours used.** The full campaign is not launched. These are pilot numbers: 12 runs per cell on one pair, read for feasibility, direction and cost, never as calibration or power estimates. Design and literature: [enrichment-paper-design.md](enrichment-paper-design.md).

Maintainer, 2026-12-04: treat every method as a competing hypothesis (`covariate_enrichment` is not assumed best); separate the sources of false enrichment (estimator, threshold, length, dS, annotation structure); study the identifiability limits of binary calls; ask whether count-based and uncertainty-aware tests recover information lost to thresholding; repair and independently validate GOglm before interpreting it; report failures; run a systematic novelty assessment; include external taxonomic validation and a biologically meaningful real-data demonstration.

## 1. What was run

| Part | What | Compute |
|---|---|---|
| GOglm repair | Diagnosis of the old score test; GOglm re-implemented as published; equality with the authors' code | 0.2 core-hours |
| GOglm null check | Repaired GOglm, old score test and Fisher on 20 saved phase D exact-label genomes (AtAl; 10 with exchangeable labels, N0; 10 covariate-driven, N1_1), GO and InterPro | 2.9 |
| Simulation pilot | 48 AtAl genomes simulated with known omega and the real Comeron estimator, now also writing each pair's Nei–Gojobori counts: `bylen` (null), `tlds` (null; 5 terms' genes with true dS halved), `spike_0.05_3` (5% of 5 InterPro terms' genes at omega 3), `spikeds_0.05_3` (the same, with those terms' dS halved); 12 runs each, seeds 7,100,000–7,100,311; 11 methods, GO (BP, MF, CC) and InterPro; plus GOglm with a continuous statistic (InterPro) | 8.6 |
| Smoke runs, summary | | 0.3 |

Code (all in `tools/dev/validation/`): `sim-genome.R` (new option `DNDSR_SIM_COUNTS=1`, deterministic, so earlier scenarios draw the same numbers), `enrich-paper-methods.R`, `enrich-paper-goglm.R`, `enrich-paper-goglm-cont.R`, `enrich-paper-pilot-summary.R` (scoring rules written before the results were read). Image: dndsR v0.4.0 (`f1b42d9d`), study library of `enrich-corr`. Runs: `dndsr-runtime/enrich-paper/`.

## 2. GOglm: repaired, verified, and still not calibrated here

- **The old defect.** The phase D "goglm" was a one-sided logistic score test of the term in a model of the call, read against the normal distribution. With 189 calls among 20,286 genes, a term of 11 genes expects 0.1 calls, and 2 calls gave z = 5.9 (p = 1e-9), against a per-term likelihood-ratio p of 0.002. The normal approximation of a sparse score fails, and the test was also not GOglm's model. **This is a defect in our adaptation, now recorded as such.**
- **Repair.** GOglm as published (Mi et al. 2012; the authors' package GOglm 0.4.2, `goglm()`): per term, `glm(member ~ Sig.stat + Length, quasibinomial)`, with the Wald t-test of `Sig.stat` kept when its coefficient is positive. **Independent check:** our implementation equals the authors' own function on all 1,490 InterPro terms of one genome (largest difference 0).
- **Calibration of the faithful method, with a 0/1 call as `Sig.stat`:** false terms in 9 of 10 (GO) and 10 of 10 (InterPro) **exchangeable-label** genomes, against 0 of 10 for Fisher. With the call depending on length and dS (N1_1): 10 of 10 (length only) and 8–10 of 10 (length and dS), against 7 (GO) and 2 (InterPro) of 10 for Fisher.
- **With a continuous statistic,** as GOglm was designed (the gene's one-sided count test of omega > 1, transformed by GOglm's own `d.log`): false terms in 11 of 12 (`bylen`) and 12 of 12 (`tlds`) simulated null genomes.
- **Reading.** The implementation is correct, but the published test does not hold its level in this setting, with either statistic. The likely cause, **not yet tested**, is the Wald test for rare category membership (10–300 genes of 20,000) with a quasibinomial dispersion estimate. GOglm's published validation concerned RNA-seq categories and DE p-values, so this is a domain limit, not a claim that GOglm is wrong in its own setting. The paper may report it, but only once the cause is shown (a bounded check is in section 6).

## 3. Pilot results (12 runs per cell; indicative only)

Rates are the share of runs with at least one false term at BH 0.05 (in planted cells, false = neither planted nor overlapping the planted genes beyond chance; `pilot_summary.tsv` has every row, with Wilson intervals of about ±25 points).

| Method | Class | `bylen` null, GO / IPR | `tlds` null, GO / IPR | Power, `spike` (IPR) | Power, `spikeds` (IPR) | Cost per run |
|---|---|---|---|---|---|---|
| Fisher | naive | 6 / 2 of 12 | 9 / 4 | 0.13 (FDP 0.19) | 0.27 (FDP 0.31) | 0 s |
| `pb_floor` (= `covariate_enrichment`) | call, adjusted | 0 / 0 | 1 / 1 | 0.32 | **0.07** | 2 s |
| `cmh_10x10` | call, stratified | 0 / 0 | 0 / 0 | 0.25 | 0.12 | 2 s |
| `matched` (length × dS × annotation richness) | call, stratified | 2 / 0 | 0 / 0 | 0.30 | 0.15 | 2 s |
| GOglm, call (length; length + dS) | published comparator | 10 / 12; 8 / 11 | 9 / 12; 8 / 12 | not interpretable | not interpretable | 130–200 s |
| GOglm, continuous (IPR) | published comparator | – / 11 | – / 12 | not interpretable | not interpretable | 120 s (IPR) |
| **`cb_len`: Nd given Nd + Sd, length-adjusted, beta-binomial** | **count** | 1 / 1 | 1 / 1 | 0.27 (FDP 0.05) | **0.30** (FDP 0.03) | 0.2 s |
| `cb_lenD`: the same plus log(Nd + Sd) | count | 5 / 2 | 3 / **12** | 0.10 | 0.85, with excess false terms | 0.2 s |
| `nb_sd`: Nd negative binomial given observed Sd | count | 4 / 6 | 6 / 5 | 0.90, with excess false terms | 0.57, with excess false terms | 2 s |
| `soft`: posterior P(omega > 1), information-adjusted | uncertainty-aware | 12 / 12 | 12 / 12 | not interpretable | not interpretable | 0.2 s |
| `oracle_call` (Fisher on the true call) | reference | 0 / 0 | 1 / 0 | 0.62 | 0.70 | 0 s |

What the pilot shows, as directions to be tested:

1. **The problem reproduces.** Fisher's test calls false terms in 17–75% of null genomes, more in GO than in InterPro, as in phase D.
2. **The dS dilemma reproduces for every call-based adjustment.** `pb_floor`, `cmh_10x10` and `matched` all control both nulls, and all lose power when selection and low dS coincide. `pb_floor` drops from 0.32 to 0.07; the stratified tests drop less (0.25–0.30 to 0.12–0.15). So the loss is not specific to the logistic model.
3. **One count-based test appears to leave the trade-off.** `cb_len` conditions on the total substitutions of each gene, not on an estimated dS. Under Poisson substitution, Nd given Nd + Sd is binomial with p = ωN/(ωN + S) at any divergence, so a term with halved dS but the same omega is not called. In the pilot it was near nominal in both nulls (1 of 12 each) and kept its power under `spikeds` (0.30 against 0.27 under `spike`), with FDP 0.03–0.05. This is the result H3 predicted, on 12 runs, with intervals that cannot exclude a modest excess. It needs the full calibration.
4. **Conditioning on a noisy proxy of dS reintroduces the confounding.** Adding log(Nd + Sd) (`cb_lenD`) failed the `tlds` null in 12 of 12 runs. Conditioning on the observed Sd (`nb_sd`) failed both nulls. This is the identifiability point in a sharper form: conditioning on total substitutions works; conditioning on an estimate of divergence does not.
5. **Thresholding discards information, but the ceiling is modest at this effect size.** Even the oracle call reaches only 0.62–0.70 power. `cb_len` (0.27–0.30) is at the level of the best call-based tests under `spike`, not above them. Its advantage is robustness to the dS of the signal, not raw power.
6. **Failures to report:**
   - GOglm, as above.
   - `soft` fails every null (its variance model is inadequate; the naive form of the uncertainty-aware approach does not work).
   - `cb_*` and `nb_sd` give no variance for 1–4 large GO terms in most runs (a numerical cancellation in the projected variance; these are "partly unavailable" in the summary and must be fixed before any full run).
   - `matched` called a false GO term in 2 of 12 `bylen` runs.

## 4. Refined scientific hypotheses (for approval, before the full study)

- **H1 (unchanged; pilot direction: supported).** Naive tests of thresholded pairwise calls are anticonservative for the selection question, in proportion to the length and dS gradient of the call rate.
- **H2 (sharpened; supported).** Every call-based adjustment for dS (model-based, stratified or matched) controls dS-driven false enrichment at the cost of power when selection coincides with low dS. A binary call, with length and estimated dS, cannot tell the two cases apart. This identifiability limit is structural, not a matter of tuning.
- **H3 (sharpened).** A test of nonsynonymous excess **conditional on the total number of substitutions** (and length) is free of the divergence nuisance under Poisson substitution. It therefore controls the `tlds` null and keeps power under `spikeds`. Conditioning on estimated dS, observed Sd or total substitutions as covariates does not.
- **H4 (new).** H3 holds only within a divergence range. Multiple hits and synonymous saturation break the binomial argument at high dS. The test should become anticonservative or conservative as divergence rises, and the full study must find where.
- **H5 (new).** Annotation density is a confounder of a different kind: it can be genuinely associated with omega, not only with its estimate. Its role depends on the estimand: "excess omega relative to genes of similar length", or "relative to genes of similar length and annotation". That is a definitional choice (decision 2 below), not a calibration result.
- **H6 (new, comparator).** GOglm's Wald test is anticonservative for rare category membership, whatever `Sig.stat` is. If the bounded check confirms it, it is a general warning for published enrichment comparators.

## 5. Proposed figure structure

1. **The problem.** Call rate against length and dS deciles in real pairs across divergences, with a coded literature sample of how pairwise enrichment is used.
2. **Size of the error.** Probability of any false term for the naive tests by pair and divergence, with the 70% maximum in context and held-out pairs beside it.
3. **Sources of false enrichment, separated.** Exact labels (exchangeable; covariate-driven; annotation-driven) against estimator labels (`long`, `bylen`, `tlds`), and the threshold (dN/dS > 1, quantiles). Each source is switched on alone.
4. **The dS dilemma and its resolution (central figure).** Error under `tlds` against power under `spikeds` for every method. Call-based methods lie on one trade-off curve; count-conditional tests are tested for leaving it, with the failed count variants shown.
5. **Divergence limit.** Calibration and power of the count test at ×0.5, ×1 and ×2 divergence, with the point where it fails (H4).
6. **External validation.** All methods on the held-out clades and the non-plant pair, nulls and planted, with intervals. Failed cells are shown, not hidden.
7. **Real-data demonstration.** Side-by-side term lists in two public pairs. Each term is shown with its dS and length profile, and checked against categories whose rapid evolution is established independently of pairwise enrichment (decision 6). Illustrative.
8. **Box: recommendations,** including when pairwise enrichment should not be attempted.

## 6. Experimental design for the full study (for approval; not launched)

| Component | Proposal |
|---|---|
| Methods | Fisher, topGO `weight01`; `pb_floor`, `cmh_10x10`, `matched`; GOseq (length and fitted-probability PWF); GOglm (continuous statistic only, after the bounded check); `cb_len` as the primary count test, with its variance fixed; `cb_lenD` and `nb_sd` kept as instructive failures; a redesigned uncertainty-aware test, or none (decision 4); oracle |
| Freeze rule | All methods and settings frozen with their code hash on the development pairs before any held-out label is generated; new non-overlapping seeds |
| Development pairs | AtAl and tomato–potato (SlSt), at divergence ×0.5, ×1 and ×2 |
| Held-out pairs (external taxonomic validation) | Three clades outside Brassicaceae and Solanaceae, by the existing eligibility order (Rosaceae, Fabaceae, Poaceae, Salicaceae, Malvaceae, Cucurbitaceae), plus one non-plant pair (decision 3). Each at its own divergence |
| Generators | Exact labels: N0, N1 at three strengths, N1r, TL (call-based methods only; no counts). Estimator labels with counts: `long`, `bylen`, `tlds`; `spike` and `spikeds` at shares 0.05 and 0.2, omega 3. A new count-level annotation-density generator, depending on decision 2 |
| Runs | 300 per null cell (Wilson about ±2.5 points at 5%; criterion: rate at most 5%, upper bound at most 7.5%); 150 per planted cell |
| Bounded checks before the main runs | (a) GOglm: Wald against likelihood-ratio and Firth tests on the 20 saved exact-label genomes (about 3 core-hours); (b) `cb_len` variance fix verified against an independent Python reimplementation and on 50 `tlds` runs (about 7 core-hours) |
| Real-data demonstration | AtAl and the non-plant pair, every method; expectation categories fixed before running (decision 6) |
| Independent checks | Count test reimplemented outside R; GOseq from its own package; GOglm equal to `goglm()` (done) |
| Literature | The systematic novelty review (section 7), finished before claims are written |

**Budget,** from the measured per-run costs: about 180 s to simulate a genome, 30 s for every method except GOglm, and about 120 s per GOglm variant and family.

- **Estimator-label runs:** 2 development pairs × 3 divergences, plus 4 held-out pairs at their own divergence, give 10 pair-divergence settings. Each has 3 null cells × 300 runs and 4 planted cells × 150 runs, so 1,500 runs per setting and 15,000 runs in all. At 330 s per run, with GOglm continuous on InterPro only, that is **1,375 core-hours**. With continuous GOglm on GO as well, about 2,200.
- **Exact-label runs:** about 10,800 runs at about 30 s each, so about 90 core-hours.
- **Real data, checks and reruns:** a reserve of 20%.
- **Total: about 1,800 core-hours (lean) to 2,800 (GOglm on every family).** Dropping divergence scaling for SlSt saves about 230.

## 7. Novelty: what the systematic review must settle (first pass, 2026-12-04)

Found so far (targeted searches; a systematic, protocol-driven search is still to be done):

- **Threshold-free gene-set tests of selection exist:**
  - GSSA (Serra et al. 2011, PLoS Comput Biol) ranks genes by dN, dS and omega and tests gene sets.
  - Nielsen et al. 2005 (PLoS Biol) used Mann–Whitney tests over GO categories.
  - The 2DNS test (Daub et al. 2015, GBE) tests gene sets in the McDonald–Kreitman plane against size-matched null sets.
- **Category-level substitution counts summed** against an expected nonsynonymous proportion appear informally (with permutation calibration).
- **Not found:**
  - an evaluation of thresholded pairwise calls against estimator-noise nulls;
  - the call-based dS identifiability limit;
  - a demonstration that conditioning on total substitutions, rather than on estimated dS, resolves it, with its divergence limit;
  - a calibration of the published comparators (GOseq, GOglm) in this domain.

So the novelty claim cannot be "a count-based gene-set test". At most it is the diagnosis (H1, H2), the specific conditioning argument and its limits (H3, H4), and the calibrated comparison. The review must check each against GSSA, 2DNS, Nielsen et al. 2005 and their citing literature before any claim is written.

## 8. Decisions for the maintainer

1. Approve the refined hypotheses (section 4) and the figure structure (section 5).
2. The estimand for annotation density (H5): adjust count tests for length only, or also for annotation density?
3. The non-plant pair (proposal: *Drosophila melanogaster*–*D. simulans*, public, well annotated, moderate dS; or human–macaque).
4. The uncertainty-aware arm: redesign it (for example, an empirical-Bayes shrunken omega with a rank test) or drop it, reporting the pilot failure.
5. GOglm: run the bounded Wald-versus-LRT/Firth check (about 3 core-hours) and keep GOglm as a comparator only if its cause is understood; or report the pilot result as is.
6. The real-data expectation set for the demonstration, fixed in advance (for example, immune and reproduction categories reported as rapidly evolving in independent multi-species studies), and accepted as a sanity check, not validation.
7. The budget: lean (about 1,800 core-hours) or full GOglm (about 2,800). Both bounded checks first (about 10 core-hours), then the main study.

## 9. Limits of the pilot

- 12 runs per cell on one pair, so every rate has an interval of about ±25 points. A 1-in-12 rate is consistent with anything up to 35%.
- The pilot used the old dndsR v0.4.0 image and the enrichment study's library, not the v0.5.0 candidate. The methods here are study code, not dndsR functions.
- Nei–Gojobori counts come from the simulated pairs directly, without alignment error, while the calls use dndsR's Comeron estimator. Real data adds alignment, orthology and annotation errors.
- In planted cells, terms overlapping the planted genes are counted as "related", separately from false ones. The design counts them as null (FDP strict), and both are reported.
