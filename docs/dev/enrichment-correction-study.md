# Enrichment correction: development and independent validation (design)

Status: **approved by the maintainer 2026-11-23 (`DECISIONS.md`; budget 300-600 core-hours); this design is fixed before any run.** It implements [enrichment-correction-plan.md](enrichment-correction-plan.md). Development (phase D) is exploratory and uses only data already used in development. Confirmation (phase C) uses new public genome pairs and new seeds, never examined before its criteria are committed. No default changes from this study; any proposed default or interface change goes to the maintainer for review before it is merged into stable functionality.

## Questions

- **Q1. Correction.** Which specification of a length- and dS-adjusted enrichment test controls the complete-null probability of any false term and the mixed-null false discovery rate, for GO (hierarchical, overlapping terms), InterPro and custom gene-set families, at `dNdS > 1` and at quantile thresholds, with adequate power?
- **Q2. The adjustment itself.** Does adjusting for dS, which is part of the ratio, bias the test or remove genuine signal? How do model specifications (additive splines, interaction, annotation density, floor) behave under correlated predictors, missing or noisy covariates, extreme dS, and divergence?
- **Q3. `q0.95`.** Why did `covariate_enrichment` fail at `q0.95` (11.0%), and does any specification fix it? If not, the limitation stays documented.
- **Q4. Comparators.** How do GOseq (Wallenius approximation with a probability weighting function) and GOglm (per-term logistic regression with covariates), adapted to a dN/dS-based selection, compare?
- **Q5. Domain diagnostic.** Can a diagnostic computed from the input identify runs where the unadjusted tests are miscalibrated, with measured sensitivity and specificity? An unflagged run is never described as free of confounding.
- **Q6. Default.** Does the correction show calibration superior to the unadjusted tests with adequate power on independent data, so that making it recommended or default is justified?

## Candidates (phase D; all computed on the same labels in each run)

| Name | Model for P(positive) | Term test |
|---|---|---|
| `fisher` | none | hypergeometric (the current `term_enrichment`, `ipr_enrichment`, classic GO) |
| `go_default` | none | the real `go_enrichment()` default (`weight01`), every fifth run |
| `pb_floor` | logistic, `ns(log length, 3) + ns(log dS, 3)`, floor 0.1 × positive rate (current `covariate_enrichment`) | Poisson-binomial upper tail |
| `pb_floor05`, `pb_floor20` | the same with floors 0.05 and 0.2 | Poisson-binomial |
| `pb_gam` | `mgcv::gam` with `te(log length, log dS)` (nonlinear interaction, penalized), same floor | Poisson-binomial |
| `pb_rich` | `pb_floor` plus `ns(log number of terms, 2)` (annotation density) | Poisson-binomial |
| `pb_len` | `ns(log length, 3)` only (dS not adjusted; addresses Q2) | Poisson-binomial |
| `goseq_len`, `goseq_both` | GOseq 1.58.0 probability weighting function on length, and on the fitted `pb_floor` probability as its bias covariate | Wallenius (GOseq's default) |
| `goglm` | per term, logistic regression of the call on the term indicator plus `ns(log length, 3) + ns(log dS, 3)` | one-sided likelihood-ratio test of the term coefficient |
| `cmh_10x10` | none (strata of length and dS deciles) | exact stratified hypergeometric |
| `oracle` | the true P(positive) where the generator knows it | Poisson-binomial (benchmark for power and for Q2; not a candidate) |

GOseq and GOglm are comparators, adapted here: their RNA-seq validation (length bias of differential expression) is not assumed to transfer. GOseq runs from a separate conda environment (`envs/comparators`: bioconductor-goseq 1.58.0, r-biasedurn 2.0.12, R 4.4.3), not a dndsR dependency. GOglm is implemented here from its published description (Mi et al. 2012), as no maintained package exists.

## Generators with known truth

On each pair's real gene table (genes, lengths, observed dS, GO with ancestors, InterPro, and a custom family below). For every scenario the term-level truth is known: in nulls every term is null; in spiked scenarios a term is true if spiked, otherwise null (terms overlapping spiked genes beyond chance are reported separately, as before).

- **Exact labels** (`enrichment-direct-labels.R`, extended): N0 (constant probability); N1 at three strengths (the fitted length-dS dependence on the logit scale × 0.5, 1, 2); N1x (with a length × dS interaction); N1r (dependence on annotation density too); N1c (length and dS made more correlated by a rank-preserving transform, Q2).
- **Term-linked covariates (null for the scientific question):** chosen terms whose genes get a lower true dS (×0.5) and no omega change, so their call rate rises only through the estimator: a fair test must not call them (Q2).
- **Estimator labels** (`sim-genome.R`): `long`, `bylen`, and `bylen` at divergence ×0.5 and ×2 (dS scaled), with dndsR's real Comeron estimator, so labels carry the estimator's own dependence on length and dS, extreme dS included.
- **Planted enrichment:** spikes of 2%, 5% and 20% of genes in 5 terms (20-300 genes) to omega 3 (estimator labels) or to positive (exact labels); and **signal with dS**: spiked terms whose genes also have lower true dS (Q2: does adjustment remove genuine signal?). Power is compared with the oracle's.
- **Missing or noisy covariates (Q2):** the tests given length with 20% multiplicative noise, or dS from a different estimator (NG86 from the same alignments), against labels generated from the true ones.
- **Term families:** GO (all three ontologies, ancestors propagated: hierarchical and overlapping), InterPro, and a **custom family**: 500 random gene sets (sizes 5-500, so sparse terms are included) plus 100 overlapping sets, each the union of 2 or 3 InterPro entries' gene sets (amended before any run: InterPro clan data are not part of the inputs, and unions give the intended overlap and nesting with the InterPro family).
- **Thresholds:** `dNdS > 1`, `q0.9`, `q0.95`.

## Phase D: development (exploratory)

**Data:** the development pairs already used: *A. thaliana* against *A. lyrata*, *Capsella rubella*, *Brassica rapa* (Brassicaceae), and the Solanaceae pair (`SlSt`). The AtAl table is the recorded one (`56321306d1b52a23`). The AtCr, AtBr and SlSt tables are no longer on scratch; they are rebuilt with the current dndsR pipeline from the public inputs whose hashes `enrichment-confounding.md` records (inputs checked against those hashes), and the rebuilt tables are checked against the recorded summaries (number of pairs, median dS, genes above 1); any difference is reported. They remain development data. Seeds 980,000 and up (new, but on development pairs). Runs: 200 per complete-null cell and threshold, 100 per mixed cell, at AtAl and AtBr for every scenario; AtCr and SlSt for the main nulls.

**Selection rule (fixed now, before any phase D run).** Eligible: a candidate whose complete-null share of runs with any false term is at most 5% (point estimate) in every phase D null cell, at `dNdS > 1`; among those, the one with the highest median power relative to the oracle in the planted cells; ties within 2 points go to the simpler model (`pb_floor` simplest, then `pb_len`, `pb_rich`, the floors, `pb_gam`, `goglm`, `goseq_*`). Separately, the same rule applied at `q0.95` tells whether any candidate is eligible there (Q3). The chosen specification is then frozen for phase C.

**Q2 answered in phase D, reported as exploratory:** bias of the adjusted test (complete-null and term-linked-covariate nulls), loss of genuine signal (power against the oracle in the signal-with-dS cells, and against `pb_len`), stability (correlated predictors, noisy covariates, divergence). If adjusting for dS removes genuine signal beyond what the oracle loses, that is reported as a limitation of the method, with the cells where it occurs.

## Implementation (between phases; reviewed before merge into stable)

One shared internal implementation (the frozen specification) used by `covariate_enrichment`, and by `go_enrichment`, `term_enrichment` and `ipr_enrichment` through a new argument `adjust = c("none", "length_ds")`, default `"none"`. With `"length_ds"`, each command's own term family and universe are kept (for `go_enrichment`, adjustment applies to the classic all-ancestor test; topGO's elimination algorithms cannot use a covariate model, and the output says so), and the result gains `expected`, `p_value_adjusted` and `p_adj_adjusted` beside the unchanged unadjusted columns. The unadjusted output stays byte-identical. Tests: an independent reimplementation (Python, `covariate-refit.py` extended to the frozen specification: refits the splines and recomputes the tails) on a public table; hand-computable cases for the Poisson-binomial tail; the unadjusted columns' byte identity.

## Phase C: confirmation (criteria fixed now)

**Data (new, never examined):** three public plant pairs outside Brassicaceae and Solanaceae, chosen before the annotation-coverage gate below:

| Pair | Lineage | Notes | Fallback if the gate fails |
|---|---|---|---|
| *Glycine max* (GCF_000004515.6) - *Phaseolus vulgaris* (GCF_051622355.1) | Fabaceae, **polyploid** (soybean's recent whole-genome duplication) | orthology control below | *Vigna radiata* (GCF_000741045.1) for *Phaseolus* |
| *Sorghum bicolor* (GCF_000003195.3) - *Setaria italica* (GCF_000263155.2) | Poaceae (monocots) | | *Brachypodium distachyon* (GCF_000005505.3) for *Setaria* |
| *Prunus persica* (GCF_000346465.2) - *Malus domestica* (GCF_042453785.1) | Rosaceae, higher divergence | extreme dS | *Medicago truncatula*-*Glycine max* |

**Annotation, uniform across pairs:** GO and InterPro for the query species from its UniProt reference proteome (GO cross-references, including electronic annotations, and InterPro), mapped to RefSeq gene IDs through UniProt's RefSeq cross-references; GO ancestors from GO.db. **Gate (fixed):** at least 60% of the query's genes in the dN/dS table carry a GO term and 60% an InterPro entry after mapping, else the fallback. Mapping rates and annotation density are reported.

**Orthology control for the polyploid:** dndsR's reciprocal best hits as users run them, plus OrthoFinder on both proteomes; the primary analysis uses all RBH pairs, and a sensitivity analysis restricts to pairs whose orthogroup has the expected 1:2 (*Phaseolus*:*Glycine*) structure with the RBH partner in it. Results for both are reported.

**Scenarios:** all phase D generators with new seeds (990,000 and up): 300 runs per complete-null cell (Wilson interval about ±2.5 points at 5%), 150 per mixed and planted cell.

**Criteria for the frozen adjusted test, at `dNdS > 1`, per pair:**

- **C1 complete nulls:** share of runs with any false term at most 5% with the upper Wilson bound at most 7.5%, in every complete-null cell (N0, N1 at three strengths, N1x, N1r, N1c, term-linked covariates, `long`, `bylen` at three divergences), for GO, InterPro and the custom family separately.
- **C2 mixed nulls:** mean false-discovery proportion at most 5% (upper bootstrap bound reported) in every planted cell.
- **C3 power:** reported against the oracle and against Fisher; in N0 (where Fisher is valid), power non-inferior to Fisher's (loss under 5 points, interval lower bound above −10).
- **At `q0.95` and `q0.9`:** the same C1-C2, reported; the adjusted test is described as validated at a quantile threshold only if it meets them on every pair.

**The adjusted test is confirmed** if C1-C3 hold on all three pairs (the polyploid on its primary analysis, the sensitivity analysis reported). **Default rule (Q6):** if confirmed, and the unadjusted test fails C1 in at least one cell of at least one pair, the report recommends making `adjust = "length_ds"` the default of the three commands, for the maintainer's review; it is not made the default in this study.

**Domain diagnostic (Q5), validated on phase C runs:** the likelihood-ratio test of whether the call depends on `ns(log length, 3) + ns(log dS, 3)`, at α = 0.05, computed on every run. *Positive condition:* the unadjusted test's family-wise rate in that cell exceeds 5% (lower Wilson bound above 5%). Reported: sensitivity (share of runs in positive cells that are flagged) and specificity (share of runs in negative cells not flagged), and the unadjusted test's false-term rate among unflagged runs. **Criterion:** among unflagged runs in every cell, the unadjusted test's rate at most 5% (upper bound at most 7.5%). If it fails, the diagnostic is reported as unreliable, and the unadjusted tests carry a warning, not a pass/fail flag. Whatever the result, the output never says an unflagged run is free of confounding.

**Independent implementation checks:** the frozen specification against the Python reimplementation on one full phase C table (all terms, both thresholds; agreement within 1e-8 in fitted probabilities and 1e-10 relative in tails), and GOseq's own implementation as an external comparator.

## Empirical examples

On the phase C pairs' real labels, the adjusted and unadjusted term lists are reported side by side as examples. They are not calibration evidence.

## Cost

Exact-label runs: about 80 core-seconds each for the current candidates, plus GOglm (one fit per term) and GOseq; estimator-label runs add the codon simulation and estimator. Measured on a pilot of 20 runs per generator on AtAl before the main runs, and recorded here. Projection before measuring: phase D about 150-250 core-hours, phase C about 250-350, within the approved 300-600. Intel nodes only for consistency.

## Records

Every run records the seed, generator, pair, commit, image digest, comparator environment, and the full term table; summaries per cell with intervals go to `docs/validation/data/`. Development and confirmatory results are reported separately: `docs/validation/enrichment-correction-development.md` and `enrichment-correction-confirmation.md`.

## Setup record (before any phase D or phase C result)

- Comparators: `envs/comparators` (micromamba; bioconductor-goseq 1.58.0, r-biasedurn 2.0.12, R 4.4.3) plus geneLenDataBase 1.42.0 installed from Bioconductor 3.20's tarball (SHA-256 `f731cfa1ff83a38d`), because the conda data package left it uninstalled. GOseq runs with dndsR's library paths cleared.
- GOglm is computed as the logistic score test of the term indicator given the covariates (null model fitted once per universe; asymptotically equivalent to the per-term likelihood-ratio test, and tractable for thousands of terms).
- Inputs downloaded by `enrich-corr-download.sb` (`enrich-corr-genomes.tsv`), hashes in the run folder's `sha256.tsv`. Development genomes match the hashes recorded in `enrichment-confounding.md` (*C. rubella*, *B. rapa*, tomato, potato; the potato GFF after removing its plastid sequence, NC_008096.2, as the recorded "nuclear GFF").
- `sim-genome.R` gained `tlds`, `spikeds_F_W` and a divergence factor; existing scenarios regenerate byte for byte (`bylen` on 300 genes and `spike_0.2_3` on 3,000 genes, seed 4242, old against new).
- Exact-label quantile counterparts: with binary labels a quantile threshold cannot be applied, so the exact-label generator sets the positive share directly (observed, 5%, 10%) as the counterpart of `dNdS > 1`, `q0.95` and `q0.9`; estimator-label runs apply the real thresholds.
- *G. max* GFF3 (2026-11-28, before any phase C result; no pair table read): the first pair build (array 21646340) failed for GmPv, GmVr and MtGm because RefSeq's *G. max* annotation has a gene with ID `gene-RNA polymerase II` (spaces), which `extract_cds`'s sequence-name check refuses as designed. `enrich-corr-pairs.sb` now replaces spaces in `ID` and `Parent` values with underscores (2 lines in *G. max*, no collision with an existing ID); for every other genome in the study the filtered GFF is byte-identical to before (checked by SHA-256), so the six pairs already built stand. The three pairs are rebuilt with the fixed runner.
- Cost pilot (development seeds 995,000+, AtAl, 17 blocks): about 120 core-seconds per exact-label run (all candidates including GOseq and GOglm) and 490 per estimator-label run (simulation plus three thresholds). Phase D on AtAl as launched: 4,250 runs, about 208 core-hours; with the three other development pairs, phase D projects to about 290 core-hours, above the design's 150-250 projection; with phase C, the study projects to the top of the approved 300-600. Recorded before any result.


## Run record and deviation (2026-11-28, before any run on AtCr, AtBr or SlSt; no phase C result exists)

- **Deviation found:** phase D on AtAl was launched at **half** the designed counts: 100 runs per complete-null cell and 50 per mixed or planted cell, against 200 and 100 above. The projections recorded at setup, and the later estimate of 850-1,050 core-hours, rested on those halved counts.
- **Cost at designed counts** (measured per-run times on AtAl, 135 core-seconds exact and 483 estimator; other pairs may differ): phase D about 1,400 core-hours including the 226 spent, phase C about 2,000 more. The maintainer approved about 1,050 in total with the design preserved (2026-11-28); the two do not both fit. **The maintainer is to decide; no count is changed.**
- **Launched now** (about 433 core-hours, about 660 with those spent), a strict subset of the designed runs: every complete-null cell at AtBr, and the main nulls (exact N0, N1 at three strengths, N1x, N1r, N1c; estimator long and bylen) at AtCr and SlSt, each at 100 runs, with the same seeds as AtAl's corresponding cell. The remaining runs to 200, and all mixed and planted cells, wait for the decision. The selection rule is not applied until the designed runs exist or the design is changed by decision before their results are read.
- "Main nulls" is not defined above; it is read as the list just given, recorded before any AtCr or SlSt run.
- Custom gene sets for the three pairs use seed 20261123, which regenerates the AtAl set byte for byte. Rebuilt tables match the recorded summaries (AtCr median dS 0.27 and 17 genes above 1; AtBr 0.44 and 3; SlSt 0.09 and 96), except that SlSt has 19,816 genes against 19,811 recorded.

## Deviation (2026-11-28, before any phase C result): gene names in the *G. max* pairs

The second build of GmPv, GmVr and MtGm failed: `orthologr` misreads gene names that look like numbers or dates (`1-3-1A`, `100801599`). GmPv and GmVr stopped with a join error; MtGm **completed with every `subject_id` NA** and failed only at annotation. This is a dndsR defect in released versions (now guarded in development code; NEWS). For this study `enrich-corr-pairs.sb` gives such names the prefix `dsrX_` in both CDS files for `calculate_dnds`, removes it from the table before annotation, and requires every ID to be a CDS name. Pairs without such names are unaffected, and the six pairs already built were checked: every `query_id` and `subject_id` matches its CDS. Phase C therefore uses the CLI as users run it except for this renaming.

## Accounting, verified independently (2026-11-28; Codex, `dndsr-runtime/codex_acct/report.md`). No further launch until the maintainer decides

Table: `docs/validation/data/enrichment_correction_accounting.tsv`; script `tools/dev/validation/enrich-corr-accounting.py` (its two readings omit the polyploid sensitivity analysis and are superseded by the table).

**Size** (one reading of a text that does not enumerate every planted cell): phase D 29,400 runs, primary phase C 43,650, polyploid sensitivity 14,550; about 1,515 + 1,919 + 779 = **4,213 core-hours** before the items below. Planning range 2,800-7,100 (other genomes, especially *G. max*, are unmeasured or have one timing run). Not counted: OrthoFinder, the `go_default` comparator (about 23,000 extra GO analyses), the missing generators, implementation checks, summaries, retries. The approval is about 3,400.

**Defects that must be fixed before any selection or confirmation:**
1. `enrich-corr-methods.R` writes no rows for a universe with no positive gene, and accepts a failed GOseq call; `enrich-corr-run.sb` and the accounting count such files as complete; `enrich-corr-summary.R` takes its denominators from the rows present, so all-negative draws vanish and false-term rates are inflated. At AtBr 32 of 269 files checked were incomplete. AtAl's 4,250 are complete. Labels are saved, so affected runs can be recomputed.
2. `enrich-corr-summary.R` merges power with the oracle by cell without the pair (wrong with more than one pair), does not require every expected cell, and implements no phase C criterion or diagnostic evaluation.
3. Not implemented: `go_default`; the NG86-dS and length-only noise generators; missing covariates; an estimator oracle. Not launched: `spike_0.02`, `spikeds_0.02`, `spikeds_0.2` (estimator) and the planted exact cells at 0.10. Full term tables are not kept (only significant terms, rounded).
4. *P. persica*-*M. domestica* has no gene above dN/dS 1: its observed-rate exact cells cannot be generated. It passes the annotation gate, the only fallback rule.
5. Seeds: phase D used 980,000-1,032,049, so "990,000 and up" for phase C overlaps it; pilot seeds 995,000-996,003 were reused by D cells; D pairs share seeds (as recorded).
6. Mapping for some annotations is by protein sequence, not only the RefSeq cross-reference the design names.

**Decisions needed before phase C:** the budget; the polyploid sensitivity's replication; PpMd (keep with cells not evaluable, or replace); a phase C seed range; which unimplemented items are built or formally dropped.

## Reconciliation of the whole design (2026-11-29, ceiling 4,800 core-hours). Nothing launched

Approved by the maintainer 2026-11-29: ceiling 4,800, full polyploid sensitivity and the original design kept, *Prunus*-*Malus* retained with non-evaluable cells reported, launch only if the reconciled design fits and passes independent review.

**Source:** `tools/dev/validation/enrich-corr-design.py` enumerates every cell (`docs/validation/data/enrichment_correction_design_cells.tsv`, `..._cost.tsv`) and writes the launch blocks. It replaces the earlier accounting's two readings.

**Amendments, prospective (no selection or confirmation result has been read):**
- Added generators: `LENNOISE` (length noise only), `ng86_bylen` (the tests see NG86 dS). Added cells: planted exact at 0.10; estimator `spike_0.02_3`, `spikeds_0.02_3`, `spikeds_0.2_3`.
- Every result has a status per method and family; full term tables are kept; a summary stops on any missing or incomplete run.
- `go_default`: every run whose seed is a multiple of five, on the saved labels.
- Phase C seeds: 2,000,000 + 1,000 x cell position; the polyploid sensitivity uses the same seeds as its primary.
- Label and gene-set files are read without quote processing (tomato gene names contain apostrophes).
- **Evaluability rule** (`enrich-corr-preflight.R`, from the generator alone): an exact-label cell is evaluable if the generator runs, its target rate is above 0, and, where the scenario is meant to carry confounding, the true probability is not constant.

**Defect found: the exact generator needs observed positives.** It fits the length and dS dependence to the genes above dN/dS 1.
- *A. thaliana*-*B. rapa* (3 such genes): 45 of 57 exact cells are not evaluable. In the launched runs the 0.05 and 0.10 confounded cells all failed (1,600 runs, logged only in Slurm output), and the completed observed-rate confounded cells have **constant** probability, so they are not the nulls their names say. They are excluded, not deleted.
- *P. persica*-*M. domestica* (0): 45 of 57 not evaluable.
- The other built pairs: 0 (SbBd 1). GmPv: not yet built.

**What *P. persica*-*M. domestica* can and cannot support.** One development draw of its estimator scenarios `long` and `bylen` had 2 and 3 genes above 1. Null cells at dN/dS > 1 there would pass almost whatever the method. It can inform the `q0.9` and `q0.95` results and the unconfounded exact cells at 0.05 and 0.10; it **cannot** support criterion C1 or C3 at dN/dS > 1. The design's "confirmed on all three pairs" can therefore be met at most on two pairs at that threshold. *B. rapa* is similar in phase D.

**Budget.** Spent about 500 core-hours. Remaining: phase D about 1,160; phase C about 3,350 (methods 3,170, `go_default` 180); OrthoFinder, checks, summaries and about 5% retries about 350. **Total about 5,350, above the 4,800 ceiling.** GmPv and its restricted table are unmeasured (assumed 25,000 gene pairs, times scaled from AtAl) and are about two thirds of phase C. Phase D completion alone would bring the total to about 1,700.

## Proposed amended design (2026-11-29; written before any enrichment performance result has been read; needs the maintainer's decision before phase C)

**The original confirmation design is infeasible.** It needs three new pairs on which criteria C1-C3 can be judged at dN/dS > 1. Genes above 1 in the built tables: *A. thaliana*-*lyrata* 206 and tomato-potato 96 (development); *A. thaliana*-*Capsella* 17, *Sorghum*-*Setaria* 14, *A. thaliana*-*B. rapa* 3, *Sorghum*-*Brachypodium* 3, *Prunus*-*Malus* 0. With so few, the exact generator's five-parameter fit is impossible or unstable, and in simulated estimator runs a handful of positives means almost nothing can be called, so any method passes. The registered criterion ("confirmed on all three pairs") stays as written; it has **not** been met, and a reduced study must not be reported as meeting it.

**What is estimated.** For the procedure a user runs (genes *called* dN/dS > 1 from a pairwise estimate, tested for term enrichment): the probability of any false term under a complete null, the false-discovery proportion under mixed truth, and power, **under stated generators**. A "positive" is a call, not evidence of positive selection. In the null generators omega is drawn without regard to terms, and most calls above 1 arise from estimation noise in short or low-dS genes, which is the confounding under study. "True" terms exist only because the simulation planted them. Nothing here says anything about selection in real genomes.

**Pair eligibility (decided from the pair table alone):**
1. RefSeq genome and annotation for both species, and a UniProt reference proteome for the query;
2. annotation gate: at least 60% of query genes in the table with a GO term and 60% with an InterPro entry;
3. at least **50 genes with 1 < dN/dS < 10 and dS > 0** (about ten per parameter of the exact generator's fit);
4. for confirmation, a query family not used in development (not Brassicaceae or Solanaceae).

**Candidate order, fixed before any is built** (query first). Within a family the first eligible pair is taken; families are filled in this order until three qualify:

| Order | Family | Pairs, in order |
|---|---|---|
| 1 | Rosaceae | *Prunus persica*-*P. dulcis* (GCF_902201215.1); *P. persica*-*P. mume* (GCF_029339155.1) |
| 2 | Fabaceae | *Glycine max*-*G. soja* (GCF_004193775.1); *G. max*-*Phaseolus vulgaris* |
| 3 | Poaceae | *Oryza sativa* japonica (GCF_034140825.1, UP000059680)-*O. glaberrima* (GCF_000147395.1); *Setaria italica* (UP000004995)-*S. viridis* (GCF_005286985.2) |
| 4 | Salicaceae | *Populus trichocarpa* (GCF_000002775.5, UP000006729)-*P. euphratica* (GCF_000495115.2) |
| 5 | Malvaceae | *Gossypium raimondii* (GCF_025698545.1, UP000032304)-*G. arboreum* (GCF_025698485.1) |
| 6 | Cucurbitaceae | *Cucumis sativus* (GCF_000004075.3, UP000029981)-*C. melo* (GCF_025177605.1) |

Shallow pairs have many genes with small or zero dS; each pair's share with dS < 0.05 and with dS = 0 is reported, and results are claimed only for the range of divergence actually covered.

**Other proposed changes:**
- **Informative cells.** A cell counts toward C1-C3 only if its runs average at least 20 positives (measured from labels, before method results). Others are run and reported as non-informative.
- **Exact generator** must have a converged fit.
- **Development:** selection uses *A. thaliana*-*lyrata* and tomato-potato for criteria at dN/dS > 1; the *Capsella* and *B. rapa* results are supplementary.
- ***Prunus persica*-*Malus*** is retained for quantile thresholds and estimator cells, outside the confirmation count.
- **If fewer than three pairs qualify**, confirmation under the original criterion is reported as infeasible; a two-pair or one-pair study is labelled as reduced evidence.
