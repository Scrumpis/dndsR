# Enrichment correction: development phase (partial)

**Not complete; nothing is frozen or proposed.** [Design](../dev/enrichment-correction-study.md). Phase D applies its selection rule over four development pairs; only *A. thaliana*-*A. lyrata* has been run (3,600 exact-label and 650 estimator-label runs, 226 core-hours allocated). Phase D is exploratory by design. Tables: `data/enrichment_correction_devAtAl_{selection,q095}.tsv`; summary `tools/dev/validation/enrich-corr-summary.R`.

| Candidate | Worst complete-null rate of any false term, dN/dS > 1 | Median power relative to oracle | Worst null rate at q0.95 |
|---|---:|---:|---:|
| `fisher` (current behaviour) | 97% | 1.00 | 100% |
| `cmh_10x10` | 5% | 0.98 | 30% |
| `pb_floor` (current `covariate_enrichment`) | 3% | 0.73 | 11% |
| `pb_floor05` / `pb_floor20` | 3% / 3% | 0.74 / 0.68 | 11% / 8% |
| `pb_rich` | 4% | 0.70 | 7% |
| `pb_gam` | 4% | 0.53 | 12% |
| `goseq_both` | 3% | 0.68 | 12% |
| `pb_len` / `goseq_len` | 19% / 42% | 0.97 / 1.00 | 75% / 89% |
| `goglm` | 100% | 5.3 (meaningless: it calls far too much) | 100% |

- On this pair alone the rule would choose `cmh_10x10`. Its worst rate sits exactly on the 5% limit, and the other three pairs can change the choice.
- No candidate is eligible at q0.95 on this pair.

**Budget.** The design approves 300-600 core-hours in all. With 226 used here, the rest of phase D plus phase C projects to roughly 850-1,050 in total: an estimate from the per-run times (135 core-seconds exact, 483 estimator) and the design's run counts. The design's own projection for the other three development pairs (about 80 core-hours) does not fit its stated run counts. No further run is launched until the maintainer decides.
