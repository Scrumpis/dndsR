# Alignment confirmation: MAFFT against PRANK codon mode (results)

Run to the [design](../dev/alignment-confirmation.md), whose criteria and amendments were fixed before the confirmatory results were read. Simulated data, held out from the pilot; homologous indels; aBSREL. Tables: `data/alignment_confirmation_{accuracy,size,power,fdr,diff,cost,repro,criteria}.tsv`; summary `tools/dev/validation/aln-confirm-summary.R`. Checked independently (Codex, 2026-11-28): the gate outcomes reproduce. No default or interface changed.

| Criterion | Outcome |
|---|---|
| 1. Branch Type I error lower than MAFFT, upper bound at most 7.5% | **pass** on all three null units (for example C-N8 3.5% against 6.5%; true alignment 2.1%) |
| 2. Gene Type I error lower, not anticonservative | **fail** on C-N8h: lower than MAFFT (9.3% against 23.3%) but lower bound 5.2%; C-N8 and C-N16 do not cross the registered failure threshold, which is not proof of nominal error |
| 3. False discoveries in mixtures | **fail**: C-M8 gene `p_adj` 12.2% (5.3-20.0); C-M16 pooled `p_bh_lineage` 13.8% (6.1-23.4). Both far below MAFFT's 52% and 67% |
| 4. Power not inferior | **pass** on the registered endpoint (foreground `p_raw` when every gene is selected, which is saturated) |
| 5. Completeness and reproducibility | **pass** (all genes valid; 20 of 20 reruns identical per unit and aligner) |
| 6. Cost (reported, not decisive) | fail: PRANK 1.16-1.44 times aBSREL per gene on 16 taxa |

**Outcome under the preregistered rule:** criteria 2 and 3 are not met, so a PRANK mode is **not proposed**. PRANK reduced false positives substantially and showed no loss on the saturated foreground endpoint, but gene `p_adj` power in the mixtures was lower than MAFFT's by 10.6 points (C-M8) and 18.9 points (C-M16) (post hoc; MAFFT's figure may itself be raised by artefacts). It failed the false-discovery gate for C-M8 gene calls and C-M16 pooled lineage calls; the other two entries are inconclusive. The default stays MAFFT; supplied codon alignments stay supported, and an in-frame alignment is not evidence of correct homology.

**Planned reporting still outstanding:** per-lineage mixture false-discovery proportions, mixture power differences with intervals, the practical-utility assessment (genome-scale cost and errors removed per compute) and the seed-sensitivity diagnostic. None of these can reverse the gate outcome.
