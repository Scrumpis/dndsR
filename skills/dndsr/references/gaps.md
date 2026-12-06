# Known gaps

Current open issues are in `docs/validation/known-issues.md`. For an agent, the most important are:

- Real-genome validation covers plant genomes. Other genomes may behave differently.
- `covariate_enrichment` has been calibrated on 4 plant pairs from 2 families. Polyploids and other clades are untested, and `q0.95` exceeded 5% in one setting, so calibration is not established for it. A user can run the simulation on their own table: `docs/validation/enrichment-confounding.md`.
- Docker and macOS are untested.
- A release's image is built after its tag, so a tag's documents name the previous digest. The v0.5.0 tag's documents name v0.4.0's image, which runs every pairwise command but has neither HyPhy nor KaKs_Calculator, and dndsr-install puts the clone's code ahead of the copy in that image. `dev` and `main` name v0.5.0's image, which has both.
- `dnds_state_contrast --level gene` is disabled.
- The McDonald-Kreitman test is disabled in v0.5.0 (maintainer decision, 2026-12-03): a comparison file with `snp_file` or `snp_side` values stops with a message. Known defects (a supplied CDS that differs from the genome, alignment record order, a stale FASTA index, MK tables kept after a rerun) can give wrong counts without a warning; they are being corrected by the MK maintainer for a later release. The implementation stays in the package, unreachable for users.
- `phylo_prepare` and `phylo_busted` are experimental, new in v0.5.0; published images up to v0.4.0 do not include HyPhy; the v0.5.0 image does. They reproduce HyPhy run directly on synthetic examples; their false-positive rate and power were measured only in simulation, on one five-taxon tree with one foreground (`docs/validation/phylo-calibration-stage2b.md`), and not on real data. Only single-copy orthogroups are tested, and alignments are not filtered. HyPhy's result depends on its random seed: on one simulated gene, the likelihood ratio ranged 7.0 to 8.8 over 20 seeds. `docs/validation/phylo-busted-wrapper.md`.
