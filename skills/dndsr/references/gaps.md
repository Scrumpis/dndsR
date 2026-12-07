# Known gaps

Current open issues are in `docs/validation/known-issues.md`. For an agent, the most important are:

- Real-genome validation covers plant genomes. Other genomes may behave differently.
- `covariate_enrichment` has been calibrated on 4 plant pairs from 2 families. Polyploids and other clades are untested, and `q0.95` exceeded 5% in one setting, so calibration is not established for it. A user can run the simulation on their own table: `docs/validation/enrichment-confounding.md`.
- Platforms: complete installations are tested on Linux amd64 only (Singularity, Apptainer, conda). The image is tested with `docker run` on Linux in CI, but the installer's Docker mode, Docker Desktop on macOS or Windows, and Apple-silicon emulation are untested. On macOS and Windows only the R package itself is checked (`R CMD check`, without DIAMOND, HyPhy or the other tools, whose tests skip).
- `dnds_state_contrast --level gene` is disabled.
- The McDonald-Kreitman test is disabled since v0.5.0 (maintainer decision, 2026-12-03): a comparison file with `snp_file` or `snp_side` values stops with a message. Known defects (a supplied CDS that differs from the genome, alignment record order, a stale FASTA index, MK tables kept after a rerun) can give wrong counts without a warning; they are being corrected by the MK maintainer for a later release. The implementation stays in the package, unreachable for users.
- `phylo_prepare` and `phylo_busted` are experimental, new in v0.5.0. They reproduce HyPhy run directly on synthetic examples; their false-positive rate and power were measured only in simulation, on one five-taxon tree with one foreground (`docs/validation/phylo-calibration-stage2b.md`), and not on real data. Only single-copy orthogroups are tested, and alignments are not filtered. HyPhy's result depends on its random seed: on one simulated gene, the likelihood ratio ranged 7.0 to 8.8 over 20 seeds. `docs/validation/phylo-busted-wrapper.md`.
