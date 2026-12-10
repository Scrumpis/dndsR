# Release readiness

## v0.5.1 candidate: `dev` at `7f4f671` and its records commit

**Assessed 2026-12-06. Ready for the release pull request; not merged, published or tagged.** v0.5.1 replaces 0.5.0 as the first release of the 0.5 series (maintainer, option 1, `DECISIONS.md`): the analysis code of 0.5.0 (`R/`, `inst/`, `man/`, `NAMESPACE` identical to `4f64003`), version 0.5.1, corrected user documents, and the release procedure of `RELEASE.md` ("Publish, once authorized"). Release notes: [release-notes-0.5.1.md](release-notes-0.5.1.md); its digest and final-CI placeholders are filled by the digest pull request, and `release-check.sh` refuses them until then.

### Checklist

| Step | State |
|---|---|
| Version 0.5.1 in `DESCRIPTION`, skill, `CITATION.cff`; NEWS; release notes; clone commands `v0.5.1` | Done (`7f4f671`) |
| The nine documentation corrections; disabled and experimental notices kept; concept DOI in the skill | Done (`7f4f671`) |
| Image inputs an allow-list; installing from them gives the same package (331 objects, 250 help pages identical; no installed `README.md`; build times aside) | Done (`e97274a`); Slurm 22436504, 22436705 |
| `publish.yaml` before the tag; `release.yaml` on the tag; `release-check.sh`; tests | Done (`e97274a`); `test-release-check.sh` 20 of 20; on the v0.5.0 tag it reports exactly the stale digest and wording found in the audit |
| `check.sh --rcmd-check --regression`, in the published v0.5.0 image (the release's dependencies) | Pass, Slurm 22437137: 355 tests, 0 failed, 0 errors, 0 skipped; fixture regression byte-identical |
| Every distribution route from a clean `HOME` (TESTING.md, "Release validation") | Pass, Slurm 22437136, 22437714, 22437138: tutorial with Singularity and Apptainer; both phylogenetic tutorials with tools from the image; the image alone; R tutorials; source archive without Git; conda, including the phylogenetic and lineage examples; the packaged skill |
| GitHub CI on the release candidate | Pass on `9844a6c`: all five workflows (R-CMD-check on Ubuntu devel, release and oldrel-1, macOS and Windows; install, conda; regression fixture; container build-and-test, 355 tests, 0 failed; skill validate). `9a30e28` (publish stops on unexpected dependency differences, from an independent review) changes only `publish.yaml` and release documents; its CI runs on push |
| `dockerhub-release` environment allows deployments from `main` | Maintainer, GitHub settings (`GITHUB-SETUP.md`) |
| Release PR | Merged, PR #13, `61cbd1f`; all five workflows passed on `main` (one R-devel run hit the intermittent refusal now listed as a known issue, and passed on rerun) |
| Dry run; publish | Passed, runs 47755426917 and 47875582762: `scrumpis/dndsr:v0.5.1` = `sha256:4b504a265c2f31a94a79f9befa20199c52fc2c3205b8a367c1041c9d4da318d4`, revision `61cbd1f`, confirmed on Docker Hub |
| Digest PR with the image's results | Prepared on `dev` (`dbffc38` and the records commit). Published image validated on every route, Slurm 22502795, 22504811; `release-check.sh --require-image` passes at HEAD |
| Release check on `main`; tag; release; version DOI | Maintainer gates, in order (`RELEASE.md`) |
| Dependency manifest of the v0.5.1 image against v0.5.0's | CI's build of `9844a6c` (same inputs): only dndsR's version differs, no other difference. The dry run repeats it on the build that is published; a real publish stops on any unexpected difference |

### Distribution audit, for every release

Done from a clean environment, as a user who knows nothing of how the release was made: clone the tag and follow `README.md`; download the source archive; pull the image and use it alone; follow `INSTALL.md`'s conda route; unpack the skill tarball; read `tools/dndsr-install --help`. Each must reach the release's full functionality with the release's own image, and no document may describe the release process, an interim image, or a feature as unavailable when it is available. Genuine limitations, experimental labels and disabled-feature notices stay.

## v0.5.0 candidate: `dev` at `010ab1e` and its records commit

**Assessed 2026-11-20. Ready to merge once the two items under "Blocking" are done; the maintainer approved the scope, the push of `dev`, the clone references, and the agent test.** Not merged, tagged, or published. Release notes draft: [release-notes-0.5.0.md](release-notes-0.5.0.md).

### Checklist

| Step | State |
|---|---|
| Version 0.5.0 in `DESCRIPTION`, skill, `CITATION.cff`; NEWS | Done (`0d00046`) |
| `p_best_fits_adj`, independently tested; docs reconciled with the calibration | Done (`0d00046`) |
| Clone references `--branch v0.5.0` (RELEASE.md step 5) | Done (`1ea7faf`); they fail until the tag exists, as approved |
| Interim image documented as v0.4.0, without HyPhy and KaKs_Calculator | Done (`010ab1e`); the digest is replaced after publication (publish step 3) |
| Fixture kept, attributed, outside dndsR's license | Done (`1ea7faf`, `tools/dev/fixtures/atal/NOTICE.md`) |
| Second author's metadata | Kept provisionally, no ORCID (maintainer) |
| Local gate: `check.sh --rcmd-check --regression` | Pass before `0d00046` (236 tests, 0 failed, 4 skipped for HyPhy and KaKs_Calculator); `check.sh` with the tutorial at `010ab1e`'s tree: pass |
| Safeguards | 97 of 97 after the version bump |
| HyPhy tests and the recommended settings, with HyPhy | Pass (3 of 3; independent BH check) |
| New container checks (KaKs_Calculator through `--dnds-method YN`; `phylo_busted` with the recommended settings) | Pass against this tree on Slurm, with the tools from Bioconda |
| Agent test (`test-agent.sh claude`) | 7 of 7 at `010ab1e` |
| Whole-genome regression | Not needed: no pairwise code changed since the rerun of the gene-ID fix (`f529235`), and the fixture is byte-identical |
| **CI on the exact candidate**, including the container workflow with `DNDSR_FAIL_ON_SKIP=1` | **Passed at `45b1f93`** (2026-12-05; row below): `Package tests` notice `tests=355 failed=0 errors=0 skipped=0`, no `Skipped test` warning. To repeat on the final candidate: the commit that fills in the release notes, and any merge of `main` |
| MK `gaps.md` correction | **Pending the MK maintainer** (channel message 11) |
| Merge `dev` to `main`, tag, image, digests, GitHub release, Zenodo | Waiting for approval (`RELEASE.md`, "Publish, once authorized") |

### Blocking

1. CI green on the pushed candidate, with the container workflow showing that no test skipped in the freshly built image.
2. The MK maintainer's correction of the MK line in `skills/dndsr/references/gaps.md`; then rerun CI on that commit.

### Evidence

| Check | Run | Result |
|---|---|---|
| `check.sh --rcmd-check --regression`, Slurm, 8 CPUs, 48 GB, v0.4.0 image | This tree before commit | Tests 236, 0 failed, 0 errors, 4 skipped (HyPhy, KaKs_Calculator absent from the image); R CMD check ok; tutorial ok; skill ok; fixture regression byte-identical. Safeguards: 3 allowed pushes blocked, because the test clones the last commit (version 0.4.0.9000) and copies the working tree's skill (0.5.0). Rerun after committing the bump (`0d00046`, Slurm): 97 passed, 0 failed |
| BUSTED tests with HyPhy 2.5.103 (`test-phylo-busted.R`, the 3 tests the gate skips) | Slurm, this tree | 3 tests, 26 expectations, 0 failed, none skipped |
| Recommended settings on the example, with HyPhy (`--multiple-hits Double --extra-seeds 2,3`) | Slurm, this tree | 8 tested, 3 starts; `p_adj` and `p_best_fits_adj` equal an independent BH (6.7e-16) |
| CI at `3943ffc` (pushed) | GitHub | All five workflows pass, `regression` included; the container workflow's fixture step passes in the freshly built image |
| `R-CMD-check`: macOS, Windows, Ubuntu release, oldrel, devel | CI at `b65bf8b` | Pass. Windows failed at `3a62ad2` and `60339ce` on a test expectation (path separators); fixed in the test, `be1a7fa` |
| `install`, `skill`, `container` | CI at `b65bf8b` | Pass. `container` failed once at `3a62ad2`, in the documented-installer step, and passed at the next two commits with the same code; logs need a login, so the cause is unconfirmed |
| `R CMD check --as-cran` on the tarball, local development image (HyPhy, KaKs_Calculator) | Local at `3a62ad2` | 0 errors, 0 warnings, 2 notes (new submission; no pandoc) |
| `tools/dev/check.sh` | Local at `b65bf8b`; again after `fda5dbe` with `--rcmd-check` | At `b65bf8b`: tests 195, 0 failed; safeguards 1 failure (stale installed `pre-push` copy). After `fda5dbe`: tests 196, 0 failed; R CMD check `Status: OK`; tutorial OK; after `setup.sh`, safeguards 97 passed, 0 failed |
| v0.4.0 against `dev`, real genomes, data read-only, the same v0.4.0 image for both (`tools/dev/validation/`, results outside Git) | Public *A. thaliana*–*A. lyrata* pair and two unpublished pairs, at `b65bf8b` | Every CDS FASTA, CDS QC table, dN/dS table, and annotated table **byte-identical** to v0.4.0. Differences: the new `_dnds_reliability.tsv`; provenance records `dnds_method` and the development version; logs differ in times and process IDs. On the public pair, `compare-versions.R` with gffread 0.12.9: every CDS compared matches gffread (0 differ, 83 not comparable by name, as before); the same 22,149 pairs with the same partners; all 22,094 comparable dN/dS values identical. Details: [public-genome.md](../validation/public-genome.md#v040-against-dev) |
| v0.4.0 against `dev`, real genomes again, after PRs #9 and #10 (data read-only, same v0.4.0 image, the v0.4.0 outputs of the row above reused as the baseline; its provenance confirmed: run log and provenance say `957cfe1` and dndsR 0.4.0, inputs match their recorded SHA-256) | Public pair and two unpublished pairs, at `9a5c758` | Every CDS FASTA, CDS QC table, dN/dS table, and annotated table **byte-identical** to v0.4.0 on all three pairs (7 and 13 files). Differences: the reliability tables v0.4.0 does not write; provenance (version, method); logs (times, process IDs). Checksums of both sets are kept beside the results, outside Git. `compare-versions.R` against gffread was not rerun: the CDS are byte-identical to those it checked at `b65bf8b` |
| v0.4.0 against the gene-ID fix (tree snapshot `2b7385b`, identical in `R/`, `DESCRIPTION`, `NAMESPACE`, `man/`, and `tests/` to the commit that adds this row), whole genomes, same image and v0.4.0 baseline | Public pair and two unpublished pairs | Every CDS FASTA, dN/dS table, and annotated table byte-identical; the unpublished pairs' QC tables too. Public pair: `Alyrata_CDS_qc.tsv` differs only in the `transcript` column of 84 chloroplast genes whose RefSeq records lack `transcript_id`, now named by ID instead of a Bioconductor fallback (`B9N47_pgp001.tx53` to `B9N47_pgp001`). No `append_annotations` run reported missing IDs |
| **Image lock enforcement, negative test** (bounded; maintainer request 2026-12-04). Two Apptainer builds of `ff31298`'s steps, each with one lock deliberately altered and everything else unchanged | (1) `r-packages.tsv`: `data.table` 1.18.6.1 written as 1.18.6.0. (2) `conda-tools-linux-64.txt`: libgomp's MD5 replaced by zeros | **Both builds failed, as they must.** (1) At the R lock check, after installation: the diff shows the `data.table` line and the build stops with "R packages differ from tools/image-lock/r-packages.tsv". (2) At the conda step: `critical libmamba Found incorrect downloads. Aborting`. The unaltered locks built and reproduced both files exactly (rows above). Not tested: a changed DIAMOND or micromamba checksum (the same `sha256sum -c` pattern), and Docker builds (the CI container workflow builds with the lock check on its first run after the push) |
| **v0.5.0 candidate against v0.4.0, tier 3** (maintainer-approved 2026-12-03; data read-only; the v0.4.0 outputs of the rows above as baseline). Candidate: the tree of `b28e34d` (`R/` and `tests/` equal to `ff31298` except one test line), run (a) in the v0.4.0 image, to isolate code changes, and (b) in the pinned image (`ff31298` locks, Apptainer build `sha256:dd53d7e0`, Bioconductor 3.24), to isolate dependency changes. `dndsr-runtime/val-v040-vs-v050/` | Public *A. thaliana*–*A. lyrata* pair and two unpublished pairs; plus every downstream command on the bundled example (v0.4.0 image) | (a) and (b) identical to each other and to v0.4.0 in every CDS FASTA, dN/dS table and annotated table, on all three pairs (17 of 18 files byte-identical in each). **The one difference, intended:** `Alyrata_CDS_qc.tsv`, column `transcript` only, in 84 chloroplast genes (`B9N47_pgp001.tx53` to `B9N47_pgp001`): the gene-ID fix, as in the row above. **No unintended numerical change found.** Downstream example: all 39 shared data files identical; differences are provenance version fields, the longer enrichment calibration notice, no `.fai` written beside genomes (stale-index fix), and new records, reliability tables and header-only empty tables (D1-D7). Not covered: estimators other than Comeron, phylogenetic commands (container checks and tests only) |
| Real-genome fixture regression (`tools/dev/regression.sh`, new, [TESTING.md](TESTING.md)) | v0.4.0 image, `9a5c758` plus this session's change, and v0.4.0 itself | Baseline made with the current tree; v0.4.0 reproduces every output it writes (508 pairs, 0 values changed). Fixture pairs equal the full-genome run's for all 503 shared pairs: `tools/dev/fixtures/README.md` |
| Phylogenetic calibration, stages 2A and 2B | Simulation, `3603efc` | Reported: `docs/validation/phylo-calibration-stage2b.md`; guidance approved by the maintainer |
| **CI at `0ac87fb` (pushed 2026-12-04)** | GitHub | `R-CMD-check`, `regression`, `skill`, `install` pass. `container` **fails** in "Run the package tests in the image": `tests=350 expectations=1680 failed=0 errors=1 skipped=0`; the error is in `test-threads.R`, "one worker and several give identical files" (public annotations; the error text is in the login-only log). Every earlier `container` run on `dev` passed, the last at `69d5ab1`. Later steps (Apptainer, informative fixture regression, installer) did not run |
| **Diagnosis of that error: memory exhaustion tested and rejected** (maintainer request 2026-12-04). Full suite in the image, Slurm, 4 CPUs, peak memory of the whole job cgroup (`memory.current`, and anon + kernel from `memory.stat`) sampled every second, so every concurrent process counts. The container was made to see a 4-CPU machine like the GitHub runner, by binding a four-CPU `/sys/devices/system/cpu` and a four-processor `/proc/cpuinfo` (checked: `nproc`, R `detectCores()`, DIAMOND and HyPhy all report 4) | Slurm jobs 22330597–22330600, tree of `21fb6dc` (`R/` and `tests/` equal to `0ac87fb`) | (A) pinned image `ff31298`, 4 test workers, 48 GB: peak 8.79 GiB (anon+kernel 8.47), 350 tests, 0 failed, 0 errors, 0 skipped. (B) unpinned dev image of 2026-11-29, same: 8.49 GiB (8.05), 350/0/0/0. (D) pinned, 4 workers, **16 GB, as in CI**: 8.96 GiB (8.59), 350/0/0/0. (C) pinned, 2 workers, 16 GB: 9.05 GiB (8.72), 350/0/0/0, 22 min. **Pinning raised peak memory by about 0.3–0.4 GiB (4–5%), not materially, and the current CI setting does not reproduce the error under the runner's limits.** Earlier runs without the CPU emulation exceeded 16 and 48 GB in both images: the tools then saw the node's 40 CPUs (ten times the runner's threads), so those runs are not evidence about CI |
| Consequence | — | The proposed CI change (`DNDSR_TEST_CPUS=2`) passes with a 7 GB margin but does not address a demonstrated cause, so it was **not committed**. The error is unexplained: candidates are an intermittent failure (as at `3a62ad2`) or something specific to Docker on the runner that Apptainer does not share. Next: rerun the `container` workflow on `0ac87fb` (maintainer; needs a login), and, if approved, make `run-package-tests.R` print each error's message as a public annotation, so the cause can be read without a login |
| **Root cause of the `0ac87fb` error: a race between query and subject jobs** (maintainer, 2026-12-05: the failed log, retrieved by the maintainer through an authenticated connection, with a hypothesis from that review) | Log of run 47449930835, job 145448816252 | The error: `[term_enrichment] 1 of 2 jobs failed`; `example_AvB_dnds_annot.tsv is part of an output that is being written, or whose writing was interrupted (example_AvB_query_term_enrichment_record.json.pending)`. The subject job's input check (`.find_record()`) read the query job's pending marker, whose journal was not written yet, as moving every file in the folder. A second window of the same kind was found here: a sibling's record listed and then moved away before it is read was taken for a malformed record. Neither could let a wrong file through; both stopped valid runs |
| Deterministic reproduction | Pinned image, Slurm; original `R/utils_records.R` of `c3b1cd6` against the fix | A publication of another unit in the input's folder, killed after its marker and before its journal: the original refuses the valid input with the CI message; the fix accepts it. A sibling's record moved away during the check (mocked read order): the original stops with "malformed"; the fix accepts it. Continuous publication by a second process for 3 s while the input is checked: refused by the original, never by the fix |
| Correction (commit with this row) | `R/utils_records.R`: `.pending_touches()`, `.find_record()` | A pending publication blocks a reader only for files its journal lists or, before its journal exists (when nothing is moving), files its staging folder holds or its previous record lists; reads are ordered so this holds while it proceeds, and repeated if they span two publications. A record gone when read makes the folder be checked again, markers first. Unreadable or unsafe markers, a missing staging folder, or a journal with another token still refuse; recovery, locks, journal and the publish-time snapshot are unchanged. Affected commands: `term_enrichment`, `go_enrichment`, `ipr_enrichment`, `covariate_enrichment` with more than one thread, and any two commands publishing in one folder at once ([design, section 12](output-integrity-design.md)). No result changes |
| Validation of the correction | Pinned image, Slurm | New tests in `test-output-guarantees.R`, 4 cases: 50 tests, 0 failed (fixed); on the original code they fail as expected (3 errors, 1 failure), and the cases that must still refuse pass on both. `tools/dev/check.sh` (job 22344110, 8 CPUs): tests 354, 0 failed, 0 errors, 0 skipped; tutorial, safeguards, simulator, skill, imports, engines ok. `test-threads.R` 8 times under the 4-CPU emulation with 4 workers (job 22344111): 8 of 8 pass. Whole suite under the 4-CPU, 16 GB emulation with 4 workers, as in CI (job 22344108): peak 8.71 GiB (anon+kernel 8.29), 354 tests, **3 failed**, 0 errors, 0 skipped; all three are expectations of one codeml test, next row |
| **Intermittent failure in a codeml test** (made deterministic on 2026-12-05: rows below) | Slurm jobs 22352499, 22352676 | `test-output-guarantees.R`, "an orthogroup whose fit lost a start to an error is flagged": of two codeml starts, one is made to fail on purpose and the test needs the other (omega 0.4) to converge. codeml randomizes its starting values from a seed it takes from `/dev/urandom` (the clock only as a fallback), and that start stops at the iteration limit ("check convergence" in its `.mlc`) in **6 of 100** repeats with the fix and 1 of 10 with the original code (1 of 10 with the fix in the same job). dndsR behaves as designed: the unconverged start is excluded and, with no start left, the orthogroup is `failed` (`codeml_error`, since the two failures differ). It is a test-design flake of about 6% per run wherever codeml is present, including the `container` workflow; it is not related to the concurrency fix. At `21d5a9b` it was not changed: a change to the test needed the maintainer's approval, given on 2026-12-05 |
| **CI at `21d5a9b` (pushed 2026-12-05)** | GitHub, public API | `skill`, `install`, `regression` pass. `R-CMD-check`: Ubuntu (release, devel, oldrel-1) and Windows pass; **macOS (release) fails** with one test failure, in the new continuous-writer test ("inputs are accepted while another unit ... publishes over and over"): the other unit's record was reported as "malformed" beside the input (annotation of job 145610076404). `container`: the package tests in the image passed (step "Run the package tests in the image"); at the time of writing the Apptainer and installer steps were still running |
| Cause of the macOS failure: a third window of the same race | Code reading; deterministic test | `.read_record()` checked that a record existed, then opened it by name. Under the continuous writer, the other unit's record was moved away between the two (the open failed, read as malformed), and its successor was moved in before `.find_record()` asked whether it had vanished, so it was reported as malformed. It is the same class as the `0ac87fb` error (a valid run stopped, never a wrong file accepted). The macOS runner's speed made it visible; the Linux runs of the test had not hit it |
| Correction | `R/utils_records.R`: `.read_whole()`, `.read_record()`, `.find_record()` | Records are read through one open file: read whole (records are moved in whole by rename) or found absent, never mistaken for malformed. A record that reads as absent or malformed is read once more: absent or readable then means it was being replaced, and the folder is checked again, markers first; malformed again means malformed, and stops the run as before. Callers keep the contract (NULL if absent, an error if malformed) ([design, section 12](output-integrity-design.md)) |
| Validation of that correction | Pinned image, Slurm jobs 22356571, 22356634 | New deterministic test (a record moved away during its first read and back before the next): passes on the fix, fails on `21d5a9b` with the macOS message; the same test checks that a record that is really malformed still stops the run. The continuous-writer test 30 times on Linux: 30 of 30 pass. `test-output-guarantees.R`: 51 tests, 0 failed |
| **The codeml test made deterministic** (maintainer approval 2026-12-05, DECISIONS) | PAML 4.10.10 source (`codeml.c`, `tools.c`) | codeml cannot be seeded: `codeml.c` calls `SetSeed(-1, 0)`, which reads `/dev/urandom` (the clock only if that fails), and the initial kappa and omega are randomized (`0.1 + kappa*(0.8+0.4*rndu())`, `0.01 + omega*(0.9+0.2*rndu())`) even when branch lengths are given. Making it deterministic through the control file is therefore not possible, and changing dndsR's codeml settings would change production behaviour. The test now runs `phylo_branch_omega()` on the example's OG0001 with a stand-in codeml: the start from omega 0.1 exits 1, the other writes codeml 4.10.10's converged output for that orthogroup (`fixtures/codeml/model0.mlc`, already in the repository and used by other tests). Assertions kept, and added: the run is `tested`, its lnL and omega are the fixture's, `codeml_starts_failed:M0:1` and no non-convergence flag, the failure text names start 2 only, start 2's log is kept although `keep_runs = FALSE`, start 1 has its success marker and start 2 neither marker nor output. Real codeml stays covered by `test-phylo-lineage-engines.R` (dndsR against codeml run directly, including how non-converged starts are flagged). No retries; convergence criteria, production code and other tests unchanged |
| Evidence that the revised test detects wrong failure handling | Slurm jobs 22356497–22356502, copies of the tree with one change each | Each mutant of `R/phylo_branch_omega.R`, 3 runs each, fails the test in 3 of 3: (M1) failed starts not flagged; (M2) failure text not recorded; (M3) run folder removed despite a failed start; (M4) any failed start fails the orthogroup; (M5) exit status ignored. The unmutated tree passes the test **100 of 100** times |
| **Validation of the final tree** (the two commits that follow `21d5a9b`) | Pinned image, Slurm | Whole suite under the 4-CPU, 16 GB emulation with 4 workers, as in CI (job 22356635): **355 tests, 0 failed, 0 errors, 0 skipped**, peak 9.19 GiB (anon+kernel 8.66). `tools/dev/check.sh` (job 22356636): 355/0/0/0; tutorial, safeguards, simulator, skill, imports and engines ok. An intermediate run (job 22356503) installed the package before the read correction but read the tests after it, and its one error is the new test failing on the old code, as intended; it is superseded |
| Seeding wording corrected (maintainer authorization 2026-12-05, DECISIONS) | `git grep` for the old wording; validation in the commit's SESSION_LOG entry | `docs/phylo-methods.md`, NEWS, two test comments and the `reproducibility` text of `phylo_branch_omega`'s provenance said codeml was seeded "from the clock". They now say what the 4.10.10 source does: a seed from `/dev/urandom`, the clock only if that cannot be opened, no option to set it, and none recorded. The conclusion (codeml cannot be seeded; runs can differ) is unchanged. Text only: no number, convergence criterion or output structure changed |
| **CI at `45b1f93` (pushed 2026-12-05)** | GitHub, public API (runs 47574849104, -133, -164, -229, -119) | Every workflow passed: `R-CMD-check` on Ubuntu (release, devel, oldrel-1), **macOS** and Windows; `container` `build-and-test`, all 13 steps (Docker and Apptainer tests, both tutorials, package tests 355/0/0/0 with `skipped=0`, fixture regression, documented installer); `regression` (`fixture`); `install` (`conda`); `skill` (`validate`). Required checks R-CMD-check, validate, conda and build-and-test are all green. One annotation is GitHub's Node.js 20 deprecation notice for `setup-micromamba`, not a test result. `dev` and `main` have diverged (dev 199 ahead, 1 behind, the v0.4.0 merge commit `957cfe1`, whose tree is already in `dev`); no open pull request from `dev` to `main` was found by the public API |

### Not blocking

- MK: message 9's documentation of `--unique-pairs` with MK rows, and message 7's SNP-file pre-check (MK maintainer).
- The `mamba-org/setup-micromamba@v2` action runs on a deprecated Node.js version (CI warning only).

## v0.4.0 candidate

**Software `5983405`. All four workflows passed there.** Later commits change records only.

| Check | Run | Result |
|---|---|---|
| `R-CMD-check`: macOS, Windows, Ubuntu release, oldrel, devel | CI at `5983405` | Pass |
| `install`, `skill` | CI at `5983405` | Pass |
| `container`: `docker build --no-cache` and container checks | CI at `5983405` | Pass |
| `R CMD check` on the tarball, v0.3.0 image | Local at `5983405` | `Status: OK`, no warnings or notes |
| `tools/dev/check.sh`: 102 tests, 468 expectations, safeguards, skill, tutorial | Local at `5983405`, v0.3.0 image | Pass, 0 skipped |
| Tutorial with Apptainer | Local at `4e2161d`, same software but for notice wording | Pass |
| `tools/dev/test-agent.sh claude`, fresh agent | Local at `4e2161d` | 7 of 7 |
| Public-pair pipeline, `tools/dev/validation` | v0.3.0 image | Thread counts identical; differences from the older stack explained: `docs/validation/stack-comparison.md` |
| Independent reproduction of `covariate_enrichment` | 1,200 tables, 2 thresholds | 4,800 of 4,800 comparisons agree: `docs/validation/enrichment-confounding.md` |
| Real genomes, 9 comparisons, private | At `5983405` | All steps ran; CDS identical to gffread; thread counts and reruns byte-identical. Results are outside this repository |
| `tools/dev/test-public-tutorial.sb`, public genomes, clean HOME | Local at `5983405` | Pass, on the third try: UniProt's stream endpoint returned HTTP 500 for about four hours before that, which the first two tries stopped on |

**Scientific correctness:** no known material defect is open. Limits accepted and documented: `covariate_enrichment` is calibrated in simulation at `dNdS > 1` on 4 plant pairs, and is not validated for detecting real selection; `q0.95` exceeded 5% in one setting; `go_enrichment` and `term_enrichment` keep their defaults and warn; Comeron stays the default with its known bias; reciprocal best hits can mispair paralogs.

**Not tested:** Docker on a user's machine, beyond CI; macOS beyond CI.

**Maintainer steps:** `RELEASE.md`. Before merging, this commit's CI must pass.

## v0.3.0 candidate

**Candidate passed CI at `f2da1f1`, with software at `eed1096`.** Later commits change records and documentation only, and need their own green CI before the pull request. Final approval is still needed to merge, tag, and publish. Unpublished real-genome results stay outside Git.

**Corrected since `f84521f`, with maintainer approval.** Multiple-testing correction in `term_enrichment` and `ipr_enrichment`; `#` in GFF attributes; the `go_enrichment(include_definition = FALSE)` crash. **Defaults changed at `eed1096`, as the maintainer directed:** `ipr_enrichment` corrects across all entry types, and `go_enrichment` applies BH across all requested ontologies. See [enrichment calibration](../validation/enrichment.md).

**Accepted limitation.** Default `go_enrichment`, with no true association, has a false term in 1.0% and 0.8% of runs under `permute` and `rotate`, and in **9.5% (7.0–12.8) under `strata`**, above nominal. GO:0005576, extracellular region, is in 28 of those 38 runs; without it the rate is 3.0% (1.7–5.2). The cause is confounding with length and dS, not the correction. The maintainer accepted this as a documented limitation for v0.3.0: no terms removed, no thresholds changed, no further correction. BH does not guarantee nominal error control under all conditions, and significant terms remain exploratory.

**Other limitations.** Enrichment is corrected for multiple testing, not for gene length, dS, or annotation completeness. False discovery with real associations has not been measured. `term_enrichment` corrects each term type separately. No enrichment result has been compared with independent biological evidence.

## Blocking the release

Only the maintainer can do these. As read from the public API at `f2da1f1`:

1. **`protect_main`** still requires 1 approval, which an author cannot give, and only the `R-CMD-check` check. No `protect_tags` or `protect_dev` ruleset exists. See `GITHUB-SETUP.md`.
2. **Authorization** for the one "Update branch" merge of `main` into `dev`, which strict status checks require: `main` is 2 commits ahead.
3. **Docker Hub setup.** No `dockerhub-release` environment exists. Whether `DOCKERHUB_PUBLISH_ENABLED` is set cannot be read without a login. `scrumpis/dndsr:v0.3.0` does not exist yet, as the workflow requires.
4. **Final approval** to merge, tag, and publish.

## CI at `f2da1f1`

Run on push to `dev`; `main` unchanged at `bbd8384`.

| Workflow | Result |
|---|---|
| `R-CMD-check`: macOS, Windows, Ubuntu release, oldrel, devel, and the `R-CMD-check` rollup job | **Pass.** DIAMOND is absent there, so dN/dS tests skip |
| `install`: clean conda, CLI, and example | **Pass** |
| `skill` | **Pass** |
| `container`: real `docker build --no-cache` from a clean checkout | **Pass** |
| `container`: full container checks in the Docker image | **Pass** |
| `container`: R tutorial in the Docker image | **Pass** |
| `container`: package tests in the Docker image, which include the scientific regression tests with DIAMOND | **Pass** |
| `container`: Apptainer from conda, checks on the image | **Pass** |
| `container`: documented installer with Apptainer | **Pass** |

Step and job results are from the public API. Job logs need a login and were not read, so test counts in CI are not confirmed. There is no separate scientific-regression workflow. The null models and real-genome comparisons are not in CI: they ran locally, as recorded below. `container` failed on its build step at `5d53ced`, about 90 seconds in, and its logs were not read, so the cause is unknown. That build passed here with the same Dockerfile: `tools/Dockerfile` has no differences between those commits.

## Local evidence at `eed1096`, the final defaults

Later commits change only records. `R/`, `inst/`, `DESCRIPTION`, and `NAMESPACE` are unchanged.

| Check | Result |
|---|---|
| `tools/dev/check.sh`: safeguards, skill, tests, tutorial | Pass. 85 tests (the earlier 78 and 7 for these defaults), 382 expectations, 0 failed, 0 skipped |
| `R CMD check --no-manual`, published image | Status OK, no notes or warnings from the check. Tests: 377 passed, 0 failed, 5 warnings, below |
| Candidate image from the Dockerfile's steps, via Apptainer, `container-checks.sh` | All pass |
| Package tests in that image | 85 tests, 382 expectations, 0 failed, 0 skipped |
| R tutorial in that image | 4 blocks ran |
| Full CLI workflow on the public pair, against `1a363fb` | `AtAl_dnds.tsv`, annotated table, summary, ideogram SVGs, and CDS FASTA byte-identical |
| `--adjust-scope per_type`, on real data | Tables equal `1a363fb`'s on every shared column, with parent-child too. Null runs on shared seeds reproduce exactly |
| Null models and independent recalculation | [enrichment.md](../validation/enrichment.md) |
| Thread determinism on the real table | Annotated table and all `ipr_enrichment` and `go_enrichment` tables byte-identical at 1 and 8 threads |
| Fresh Claude agent at `eed1096`, `tools/dev/test-agent.sh claude` | 7 of 7 checks; its results pass an independent `verify_example`, 14 of 14 |

The five test warnings, each confirmed in `tests/testthat.Rout`. All come from conditions these tests create, and none affects a result:

| Test | Warning | Cause |
|---|---|---|
| `test-enrichment-analytic.R:53` | `release_notes.txt`: `Couldn't connect to server` | `download.file`. The test sets a refusing proxy on purpose, to show that `ipr_enrichment` works offline |
| `test-enrichment-analytic.R:53` | `entry.list`: `Couldn't connect to server` | The same, for the second download |
| `test-example-pipeline.R:158` | `path[1]="no_q.fasta": No such file or directory` | `normalizePath(qs)` in `.resolve_inputs`, in `calculate_dnds`, before the "not found" error the test expects |
| `test-example-pipeline.R:158` | `path[1]="no_s.fasta": No such file or directory` | The same, `normalizePath(ss)` |
| `test-statistics.R:125` | `pos_threshold (1) is < neutral_upper (1.1)...` | `dnds_state_contrast`'s own defaults overlap, so positive overrides neutral above 1, and it warns about this at its defaults. Behavior is documented; not changed |

## Local evidence at `1a363fb`

Superseded above where the same check appears. Evidence: [enrichment-1a363fb.md](../validation/enrichment-1a363fb.md).

| Check | Result |
|---|---|
| `tools/dev/check.sh` | Pass. 78 tests, 333 expectations, 0 failed, 0 skipped |
| `R CMD check --no-manual`, published image | Status OK. 328 passed, 0 failed, the same 5 warnings |
| Candidate image, package tests, R tutorial | All pass |
| Fresh Claude agent at `cf4e61a` | 7 of 7 checks; 14 of 14 |

## Local evidence at earlier code

These were not rerun after the correction, unless also listed above.

| Check | Result |
|---|---|
| `R CMD check --no-manual`, published image, `lme4` absent | Status OK |
| Package tests | 56 tests, 264 expectations, 0 failed, 0 skipped |
| Tutorial, clean `HOME`, Singularity | Pass |
| R tutorial, every block | Pass |
| Candidate image from the Dockerfile's steps, via Apptainer, `container-checks.sh` | All pass, on R 4.6.1 |
| Package tests in that image | 56 tests, 264 expectations, 0 failed, 0 skipped |
| Clean conda, CLI and R | Pass at `fedd59e` locally, and on GitHub at `b59cf23` |
| Rootless Apptainer tutorial | Pass at an earlier commit |
| Fresh Claude agent at `c1eda04` | Correct; results recheck 14 of 14 |
| Git safeguards | 88 of 88 |
| Public real-genome pair | `docs/validation/public-genome.md` |
| Regression coverage | `docs/validation/regression-coverage.md` |

## Not done or not tested

- macOS and Windows: `R CMD check` passes in CI, without DIAMOND, so dN/dS tests skip. Full analyses have not been run there.
- R from CRAN and Bioconductor failed on the tested HPC module, because of `rtracklayer` and OpenSSL. Conda is the recommended route.
- **Codex:** partial, and not rerun at the final commit. In its sandbox, Singularity could not start, so it ran the image under Bubblewrap.
- Docker Hub push: cannot be tested without publishing.
- Biological comparison of enrichment terms, and enrichment at other divergences: open. See `ROADMAP-1.0.md`.
- Open items: `docs/validation/known-issues.md`.
