# Proposal: pinning dependencies and reproducing container builds

Status: **implemented for v0.5.0** (maintainer decision, 2026-12-03): dated CRAN and Bioconductor snapshots, an explicit conda lock, binary checksums, and a build-time check against `tools/image-lock/`; see `docs/dev/RELEASE.md`, "Image dependencies". `dev` builds use the same locks. No renv. The text below is the proposal as written (2026-11-29).

## The problem, as observed

`tools/Dockerfile` pins the base image (`rocker/r2u@sha256:...`), the three GitHub packages (commit and SHA-256), and the command-line engines (by version). It does not pin CRAN or Bioconductor packages: `install.packages()` takes what r2u's apt repository serves on build day, and `BiocManager::install()` takes the current Bioconductor release for that R.

So the same Dockerfile gives different images on different days. Rebuilding on 2026-11-29 from the consolidated `dev` moved Bioconductor from 3.23 to 3.24. For example, Biostrings went from 2.80.2 to 2.82.0 and GenomicFeatures from 1.64 to 1.66. About 40 R packages differed, while the tools and orthologr did not. In this case the outputs were unchanged: 268 tests passed with 0 skipped, and the fixture regression was byte-identical. The next drift may not be harmless.

`tools/environment.yml` (conda) has the same property: R 4.5 and the engines are pinned, the R and Bioconductor packages float.

What is already reproducible: **a published image, by its digest.** Users who run `dndsr@sha256:...` get the exact software that was validated. The gap is **rebuilding** that software. This matters for patching a release, for auditing, and for anyone who cannot pull the image.

## Goals, in order

1. A release can be rebuilt later to the same package versions, or the differences are listed automatically.
2. Day-to-day development keeps getting current packages, so CRAN and Bioconductor breakage is found early, not at release time.
3. A person without the container (CRAN-style install, conda) is not forced into exact versions. `DESCRIPTION` keeps minimum versions only, as CRAN expects.
4. Little new machinery: one place to bump, checked by CI.

## Options

| Option | What it pins | Effort | Drawbacks |
|---|---|---|---|
| A. Record only: write `installed.packages()` and the tool versions to a manifest inside the image, and have CI diff it against the previous release | nothing; detects drift | small | rebuilds still drift; detection, not prevention |
| B. Dated repository snapshot for CRAN, and an explicit Bioconductor version: `BiocManager::install(version = "3.24")`, with CRAN from a dated Posit Package Manager snapshot URL instead of r2u's current apt feed | everything, to one date plus one Bioconductor version | moderate: replaces the r2u apt route for R packages; build time may rise if binaries are not served for this base | depends on an external snapshot service staying online; whether binaries are served for this base and date **must be verified** before adopting it |
| C. `renv.lock` committed for the image; `renv::restore()` in the Dockerfile | exact version and source of every package | larger; new tool and lockfile to maintain | lockfile churn; renv in an R package repository can confuse contributors; restore still needs the repositories online |
| D. Archive the built image (and its `.sif`) with each release, as is done for v0.4.0 on Zenodo | the bytes | small (already the practice) | not a rebuild; a patch release still needs a build |

## Recommendation (for discussion)

Combine **A + B + D**, and keep `dev` floating:

- **Releases:** a release build sets one `SNAPSHOT_DATE` build argument (CRAN) and one `BIOC_VERSION`. The Dockerfile already uses build arguments for the GitHub commits, so this adds two more of the same kind. A patch release such as 0.4.1 reuses its parent release's two values. Then 0.4.1 differs from 0.4.0 only in dndsR and whatever the fix needs.
- **Every image** writes `/opt/dndsr/package-versions.tsv` (R packages, versions and repositories; engines; orthologr commit). CI compares a fresh build against the last release's manifest and posts the difference. A difference fails nothing on `dev`; on a `release/v*` branch it needs an explicit note.
- **`dev` builds** keep current repositories, so CRAN and Bioconductor changes surface early, which is what happened harmlessly this time.
- **Conda:** at each release, add an explicit lock (`conda list --explicit` or `conda-lock`) next to `environment.yml`, as a reproducible option rather than the default.
- **No renv for now:** the container is the reproducible route, and the R package itself stays CRAN-shaped.

## Before implementing

These need checking, and the maintainer's agreement:

1. Whether Posit Package Manager serves binaries for the r2u base (Ubuntu release and architecture) at a dated snapshot. If it does not, the source build time is the cost.
2. Whether `BiocManager::install(version = "3.24")` on the pinned R version installs without asking questions.
3. Whether a dated-snapshot build of the current `dev` reproduces today's image manifest exactly.
4. How the published v0.4.0 image's package versions would be recorded. They can be read from the image, so a 0.4.1 patch can pin to them.

Estimated work after agreement: a Dockerfile change, a manifest step, one CI comparison step, and RELEASE.md text. That is about one session plus one image build and the container validation.
