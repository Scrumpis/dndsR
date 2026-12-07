# Release process

Each release links one git tag, one `software-version` in the skill, one image digest, and one Zenodo DOI. Every publication step below needs the maintainer's explicit authorization.

## Before release

1. `git fetch origin`, with `dev` clean and pushed, and CI green on `dev`, including the container workflow.
2. Update `Version` in `DESCRIPTION`, `metadata.software-version` in the skill, `version` in `CITATION.cff`, and `NEWS.md`.
3. Regenerate docs with roxygen2. Run `tools/dev/test-safeguards.sh`, `tools/dev/run-tests.sh`, `tools/dev/test-tutorial.sh`, and `tools/dev/test-agent.sh claude`. Run the real-genome fixture regression, `tools/dev/regression.sh`, which must pass byte for byte or with a recorded baseline change. Repeat the old-against-current comparison in `tools/dev/validation/` on whole genomes (tier 3 in [TESTING.md](TESTING.md)) if CDS, pairing, estimation, annotation, or enrichment code changed, or the dependencies did. Keep unpublished results outside Git.
4. Build the package and run `R CMD check` on the tarball.
5. On `dev`, point clone commands at `--branch vX.Y.Z`, and confirm versions match, so that the tag's own documents are right. The clone command does not work until the tag exists, so tag promptly once the image and its digest are in place (below).
6. Read every user route as a new user would, and remove interim wording: the README, INSTALL, the tutorials, the skill, `tools/dndsr-install --help`, and the release notes, which must read as a finished release without knowledge of how it was made. Keep genuine limitations, experimental labels and disabled-feature notices. `tools/dev/release-check.sh` catches the usual phrases, but not every stale statement.

## Image dependencies

Decided by the project maintainer, 2026-12-03 ("Pin the release container's dependencies and capture the complete validated environment"). `tools/Dockerfile` installs:

- R from the base image, pinned by digest;
- CRAN and Bioconductor packages from Posit Package Manager snapshots of one date (`CRAN_SNAPSHOT`, `BIOC_SNAPSHOT`, `BIOC_VERSION`), with r2u's `bspm` switched off before any R package is installed; the snapshot stays the image's default repository;
- orthologr, metablastr and rdiamond by commit and SHA-256;
- the conda `tools` environment from the explicit lock `tools/image-lock/conda-tools-linux-64.txt`;
- DIAMOND and micromamba by version and SHA-256.

The build fails unless the installed R packages equal `tools/image-lock/r-packages.tsv` and the conda packages equal the conda lock (`IMAGE_LOCK=check`, the default). Each image writes `/opt/dndsr-image-manifest/` (R packages, conda lock, `dpkg.tsv`, binary checksums, build arguments); `publish.yaml` and `release.yaml` upload it, and `tools/dev/compare-image-manifests.sh` compares two of them. Ubuntu system libraries are recorded but not pinned, so `dpkg.tsv` can differ between two builds of the same lock.

To change dependencies on purpose: change the snapshot dates or versions, build with `--build-arg IMAGE_LOCK=update`, copy the two lock files from `/opt/dndsr-image-manifest/` into `tools/image-lock/`, rebuild with `check`, then run tier 2 and, before a release, tier 3 in the new image ([TESTING.md](TESTING.md)). Where Docker is unavailable, `tools/dev/validation/dockerfile-steps.py` turns the Dockerfile into a script for an Apptainer definition (copy `tools/image-lock/` to `/opt/image-lock/`).

## Publish, once authorized

The image is published before the release is tagged, so that the tagged commit's documents can name it. That works because the image's build inputs exclude the documents: `.dockerignore` is an allow-list of the package sources (`DESCRIPTION`, `NAMESPACE`, `NEWS.md`, `R/`, `man/`, `inst/`), the licenses, and `tools/image-lock/`. A commit that changes only documents leaves the inputs, and so the image, unchanged. `tools/dev/image-inputs.sh` reads that list; the publish and container workflows check that the image's `/opt/dndsR` holds exactly it.

Each step needs the maintainer's explicit authorization.

1. **Release pull request.** Complete `docs/dev/GITHUB-SETUP.md`. Open a pull request from `dev` to `main`, with the version, NEWS and release notes final, and merge it with a merge commit once its checks pass. Its documents still name the previous release image: at this point there is nothing else to name, and `release-check.sh` has nothing to check, because the new version's image does not exist yet.
2. **Dry run.** Actions > publish > Run workflow, on `main`, with the version and "Dry run" ticked (the default). After approval in `dockerhub-release`, it runs every check, builds, checks the build inputs, runs the container checks, and compares the dependency manifest with the current release image, pushing nothing. Read the comparison: between builds of the same lock, only dndsR's version and unpinned Ubuntu packages should differ. A dry run only reports any other difference, as a warning.
3. **Publish the image.** The same, with "Dry run" unticked. It refuses unless it runs on `main`, the versions agree, no tag `vX.Y.Z` exists in Git yet, and `scrumpis/dndsr:vX.Y.Z` does not exist on Docker Hub; it stops before the push if the dependency manifest differs from the current release image's beyond dndsR's version and Ubuntu packages, unless `dependency_changes_reviewed` is ticked, which is only for a release that changes dependencies on purpose, after the dry run's comparison was reviewed. It pushes that one tag, never `latest`, and records the digest and source commit (`image-record.json`, run artifact `image-vX.Y.Z`).
4. **Digest pull request.** On `dev`, put the new digest into `README.md`, `INSTALL.md`, `docs/tutorials/`, `skills/dndsr/` (with the image's results in `references/verification.md`) and the release notes, and nothing else that is an image input. Validate the documented routes with the published image ([TESTING.md](TESTING.md), "Release validation"). Open a pull request into `main`: the `skill` workflow's release check is enforced there, and fails unless every document names the published digest, the image's inputs are identical between its source commit and the pull request, and no interim wording is left. Merge it.
5. **Check before tagging.** Actions > release > Run workflow, on `main`. It runs the same release check against Docker Hub and packages the release files as artifact `release-vX.Y.Z-check`. A tag cannot be changed afterwards, so this must pass first.
6. **Tag.** Create the annotated tag `vX.Y.Z` on the merge commit of step 4 on GitHub itself, never by a push from a clone (the pre-push hook refuses tags). Not through the release form either, which would publish the release before its files exist. With the GitHub CLI, as the maintainer (a bypass actor of `protect_tags`):

   ```
   sha=<merge commit of step 4>
   obj=$(gh api repos/Scrumpis/dndsR/git/tags -f tag=vX.Y.Z -f message="dndsR X.Y.Z" -f object="$sha" -f type=commit --jq .sha)
   gh api repos/Scrumpis/dndsR/git/refs -f ref=refs/tags/vX.Y.Z -f sha="$obj"
   ```

   `release.yaml` runs on the tag: it confirms the tag is on `main` and matches `DESCRIPTION`, repeats the release check, and uploads `release-vX.Y.Z`: `release-manifest.json` (tag, commit, image digest, image source commit, skill SHA-256), the skill tarball made from the tag, and the image's dependency manifest.
7. **GitHub release.** Draft a release on the existing tag (Releases > Draft a new release > Choose a tag), and publish it with `docs/dev/release-notes-<version>.md` (links made absolute to the tag) and the three files from `release-vX.Y.Z`. Zenodo archives it through the GitHub integration.
8. **DOI.** The concept DOI (10.5281/zenodo.23879469) is already in `CITATION.cff`, `README.md` and the skill, so the tag is citable as it stands. After Zenodo archives the release, add the version DOI to those three through a pull request; it is not an image input.

If a step fails after the image is published (step 3), do not overwrite or delete the image: fix the documents and repeat from step 4. If the fix needs an image input to change, the version is spent: bump to the next patch version and start again, and leave the unreleased tag or image as it is, saying so in NEWS (as for 0.5.0, below).

**Why this order.** Until 0.5.0, `publish.yaml` built the image from the tag, and the image's build context was the whole repository, documents included. The tag could not contain its own image's digest, so the tagged documents named the previous image, and a digest follow-up reached `main` only after the tag. For 0.5.0 that meant a tag, source archive and skill tarball that installed the 0.4.0 image, without HyPhy or KaKs_Calculator. 0.5.0 was therefore not released; 0.5.1, with the same package code, was the first release made in this order (maintainer decision, 2026-12-06, `DECISIONS.md`).

## After v0.3.0

The maintainer re-added the correctness notice and a DOI badge to `README.md` after v0.3.0 (PR #3), and both stay in v0.4.0. Remove the notice only when the maintainer decides. Keep `docs/migrating-to-0.3.md`, `docs/validation/`, `NEWS.md`, and the v0.3.0 release notes permanently.

## CRAN (later)

Known obstacles: `orthologr`, `metablastr`, and `rdiamond` are GitHub-only and `Remotes` is not accepted on CRAN, so they need an `Additional_repositories` route or a CRAN release upstream. `inst/extdata/interpro_entry.list.tsv` is 2 MB, against a package size limit of about 5 MB. Examples must not need external tools.
