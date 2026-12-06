# GitHub and Docker Hub setup

Actions only a repository owner can do. Nothing here is done by agents, and no credential belongs in Git.

## Branch and tag protection

Current `protect_main` ruleset, read from the public API at `3f86d42`: no deletion or force-push, pull request with 0 approvals, and required checks `R-CMD-check`, `validate`, `conda`, and `build-and-test`, with strict up-to-date branches. All four names match real check runs. `protect_dev` is active: no deletion or force-push. The two stalls below were resolved by the maintainer, and are kept for a future fresh setup. Bypass actors are not visible publicly.

Two rules would stall the merge from `dev`:

- **Required approval.** GitHub does not count an author's approval of their own pull request.
- **Strict up-to-date.** `main` has two commits that `dev` lacks (they add and delete one file, with no net effect), so GitHub would ask to merge `main` into `dev` first.

Recommended, under **Settings > Rules > Rulesets**:

| Ruleset | Target | Rules |
|---|---|---|
| `protect_main` (edit) | `main` | Keep pull request required, no deletion, no force-push. Set required approvals to **0** while there is one maintainer; raise it when a second reviewer exists. Keep required checks, adding `R-CMD-check`, `validate`, `conda`, and `build-and-test`. Keep "require branches to be up to date" |
| `protect_tags` (new) | Tags `v*` | Restrict creation, updates, and deletion. Add yourself as a bypass actor, so that only you can create release tags |
| `protect_dev` (new) | `dev` | No deletion, no force-push. Do not require pull requests |

This keeps every merge going through a pull request with passing checks, without a general bypass that could also skip checks. Setting approvals to 0 removes only a review that one person cannot give anyway.

**Merging `main` into `dev`:** the up-to-date rule needs it once, and project policy requires your authorization. It adds a merge commit with no change to `dev`'s content. This was verified: `main`'s tree (`21b3b53`) is identical to the merge base `9094341`'s, because its two extra commits cancel out, so a three-way merge yields `dev`'s tree unchanged. `main`'s two commits are obsolete and contribute nothing to the release: one adds an `R/dnds_summary.R` and the next deletes it, and `dev`'s own `R/dnds_summary.R` is what ships. They stay in `main`'s history, because removing them would mean rewriting a protected branch. Use the "Update branch" button on the pull request, and a merge commit rather than squash. Then `git pull --ff-only origin dev` in your clone: the local hook lets `dev` follow `origin/dev`, and still blocks merging `main` locally.

## Docker Hub publishing

`publish.yaml` is off until you complete these steps. Do this only when ready to release.

1. **Create a token.** On Docker Hub: Account settings > Personal access tokens > Generate. Description `dndsr-github-publish`; permission **Read & Write**, for this purpose only. Copy it once.
2. **Create an environment.** On GitHub: Settings > Environments > New environment, named exactly `dockerhub-release`.
   - Enable **Required reviewers**, and add yourself.
   - Under **Deployment branches and tags**, choose selected branches and tags, with the branch rule `main`. Since 0.5.1 the image is published from `main` before the tag exists (`RELEASE.md`), so the earlier tag rule `v*` no longer matches any run; remove it.
3. **Add secrets to that environment**, not to the repository: `DOCKERHUB_USERNAME` is `scrumpis`, and `DOCKERHUB_TOKEN` is the token.
4. **Enable it last.** Settings > Secrets and variables > Actions > Variables > New repository variable: `DOCKERHUB_PUBLISH_ENABLED` = `true`.

It is started by hand: Actions > publish > Run workflow, on `main`, with the version and the "Dry run" box (ticked by default). The workflow:

1. Waits for your approval in the environment, for a dry run too.
2. Refuses unless the versions in `DESCRIPTION`, the skill, `NEWS.md` and `CITATION.cff` match the one given, no Git tag of that version exists yet, and Docker Hub has no image of that version; a real run must also be on `main`.
3. Builds with no cache, labels the image with its version and commit, checks that `/opt/dndsR` holds exactly the build inputs in `.dockerignore`, runs the full container checks, and compares its dependency manifest with the current release image's. A real run stops here, before pushing, if anything differs beyond dndsR's version and Ubuntu packages, unless the run's `dependency_changes_reviewed` box is ticked for an intended, reviewed change; a dry run only warns.
4. Unless it is a dry run, pushes only that version tag, after checking again that it does not exist. It never touches `latest` or an older tag.
5. Records the digest and source commit, and uploads them with the dependency manifest (artifact `image-vX.Y.Z`).

Then the digest goes into the documents through a pull request, and the tag is created on GitHub; `release.yaml` checks the tag against the image and packages the release files. Steps and commands: `RELEASE.md`.

To disable it again, set the variable to anything else, or delete the secrets.

Consider also enabling **tag immutability** for the Docker Hub repository, if your plan offers it.

A dry run tests every step except the push and the login. The push step is tested only by a real publish.

## Reading CI

GitHub requires a login to read job logs. `container-checks.sh` also reports failures as annotations, which are public, so that agents without credentials can read them.
