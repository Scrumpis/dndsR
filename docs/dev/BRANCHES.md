# Branches

The project maintainer's policy, 2026-11-29 (`DECISIONS.md`). It applies to people and agents alike.

## Permanent branches: `dev` and `main`

- **`dev`** is the canonical branch for all ongoing work: development, bug fixes, validation studies and their records, documentation, channel messages, and handoffs. Start from it, and integrate back into it.
- **`main`** holds explicitly authorized stable releases only. It changes only through a pull request with passing checks (`protect_main`, `GITHUB-SETUP.md`), and only when the maintainer authorizes that release. Release tags are made on `main` and never moved.

## Temporary branches

A temporary branch is allowed when there is a compelling reason:

| Reason | Name | Starts from | Integrated by |
|---|---|---|---|
| Concurrent development that would otherwise disturb `dev` | `feat/<topic>` | `dev` | pull request into `dev` |
| A substantial experimental change | `feat/<topic>` | `dev` | pull request into `dev`, or retired unmerged with a recorded reason |
| A small fix developed apart from `dev` | `fix/<topic>` | `dev` | pull request into `dev` |
| An independent patch release of an earlier version | `release/v<x.y.z>` | that version's tag | pull request into `main` when the maintainer authorizes the release, then `main` merged into `dev` (authorized per release) |

Rules:

1. **Say why** the branch exists in `STATUS.md` while it is open, and what has to happen before it is retired.
2. **Keep it short-lived.** A development branch (`feat/*`, `fix/*`) takes `dev`'s changes by merging `dev` into it, never by rebasing, so that hashes cited by studies and records stay valid. A patch-release branch (`release/v*`) never merges `dev`, which would bring unreleased development into the patch; it receives only the approved fix and its tests, as commits made on it or cherry-picked onto it (rule 6).
3. **Test it before integration.** Every test workflow runs on pushes to `dev`, `feat/**`, `fix/**`, and `release/**`, on pull requests into `dev` or `main`, and by hand (Actions, "Run workflow"). They also run on pushes to `main`, after a release is merged ([TESTING.md](TESTING.md)). A branch is integrated only when its own CI and the local gate (`tools/dev/check.sh --rcmd-check`, and `--regression` when results can change) pass.
4. **Integrate with a merge commit**, never by squash or rebase, so its history and provenance are kept.
5. **Retire it** once integrated and once `dev`'s CI passes with it: the maintainer deletes it on GitHub and locally. A change that exists only on a temporary branch is never deleted; check with `git log dev..<branch>` first.
6. **A patch release** contains only the fix and its release metadata. The same fix is made on `dev` too, by a separate commit or cherry-pick, so `dev` never depends on the patch branch. Release metadata (version, NEWS heading, the release's verification rows) stays on the release branch until the release is merged into `main` and back into `dev`.

**Exception, by maintainer decision (2026-12-03):** `release/v0.4.1` (`2b808cf`) is retained as an archived contingency branch, not published, not merged and not retired; its fixes ship in v0.5.0 from `dev`. Do not delete it, and do not develop on it without a new decision.

## Safeguards (unchanged in strength)

- The local hooks (`tools/dev/githooks/`) block commits on `main`, any update of local `main`, moving or deleting tags, merging `main` into `dev`, rebasing pushed `dev` commits, and pushes other than fast-forwards of `dev`, `feat/*`, `fix/*`, or `release/v*`. Creating, force-pushing, or deleting other remote branches is blocked. `tools/dev/test-safeguards.sh` tests each case.
- Agents never push, never delete branches, and never act on `main`, tags, releases, images, or Zenodo without the maintainer's explicit authorization for that action. They finish with the push command for the maintainer.
- Merging `main` into `dev` after a release needs the maintainer's authorization for that merge, and is done on GitHub ("Update branch") or by the maintainer, because the local hook blocks it.
