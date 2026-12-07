# dndsR

dndsR is a proper R package, callable from R and intended to be fit for CRAN one day, and also a containerized command-line tool. It serves people and AI agents equally, with ease of use as a primary goal. It does pairwise dN/dS calculation, annotation, enrichment, and visualization. Roadmap: audit `dev`, merge to `main`, release v0.3.0, then v1.0.0 for publication. Current state: [docs/dev/STATUS.md](docs/dev/STATUS.md). How to inspect and resume work: [docs/dev/RUNBOOK.md](docs/dev/RUNBOOK.md).

## Repository facts

Verified by reading the code on `dev`:

- `R/<command>.R` holds exported analysis functions. `R/cli_<command>.R` holds thin wrappers whose `target` attribute names the function.
- `R/cli_main.R` finds commands by looking for `cli_*` functions in the namespace. `R/cli_parse.R` parses arguments. `inst/scripts/dndsr` calls `dndsR::cli_main()`.
- `calculate_dnds()` wraps `orthologr::dNdS()`. Its defaults are `aligner = "diamond"`, `sensitivity_mode = "fast"`, and `dnds_method = "Comeron"`, which stays the default for v0.3.0.
- The release image (built by `tools/Dockerfile`) contains dndsR and every tool it uses; its build inputs are only the package sources, licenses and dependency lock (`.dockerignore`), not the documents. `tools/dndsr-install` installs dndsR from the clone into a host R library and creates a `dndsr` shim that runs it in the container.
- Tests are in `tests/testthat/`. Expected values come from outside dndsR. `dndsr verify_example` is the user-facing check. `tools/dev/regression.sh` runs the whole pipeline on a small public real-genome fixture (`tools/dev/fixtures/`) in minutes. Whole-genome comparisons are in `tools/dev/validation/`, and are rerun before a release or after a core change, not for routine changes: [docs/dev/TESTING.md](docs/dev/TESTING.md).
- Workflows in `.github/workflows/` run on `dev`, temporary branches, pull requests, and pushes to `main` (the five test workflows; `docs/dev/TESTING.md`). `publish.yaml`, started by hand on `main` with approval, publishes a version's image before its tag; `release.yaml` checks the tag against that image (`docs/dev/RELEASE.md`).

Validation evidence and its limits are in `docs/validation/`. Say which claims you verified and which are assumptions.

## Two kinds of agent

- Development agents (`.claude/agents/`) audit and change this repository. They never ship to users.
- The end-user skill (`skills/dndsr/`) teaches external AI agents to run dndsR. It is a first-class deliverable and is released with the software.

## Owners, channels, and handoffs

- **The MK maintainer** (a collaborator, with their own agents) owns the McDonald-Kreitman methods and their scientific decisions: `R/mk.R`, `tests/testthat/test-mk.R`, `docs/mcdonald-kreitman.md`, and the MK sections of the tutorials, skill, and `docs/methods.md`. Other agents do not change these without the project maintainer's explicit authorization.
- **The integration agent** (the project maintainer's) owns everything else: core dndsR, general comparison-file handling in every command (including how the optional `snp_file`/`snp_side` columns are read), CI, containers, the phylogenetic module (BUSTED), and release infrastructure.
- A change that touches both, such as the comparison-file interface or what an MK error message says about it, is agreed in the channel `docs/dev/channels/mcdonald-kreitman.md` before it is committed.
- Findings about an area you do not own go in a channel message or a handoff, never in its code. Only the project maintainer's own words are maintainer rulings: do not record one side's choice, or an agent's recommendation, as one.
- **Start every session by syncing, before any edit**, as `.claude/rules/git-policy.md` describes, then run `tools/dev/setup.sh` so the installed hooks match. Then list `docs/dev/channels/` and `docs/dev/handoffs/` and read what is addressed to you or covers files you will change. Details: `.claude/rules/channels.md`, `.claude/rules/handoffs.md`.

## Non-negotiable rules

Details are in `.claude/rules/`.

- Commit to `dev`, the canonical branch for all ongoing work; `main` holds authorized releases only. A temporary branch (`feat/*`, `fix/*`, `release/v*`) needs a compelling reason, is tested in CI, is merged back, and is then retired: [docs/dev/BRANCHES.md](docs/dev/BRANCHES.md). **Agents do not push** or delete branches: finish with the exact command for the maintainer, normally `git push origin dev`.
- Never touch `main`, tags, releases, GitHub settings, or published images without explicit authorization for that specific action. Never rewrite shared history.
- Never silently change an algorithm, numerical definition, default, output meaning, or public interface. Such changes need approval, a regression test, and documentation.
- A software change is incomplete until the skill and tutorials have been reviewed and updated.
- A feature is complete only when a human following the docs and a suitably equipped agent can both use it.
- Prefer the simplest solution. New dependencies and new infrastructure need a reason.

## Development

- Set up a clone with `tools/dev/setup.sh`, and rerun it after every sync (it is safe to repeat).
- Keep dependencies declared in `DESCRIPTION`, and in `tools/Dockerfile` and `tools/environment.yml` when needed. The HPC default R lacks many dependencies, so run package code in the pinned container (see the runbook).
- Regenerate `man/` and `NAMESPACE` with roxygen2 rather than editing them by hand. roxygen2 is not in the current image.
- Before committing, run `tools/dev/check.sh`, which runs the package tests, tutorial, safeguards, and skill validation side by side. Use `--fast` while developing. CI runs `R CMD check`.
- Heavy genome-scale jobs go through Slurm. Treat real genomes as read-only.

## Evidence

- Report what was actually run, with its command and result. Never describe an unrun check as passing, and state failures plainly.
- Scientific tests need independently derived expected values, not values copied from dndsR's own output.
- Record decisions and open questions in `docs/dev/DECISIONS.md`, and end each substantive session by updating `docs/dev/STATUS.md` and `docs/dev/SESSION_LOG.md`.

## Files

- Never commit transcripts, credentials, private paths, containers, temporary output, or bulky results. **Never commit unpublished biological data or findings, including aggregate counts and species-level summaries.** Public validation docs use public genomes or synthetic data. `tools/dev/check-public-safe.sh` checks staged files.
- Put temporary files outside the repository. Agents may delete files they generated in the same session without asking. Anything else: inspect it first and do not delete it without approval.
- Do not delete code, docs, tests, or results without a documented reason and explicit approval.

## Stop and ask a human before

Changing scientific behavior or a public interface; adding a major dependency; deleting tracked content; any action on `main`, tags, releases, image registries, Zenodo, or GitHub settings; resolving a scientific question where the evidence is ambiguous.
