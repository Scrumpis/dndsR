# Output integrity: design for the 2026-11-30 audit findings (revision 2)

Status: **revision 2; decisions D1-D7 made by the maintainer (2026-11-30, `DECISIONS.md`) and implemented on `dev`** (`R/utils_records.R` and every command that writes outputs). Two simplifications against section 2: the lock, staging and swap are one helper (`.publish_scope()`) per unit of output rather than a separate begin/commit pair, and remote resources are recorded by the source and release used (InterPro provenance, GO.db version and source date) rather than by hashing downloaded bytes, which no persistent cache keeps. Corrective development is authorized in principle (maintainer, 2026-11-30); changes to skip, recompute, overwrite or deletion behavior, to outputs, or to public arguments are reported before they are implemented. Findings: the independent audit of `dev` at `2bc882e` (F01-F12). Revision 1 was reviewed independently (verdict: "revise before implementation"); this revision adopts that review's corrections, cited as R1-R12. Already implemented, because they restore intended behavior without changing a workflow: F01, F02, F03, F04, F05 (section 5).

## 1. The common cause

F02, F03, F07, F08, F09, F10 and F11 (and F01 for the FASTA index) share one cause: **dndsR has no enforced contract for what an output is.**

- *Identity:* nothing records, in a form later steps check, which inputs, settings, dependencies and code produced a file. Each command has its own reuse rule (file exists; file is newer; two sequence hashes and the method; a control-file comment; a manifest that analyses trust). HyPhy's record (settings, seeds, CPU, version, input hashes) is the one rule that is nearly complete (R4).
- *Ownership and publication:* commands write what they have and remove nothing, so an empty, narrower or failed rerun leaves earlier files that look current (F11, and the optional outputs R4 lists: protein files, stored alignments, plots, summary region plots, `phylo_summarize` tables, `split_comparisons` files, example folders).
- *Downstream use:* even with correct reuse rules, a later step reads its inputs without checking that they still correspond to the comparison's current genomes and annotations (R3). A user who changes a genome and reruns only `calculate_dnds` gets dN/dS from the old CDS.

## 2. Architecture (revised)

**A. Recompute cheap steps; cache only expensive ones (R12).** Annotation, ideogram intermediates and plots, enrichment, summaries, contrasts, state contrasts, `phylo_summarize` and `split_comparisons` always recompute: none takes more than minutes, and recomputing removes their reuse keys altogether (F08, F09, half of F11). CDS extraction also recomputes (about a minute per genome). Only dN/dS and the phylogenetic engines (hours) keep reuse, and those already have the most complete records to build on.

**B. Every output has a record.** Each step that writes outputs writes `<step>_record.json` beside them: the step and its step version; every input's MD5 and, for managed upstream outputs, the upstream record's ID; the effective, validated settings that affect results (canonically encoded: data frames, typed options, region selectors, filter expressions evaluated to the selected rows, seeds and RNG kind, HyPhy CPU, which affects results); the identities of result-relevant dependencies and executables (resolved paths and versions: orthologr, pwalign, Biostrings, GenomicFeatures/txdbmaker, DIAMOND/BLAST, KaKs_Calculator, GO.db/topGO/AnnotationDbi, effective IHW/qvalue use, MAFFT, HyPhy, codeml); the outputs it owns with their MD5s; counts (eligible, tested, reported, excluded, failed); and a completion state. Records are evidence of what was done; only for expensive steps are they also reuse keys.

**C. Downstream steps check upstream records (R3).** In batch (comparison-file) mode, a consumer reads its inputs' records and stops, naming the upstream command to rerun, if the record is missing or incomplete, if the file's MD5 differs from the record, or if the record's genome or annotation differs from the comparison file's. Single-file mode with external inputs has no records to check: the output records "external input, provenance not verified".

**D. Publication is staged, owned and locked (R1).** A step takes a lock (an exclusive `dir.create()` of `<step>.lock`; the InterPro `file.create()` "lock" is replaced) on its output set; writes everything into a private staging folder beside its outputs; on success, retires the files its previous record owns, renames the new ones into place and writes the record last, marked complete; on failure, leaves the previous complete generation in place and a failed record beside it. Consumers accept only complete records. A step never deletes a file no record of its own lists. Requirements (POSIX rename within a folder, exclusive directory creation) are stated; where they fail, dndsR stops with a clear message.

**E. Old outputs (R2).** Outputs made before records exist are never certified automatically. Cheap steps recompute anyway; on their first run they refuse a destination holding files of their own output names without a record, or retire exactly those names (decision D3). An old dN/dS table stops the run with the instruction to rerun with `--overwrite` (decision D2).

**F. Shared inputs, once per invocation (R9).** Each immutable input file is hashed (and a FASTA indexed) once per invocation and the identity shared; no persistent time-based shortcut.

**G. Remote resources (R6).** InterPro entries and trees, and GO mappings, are resolved once per invocation (including InterPro's autodetection cohort), downloaded to private files, checked for completeness, and identified by the hash of the bytes used and the source actually used (release, fallback). No persistent cache is introduced without a separate decision.

**H. MK (R7).** MK outputs get their own record (alignments, SNP file bytes and side, focal genome/GFF/CDS, method), and disabling MK retires its tables. These files belong to the MK owner: proposed in the channel, not implemented by this side. The comparison-identity rule in `.unique_pairs_skip()` (genome identity ignores GFFs) is decision D7.

## 3. Applied per finding

| Finding | Change | State |
|---|---|---|
| F01 stale FASTA index | Never trust a `.fai` beside the genome: link the FASTA into a private temporary folder and index it there, every run; copy if links fail; genome folders may be read-only. `extract_cds()`, `dnds_ideogram()`. `R/mk.R` has the same pattern: channel. | Done (section 5) |
| F02 obsolete prepared alignments | `phylo_prepare()` validates all inputs first, refuses inputs inside the folder it replaces, then removes the previous manifest and the files of the kinds it writes, writing the manifest last. | Done |
| F03 prepared identity | Analyses enumerate exactly the summary's prepared orthogroups; extras are ignored with a note; a missing or changed alignment is a failed row (`prepared_alignment_missing`, `prepared_alignment_mismatch`), as a changed tree already was; the manifest records the summary's MD5 and an edited or duplicated summary is refused. | Done; a single completed preparation record (R8) comes with B |
| F04 codeml failure | Nonzero exit is a failed start: output deleted, log kept; reuse requires a success marker written only after zero exit and a valid parse. HyPhy already did this. | Done. Convergence warnings in codeml's separate log are a scientific proposal (D6) |
| F05 ID-less features | Terms of an ID-less feature go to each of its parents; coordinates unchanged. Changes annotation, and so enrichment inputs, for GFFs with such features: a correction, reported (D5). | Done |
| F06 locale tie-break | Proposal D4. | Not started |
| F07 CDS reuse | A: always recompute; B: record. | With A-D |
| F08 annotation reuse | A. | With A-D |
| F09 ideogram reuse | A (intermediates and final images; fixed `chromosome.svg` working names made per comparison). | With A-D |
| F10 dN/dS settings | B: every effective `orthologr::dNdS()` argument and tool identity in the key, resolved before the reuse decision; C: CDS records checked. | With A-D |
| F11 stale outputs | D: retirement of owned outputs on every rerun, including narrower requests; empty results write header-only tables plus status and counts (D1). | With A-D |
| F12 cross-genome joins | Proposal D4. | Not started |

## 4. Verification

The minimum matrix of R11 is adopted: for the common mechanism, unchanged reuse, one-byte changes with preserved times, each setting and dependency change, corrupt and missing records, injected failures at every publication step, and two processes on one output set; per finding, the cases R11 lists. Then the public real-genome fixture through the CLI, fresh and reused and after deliberate changes; the whole At-Al extraction against gffread, pairing, Comeron and annotation, and the seven-method estimator checks; enrichment replays on the pinned public tables; the five-genome Brassicaceae preparation and analysis checks. Biological outputs are compared separately from records; expected checksums are never regenerated silently.

## 5. Done so far (on `dev`, uncommitted at the time of writing)

F01, F02, F03, F04 and F05 as in section 3, each with a regression test (`tests/testthat/test-output-integrity.R`, `tests/testthat/test-phylo-prepare.R`) that fails on the pre-fix tree. Affected versions by direct test of the audit's cases: F01 and F05-F12 reproduce in v0.3.0, v0.4.0, the v0.4.1 candidate `02866c3` and `dev`; F02-F04 concern only the unreleased phylogenetic module.

## 6. Decisions for the maintainer

- **D1. Recompute rather than reuse for cheap steps** (A), which changes the documented skip-existing behavior of `extract_cds`, `append_annotations`, `dnds_ideogram`, enrichment and summaries (`overwrite` then matters only for dN/dS and the phylogenetic engines); and **header-only tables plus status and counts for empty results** (rather than no table). Recommended.
- **D2. dN/dS stops on any mismatch**, including old tables without records (instead of today's "Keeping existing result ... but" message); no automatic adoption of old results. Recommended. Alternative: an explicit `--adopt-legacy` that records the uncertainty.
- **D3. First run into a folder of old outputs:** retire exactly the files with the step's own output names (recommended), or refuse until the folder is emptied.
- **D4. F06 and F12.** F06: break isoform length ties by C (byte) order of transcript names (`method = "radix"`), the same on every machine; this changes the chosen isoform, relative to the container's current ICU collation, for genes whose tied names sort differently under the two orders (case, punctuation, non-ASCII). F12: batch `dnds_contrast()` joins two comparisons by gene ID only when their focal sides have the same genome and annotation identity as recorded when each table was made; automatic pairs that differ are skipped and listed; explicit pairs that differ are refused unless `assume_shared_ids = TRUE`, which the output records. Both recommended.
- **D5. F05 is a correction that changes annotation outputs** for GFFs where term-bearing features lack IDs (implemented; confirm).
- **D6. codeml convergence warnings** that appear only in codeml's separate log: whether they should exclude a fit is a scientific choice, not part of F04.
- **D7. Comparison identity in `.unique_pairs_skip()`** includes annotations as well as genomes (two comparisons of the same genomes with different GFFs are not duplicates). Recommended; changes which comparisons are kept.

## 7. Releases

`v0.4.1` receives the corrections that apply to its functions (F01, F05, and, once decided, F06-F12 and the A-E mechanism), on `release/v0.4.1`, which never merges `dev`. `v0.5.0` receives all of them on `dev`.

## 8. Second review of the corrections (2026-11-30)

An independent review of the implementation (`480ce6c`) confirmed the original reproductions corrected and D5 and D7 met, and found the guarantee incomplete. Each point is corrected within the same mechanism, with a regression test in `tests/testthat/test-output-guarantees.R` (or the test named):

| Review point | Correction |
|---|---|
| 1. Consumers checked only the table they read | `.check_record()` follows `input_records` transitively (`.verify_upstream()`): every recorded input must still exist with its MD5, and every upstream record must be complete, list the file, and have the current record format and step version. Batch consumers also expect the comparison file's current FASTA as well as GFF identities (`.genome_expect()`). |
| 2. Phylogenetic readers bypassed records | `.phylo_read_run()` checks provenance, results and branches against the run record; `.phylo_read_manifest()` checks summary, provenance and copied species tree and foreground against the preparation record; `phylo_summarize` records the run tables as inputs. |
| 3. Retirement through a symbolic link | `.confined()`: every path written or retired must be reached without leaving the unit's folder through a link; otherwise nothing is changed. |
| 4. Engine work outside staging and the lock | orthologr runs in the staging folder (`.stage_root()`), so kept alignments and discarded-sequence files are owned by the unit; phylogenetic runs hold the run lock for engine work and publication (`.with_output_lock()`). |
| 5. First-run collisions | Without a record, existing files are replaced only when the unit is positively identified as an earlier dndsR output (a new table replaces a table with exactly its header, or a step-specific test such as the ideogram SVG marker); otherwise the run stops. |
| 6. Inputs hashed after use | Inputs are hashed and checked before the work and again before publication; a difference publishes nothing. |
| 7. codeml cache not bound to its output | `codeml.ok` holds the MD5 of the accepted output; reuse requires it. |
| 8. `annot.txt` overwritten by its record | `.record_path_for()` names every record from the output without its extension and refuses output names ending in `_record.json`; `.publish_scope()` refuses an output with the record's name. |
| 9. Narrower invocations | An automatic contrast that is now skipped is retired (`.retire_unit()`), its record saying why. Enrichment units are per side by design (sides may run as separate jobs); a side not requested is not part of the invocation and keeps an accurate record. |
| 10. Empty schemas | Full column sets for InterPro (pooled and per entry type, now including types with nothing reported), term enrichment (`label`), state contrasts, and phylogenetic branch tables; covariate enrichment with no usable gene writes a header-only table instead of failing. |
| 11. dN/dS identity | The aligner actually used (configured path or PATH) is identified by path, MD5 and version; other configured executables by MD5; settings are canonical (orthologr defaults filled in, names sorted); reuse requires every file of the unit unchanged. |
| 12. codeml diagnostics | A new attempt clears the earlier attempt's output, marker and diagnostics; failed starts are reported (`codeml_starts_failed`, `start_failures_<model>`) and kept even when another start fitted. |
| 13. Record identity | Files are matched by path within the record's folder, with the expected producer step; records hold the random-number state; term and GO records hold every result-affecting argument; InterPro records the content MD5 of the entry list and tree used; data-frame settings are recorded by content. |
| 14. MK | Owner's area: channel messages 18-19. |

## 9. Third review (2026-11-30)

A third independent review (`dndsr-runtime/codex_fix050c/review.md`, of `8966dcd` and the v0.4.1 candidate `0fb6bbb`) found the earlier cases corrected and the example's tables unchanged, and reproduced further gaps. Corrections, with tests in `test-output-guarantees.R` (third-review section) and `test-phylo-hyphy.R`:

| Review point | Correction |
|---|---|
| 1. Writes through unowned paths | The record is written in the staging folder and moved; a record path that is a link or folder stops the run; staging folders are new private folders (`tempfile`), never a user's; logs, notices and InterPro provenance go through `.aux_target()` (no link; replace only dndsR's own file of that kind). |
| 2. Phylogenetic engine files | `.engine_dir()`: an orthogroup's engine folder must be reached without links, hold none, and carry dndsR's marker if it exists. |
| 3. Ownership inferred too broadly | Each file is identified on its own (no companion adoption); a recorded file is the unit's only while unchanged (a changed one is kept, with a warning, and blocks overwriting); a record of another step stops the run; dangling links count as present. |
| 4, 5. Dependencies read before or outside the snapshot | `.snapshot_inputs()` collects every file and record checked transitively, before the first read; publication checks the whole snapshot again. `phylo_prepare` records its CDS, QC tables, genomes, GFFs and gene trees; analyses record the preparation and every alignment and tree they read (`.phylo_snapshot()`); `dnds_state_contrast` snapshots its table before reading it, and its regions file once. |
| 6. Missing genomes and incomplete records | `.genome_expect()` stops on a comparison file naming a file that does not exist; `.find_record()` stops on an incomplete record listing the input or a malformed record beside it. A file with no record is an external input (recorded as such). |
| 7. HyPhy cache | `outputs.md5` holds the MD5 of each accepted HyPhy output; reuse requires it. |
| 9. Empty schemas | Branch and sequence tables always have their full columns (`.phylo_with_columns()`), added at the end so non-empty tables keep their order; InterPro with no entry type writes a header-only table. |
| 10. Producer and RNG | Records hold `input_steps`; upstream records must be of that step; `calculate_dnds` requires `extract_cds` CDS records; a session's generator is seeded before its state is recorded. |
| 11. Configured executable folders | Identified by the MD5 of every file in them. |
| 12. Relative executable paths | Resolved against the comparison folder (as before the move to staging) before orthologr runs. |
| 13. Interrupted publication | A journal in the backup folder; the next run of the unit undoes a publication killed part-way, then publishes. |
| 8. MK | Owner's area (channel messages 18-19). |

Also found: gene-level state contrasts wrote outside any unit; they are now one unit (the level itself remains disabled).

## 10. Fourth review (2026-11-30)

A fourth review (`dndsr-runtime/codex_fix050d/review.md`, of `14c94ac` and `4ef629e`): example tables unchanged; gaps reproduced in the new recovery code and elsewhere. Corrections, with tests (fourth-review cases in `test-output-guarantees.R`):

| Review point | Correction |
|---|---|
| 1, 5. Recovery | Runs only from the unit's own `<record>.pending` marker (written before any move, naming the backup and a token the journal must carry); never from a folder found by its name. A finished publication (live record = journal's new record) only has its leftovers removed. Otherwise everything is decided first: a new file is removed only if it was moved in (its old file is in the backup, or it had none) and is unchanged; previous files and record go back only where nothing else stands, through confined paths; anything else stops the run and keeps the backup. |
| 2. Snapshot path | Inputs are fingerprinted by the path read; for a link, where it leads is recorded and must not change; listings of folders the work picks files from (alignments, gene trees, prepared trees) are part of the snapshot. |
| 3. `phylo_summarize` preload | Run files are located and checked, fingerprinted, and only then read. |
| 4. Engine folders | `.dndsr-engine` holds the names and MD5s of every file dndsR left in the folder (sealed when an orthogroup is done); any other or changed file stops the run. |
| 6. Adoption by format | Removed: a file without a record is never replaced. Logs, notices and InterPro provenance are listed with their MD5 in `.dndsr-files.json` and replaced only if listed unchanged. |
| 7. Older records | Record format 3: records of earlier formats are refused, so preparations made before sources were recorded must be made again. |
| 9. Empty genome fields | `.genome_expect()` stops on an empty or NA genome or annotation. |
| 11. Empty lineage pairs | Header-only table, reason in the record. |
| 12. Record parsing | Records and MD5s are read once per snapshot. |
| 10. Kept engine evidence | Design boundary, documented: run tables are the results and are checked transitively; engine folders are caches, checked (sealed list, output MD5s) when reused. Editing a cache after a run does not change the published results. |
| 8. MK | Owner's area (channel messages 18-19). |

## 11. Fifth review (2026-11-30)

A fifth review (`dndsr-runtime/codex_fix050e/review.md`, of `5ca821c` and `5b0b233`): example tables unchanged; further gaps, mostly in the recovery and ownership mechanisms added by sections 9-10. Corrections, with tests (fifth-review cases in `test-output-guarantees.R`):

| Review point | Correction |
|---|---|
| 1. Recovery trusted its backup | Backup sources must be reached without links; clean-up removes only what dndsR put in the backup and staging folders (`.remove_known()`), keeping anything else, with a warning. |
| 2. Engine seals | Links to folders are refused too; only files of the kinds dndsR and its engines write are sealed (`.engine_known()`), so files added during a run block the next use instead of being removed; lean clean-up removes only those (`.engine_remove()`). |
| 3. Reader during an interrupted publication | `.find_record()` refuses a file that a `<record>.pending` beside it (or whose journal) shows is being moved. |
| 4. Persisted aliases | Records keep input paths as given (`input_paths`) and where they led (`input_targets`); later steps check both. |
| 5. Journal install failure | Stops before anything moves, removing the marker. |
| 6. Preparation gene trees | The preparation snapshot includes the gene-tree folder's listing. |
| 7. Registry lock and ownership | The lock must be acquired (wait `dndsR.lock_wait`, default 30 s), never entered; the list must look like dndsR's (MD5s or "open") before anything is written. |
| 8. Executable identity | An external protein aligner found on PATH is identified by its bytes; codeml and HyPhy caches are keyed by the engine's MD5, not only its version. |
| 10. Preparation read before the snapshot | Analyses fingerprint the preparation's top-level files before reading them and compare after the snapshot. |
| 11. Interrupted runs blocked themselves | Logs, notices and provenance are listed as "open" while written; engine folders as "open" while used, then sealed; listings are not recursive (files are picked from those folders by name). |
| 12. Kept engine evidence | Unchanged: documented boundary (section 10). |
| 9. MK | Owner's area. |

## 12. Readers during another unit's publication (2026-12-04)

Found by CI: the container workflow at `0ac87fb` failed once in `test-threads.R`, "one worker and several give identical files". `term_enrichment`'s subject job was refused the annotated table ("is part of an output that is being written, or whose writing was interrupted (`<comparison>_query_term_enrichment_record.json.pending`)") while the query job, a different unit of the same folder, was publishing. The cause was identified from the log, independently of this repository's agents; it was confirmed here by reproducing it deterministically and fixed with tests (cases "a publication of another unit ...", "a record moved away ...", "an input that a pending ... is still refused" and "inputs are accepted while another unit ..." in `test-output-guarantees.R`).

| Window | Before | Now |
|---|---|---|
| A marker exists, its journal not yet | `.swap_in()` writes the marker, then the journal, then moves. `.find_record()` read a marker without a readable journal as moving every file in the folder, and refused the input. | `.pending_touches()`: with no journal, nothing is moving (every move, by the publication, its rollback or a later recovery, happens while the journal exists; recovery from a marker alone moves nothing), so the publication can touch only what its staging folder holds and what its previous record lists. The staging folder and record are read between two reads of the marker, and the journal is confirmed still absent; reads spanning two publications of the unit are made again. An unreadable or unsafe marker, a missing staging folder, or a journal with another token still refuses everything. |
| A sibling's record listed, then moved away before it is read | Read as a malformed record beside the input, and refused. | A record that no longer exists when read makes `.find_record()` check the folder again, markers first (up to 20 times, then refused as being written). A record present but unreadable is still malformed. |
| A sibling's record moved away and its successor moved in between the existence check and the read (found by CI on macOS at `21d5a9b`, in the continuous-writer test) | `.read_record()` checked that the record existed, then opened it by name: the open failed, the record was taken for malformed, and by then it existed again, so it was reported as a malformed record beside the input. | `.read_whole()` reads a record through one open file, so it is read whole (records are moved in whole) or found absent. A record that reads as absent or malformed is read once more; if it is absent or readable then, the folder is checked again; if it is malformed again, it is malformed. |

Unchanged: a file listed in a pending publication's journal, staged by it, or owned by its previous record is refused; recovery, locks, the journal, and the snapshot checked again before publishing are as before. Affected before the fix: any input in a folder where another unit published at the same time, which in dndsR's own commands means the query and subject jobs of `term_enrichment`, `go_enrichment`, `ipr_enrichment` (batch and single-table) and `covariate_enrichment`, and two such commands run at once on one folder. The other parallel commands publish one unit per folder at a time, or read inputs from folders no unit publishes into (`extract_cds` reads genomes). The failure stopped a run; it never let a wrong file through.
