# Output integrity: one record per unit of output, staged publication, and checks by later
# steps. Design: docs/dev/output-integrity-design.md. The rules are few:
#
# - A command writes each unit of output (for example one comparison's annotated table) inside
#   .publish_scope(). Writes go through .out(path), which, inside a scope, writes to a private
#   staging folder; nothing reaches the output folder until the unit is complete.
# - On success the previous outputs this step owns are moved aside, the new ones moved in, and a
#   record written last: every file the unit owns (with MD5), the inputs (MD5), the settings,
#   versions and counts. Any error rolls back to the previous outputs. A lock refuses a second
#   writer of the same unit.
# - A step owns exactly the files its previous record lists. Without a record (outputs of an
#   older dndsR), it owns only the files it is about to write, by name. Any other file in the way
#   is refused, never overwritten or deleted.
# - A later step checks its inputs against their records (.check_record()).

#' Version of each step's output format and meaning
#'
#' Increased when a change alters what a step writes for the same inputs, so that records made
#' before the change no longer match.
#' @keywords internal
.step_versions <- c(extract_cds = 2L, calculate_dnds = 2L, append_annotations = 2L, dnds_ideogram = 2L,
                    term_enrichment = 1L, go_enrichment = 1L, ipr_enrichment = 1L, covariate_enrichment = 1L,
                    dnds_summary = 1L, dnds_contrast = 2L, dnds_state_contrast = 1L, split_comparisons = 1L,
                    phylo_prepare = 2L, phylo_run = 1L, phylo_summarize = 1L)

.publish_state <- new.env(parent = emptyenv())

#' Where to write an output
#'
#' Inside [.publish_scope()], returns a path in the scope's staging folder and registers the
#' final path; otherwise returns `path` unchanged.
#' @param path Final path of the output.
#' @keywords internal
.out <- function(path) {
  s <- .publish_state$scope
  if (is.null(s)) return(path)
  rel <- .rel_in(path, s$dir)
  if (is.na(rel)) stop("Internal error: output ", path, " is outside ", s$dir, call. = FALSE)
  staged <- file.path(s$stage, rel)
  dir.create(dirname(staged), recursive = TRUE, showWarnings = FALSE)
  s$files <- unique(c(s$files, rel))
  staged
}

#' Where an output of the current scope is now: staged if not yet published
#' @keywords internal
.staged_or_final <- function(path) {
  s <- .publish_state$scope
  if (is.null(s)) return(path)
  rel <- .rel_in(path, s$dir)
  if (!is.na(rel) && rel %in% s$files) file.path(s$stage, rel) else path
}

#' Record counts (tested, retained, written ...) for the current scope's record
#' @keywords internal
.record_counts <- function(...) {
  s <- .publish_state$scope
  if (!is.null(s)) s$counts <- utils::modifyList(s$counts, list(...))
  invisible(NULL)
}

#' Path of `path` relative to `dir`, or NA if outside it
#' @keywords internal
.rel_in <- function(path, dir) {
  p <- .resolved_path(path)
  d <- .resolved_path(dir)
  if (!startsWith(p, paste0(d, "/"))) return(NA_character_)
  substring(p, nchar(d) + 2L)
}

#' Absolute, symlink-resolved form of a path that may not exist yet
#' @keywords internal
.resolved_path <- function(p) {
  if (!startsWith(p, "/")) p <- file.path(getwd(), p)
  parts <- character(0)
  q <- p
  while (!file.exists(q) && !identical(q, dirname(q))) {
    parts <- c(basename(q), parts)
    q <- dirname(q)
  }
  parts <- parts[parts != "."]
  if (!length(parts)) return(normalizePath(q))
  do.call(file.path, as.list(c(normalizePath(q), parts)))
}

#' A relative path that stays inside its folder
#' @keywords internal
.safe_rel <- function(x) {
  is.character(x) & !is.na(x) & nzchar(x) & !startsWith(x, "/") & !grepl("(^|/)\\.\\.(/|$)", x)
}

#' MD5 of files (NA for missing ones)
#' @keywords internal
.md5 <- function(paths) {
  paths <- as.character(paths)
  out <- rep(NA_character_, length(paths))
  ok <- !is.na(paths) & file.exists(paths) & !dir.exists(paths)
  out[ok] <- unname(tools::md5sum(paths[ok]))
  out
}

#' Read and validate a record; NULL if absent. Stops, changing nothing, if it is malformed.
#' @keywords internal
.read_record <- function(record_file) {
  if (!file.exists(record_file)) return(NULL)
  r <- tryCatch(jsonlite::read_json(record_file, simplifyVector = TRUE), error = function(e) NULL)
  bad <- is.null(r) || !is.list(r) || !is.character(r$step) || length(r$step) != 1L ||
    is.null(r$files) || !is.data.frame(r$files) || !all(c("path", "md5") %in% names(r$files)) ||
    !all(.safe_rel(r$files$path))
  if (isTRUE(bad) && is.list(r) && identical(r$files, list())) {
    r$files <- data.frame(path = character(0), md5 = character(0))
    bad <- !is.character(r$step) || length(r$step) != 1L
  }
  if (isTRUE(bad)) {
    stop("The output record ", record_file, " is malformed, so dndsR cannot tell which files it owns. ",
         "Nothing was changed. Remove the record and the outputs it described, or use a new output folder.", call. = FALSE)
  }
  r
}

#' Format of records; checks by later steps require this one
#' @keywords internal
.record_version <- 2L

#' The staging folder of the current output scope (engines that write to their working
#' directory run there, so what they write is published, owned and retired like any output)
#' @keywords internal
.stage_root <- function() {
  s <- .publish_state$scope
  if (is.null(s)) stop("Internal error: no output scope", call. = FALSE)
  s$stage
}

#' Whether `rel` inside `dir` is reached without leaving `dir` through a symbolic link
#'
#' `dir` is already resolved. The file itself may be a link (moving or removing a link never
#' touches its target); every folder on the way to it must be a real folder inside `dir`.
#' @keywords internal
.confined <- function(dir, rel) {
  p <- file.path(dir, rel)
  identical(.resolved_path(dirname(p)), dirname(p))
}

#' Whether an existing file is a table with exactly the header of a newly written one
#'
#' The positive identification of an output made by an older dndsR, which kept no record: a
#' tab-separated table whose header is the one this step writes.
#' @keywords internal
.same_table_header <- function(old, new) {
  first <- function(p) tryCatch(suppressWarnings(readLines(p, n = 1L, warn = FALSE)), error = function(e) character(0))
  a <- first(old); b <- first(new)
  length(a) == 1L && length(b) == 1L && grepl("\t", b, fixed = TRUE) && identical(a, b)
}

#' Stored form of an input path: relative to the record's folder when inside it, else absolute
#' @keywords internal
.stored_path <- function(path, dir) {
  if (is.na(path)) return(NA_character_)
  rel <- .rel_in(path, dir)
  if (is.na(rel)) .resolved_path(path) else rel
}

#' A stored input path as a path to read
#' @keywords internal
.input_path <- function(stored, record_dir) {
  if (is.null(stored) || is.na(stored)) return(NA_character_)
  if (startsWith(stored, "/")) stored else file.path(record_dir, stored)
}

#' The record that lists `path` as one of its files, or NULL
#'
#' Looks in the file's folder and the two above it (records sit beside or above their files).
#' A record that lists the file but is incomplete, or a malformed record in the file's own folder,
#' stops the run: a file dndsR made must not pass as an external input because its record is
#' damaged.
#' @keywords internal
.find_record <- function(path) {
  p <- .resolved_path(path)
  d <- dirname(p)
  for (level in 1:3) {
    for (rf in list.files(d, pattern = "_record\\.json$", full.names = TRUE)) {
      r <- tryCatch(.read_record(rf), error = function(e) NULL)
      if (is.null(r)) {
        if (level == 1L) stop("The output record ", rf, " beside ", path, " is malformed, so dndsR cannot tell whether it ",
                              "describes this file. Rerun the step that made it, or remove the record.", call. = FALSE)
        next
      }
      rel <- .rel_in(p, dirname(rf))
      if (is.na(rel) || !rel %in% r$files$path) next
      if (!identical(r$status, "complete")) {
        stop(path, " is listed by ", rf, ", which comes from an incomplete run. Rerun ", r$step, ".", call. = FALSE)
      }
      return(rf)
    }
    if (identical(dirname(d), d)) break
    d <- dirname(d)
  }
  NULL
}

#' Whether a path is a symbolic link (including a dangling one)
#' @keywords internal
.is_link <- function(p) {
  l <- Sys.readlink(p)   # "" for a file that is not a link, NA for one that does not exist
  !is.na(p) & !is.na(l) & nzchar(l)
}

#' Whether anything exists at a path (a file, a folder, or a link, even a dangling one)
#' @keywords internal
.exists_any <- function(p) file.exists(p) | .is_link(p)

#' Refuse to write an auxiliary file (log, notice, provenance) over something that is not dndsR's
#'
#' Auxiliary files are written beside outputs but outside a unit's publication. A path that is a
#' symbolic link, or an existing file that `ours` does not identify as an earlier one of the same
#' kind, stops the run, changing nothing.
#' @param ours Function of a path: TRUE if the existing file is dndsR's.
#' @return `path`, invisibly.
#' @keywords internal
.aux_target <- function(path, ours) {
  if (.is_link(path)) {
    stop("dndsR will not write ", path, ": it is a symbolic link. Nothing was changed; remove the link.", call. = FALSE)
  }
  if (file.exists(path) && (dir.exists(path) || !isTRUE(tryCatch(ours(path), error = function(e) FALSE)))) {
    stop("dndsR would overwrite ", path, ", which it cannot identify as its own. Nothing was changed. Move it, or use ",
         "another output folder.", call. = FALSE)
  }
  invisible(path)
}

#' Whether a file is a JSON object with the given top-level fields (identifies dndsR's JSON files)
#' @keywords internal
.json_has <- function(path, fields) {
  x <- tryCatch(jsonlite::read_json(path), error = function(e) NULL)
  is.list(x) && all(fields %in% names(x))
}

#' Check that a record's inputs are still what it used, through every upstream record
#'
#' Each recorded input must exist with its recorded MD5; an input that was itself a dndsR output
#' must still be listed, unchanged, by a complete record of the producing step recorded for it,
#' with the current format and step version, whose own inputs are checked the same way. Stops with
#' what to rerun. Every file checked, records included, is added to `seen$files` (path -> MD5), the
#' snapshot that publication checks again.
#' @param r A record; `record_file` its path; `what` the file it is checked for (for messages).
#' @keywords internal
.verify_upstream <- function(r, record_file, what, seen = .new_snapshot()) {
  if (!is.null(seen$records[[record_file]])) return(invisible(TRUE))
  seen$records[[record_file]] <- TRUE
  seen$files[[record_file]] <- .md5(record_file)
  base <- dirname(record_file)
  for (k in names(r$inputs)) {
    md5 <- r$inputs[[k]]
    if (is.null(md5) || is.na(md5)) next
    p <- .input_path(r$input_paths[[k]], base)
    now <- .md5(p)
    if (is.na(now)) {
      stop(what, " was made by ", r$step, " from ", p, " (", gsub("_", " ", k), "), which no longer exists. ",
           "Rerun ", r$step, " and the steps after it.", call. = FALSE)
    }
    if (!identical(now, md5)) {
      stop(what, " was made by ", r$step, " from ", p, " (", gsub("_", " ", k), "), which has changed since. ",
           "Rerun ", r$step, " and the steps after it.", call. = FALSE)
    }
    seen$files[[p]] <- now
    up <- r$input_records[[k]]
    if (!is.null(up) && !is.na(up)) {
      rf <- .input_path(up, base)
      rr <- tryCatch(.read_record(rf), error = function(e) NULL)
      rel <- .rel_in(p, dirname(rf))
      i <- if (is.null(rr)) NA_integer_ else match(rel, rr$files$path)
      if (is.null(rr) || !identical(rr$status, "complete") || is.na(i) || !identical(rr$files$md5[i], md5)) {
        stop(what, " depends on ", p, ", whose output record (", rf, ") is missing, incomplete or no longer lists it. ",
             "Rerun the step that makes it and the steps after it.", call. = FALSE)
      }
      want <- r$input_steps[[k]]
      if (!is.null(want) && !identical(rr$step, want)) {
        stop(what, " depends on ", p, ", which was made by ", want, ", but its record now names ", rr$step, ". ",
             "Rerun ", want, " and the steps after it.", call. = FALSE)
      }
      .check_current_format(rr, rf, p)
      .verify_upstream(rr, rf, p, seen)
    }
  }
  invisible(TRUE)
}

#' An empty snapshot of checked dependencies
#' @keywords internal
.new_snapshot <- function() {
  e <- new.env(parent = emptyenv())
  e$files <- list(); e$records <- list()
  e
}

#' Identify and check a unit's inputs before they are read
#'
#' Each input must exist. An input dndsR made must match its record, which is checked through
#' every upstream record back to the genomes ([.verify_upstream()]). Returns what publication
#' records (MD5s, input records and their steps) and the snapshot of every file checked, which
#' [.publish_scope()] checks again before publishing. Take it before the inputs are first read.
#' @param inputs Named character vector of input files (NA for an absent optional one).
#' @keywords internal
.snapshot_inputs <- function(inputs = character(0)) {
  inputs <- inputs[!is.na(inputs)]
  md5 <- .md5(unname(inputs))
  missing_in <- names(inputs)[is.na(md5)]
  if (length(missing_in)) stop("Input not found: ", paste(inputs[missing_in], collapse = ", "), call. = FALSE)
  names(md5) <- names(inputs)
  seen <- .new_snapshot()
  input_records <- list(); input_steps <- list()
  for (k in names(inputs)) {
    seen$files[[.resolved_path(inputs[[k]])]] <- md5[[k]]
    rf <- .find_record(inputs[[k]])
    if (is.null(rf)) next
    rr <- .read_record(rf)
    i <- match(.rel_in(inputs[[k]], dirname(rf)), rr$files$path)
    if (!identical(rr$files$md5[i], md5[[k]])) {
      stop(inputs[[k]], " has changed since ", rr$step, " wrote it. Rerun ", rr$step, " and the steps after it.", call. = FALSE)
    }
    .check_current_format(rr, rf, inputs[[k]])
    .verify_upstream(rr, rf, inputs[[k]], seen)
    input_records[[k]] <- rf
    input_steps[[k]] <- rr$step
  }
  list(inputs = inputs, md5 = md5, input_records = input_records, input_steps = input_steps, files = seen$files)
}

#' Stop unless a record has the current format and its step's current version
#' @keywords internal
.check_current_format <- function(r, record_file, what) {
  if (!identical(as.integer(r$record_version), .record_version) ||
      !identical(as.integer(r$step_version), unname(.step_versions[r$step]))) {
    stop(what, " was made by an earlier version of dndsR's ", r$step, " (", basename(record_file), "), whose outputs ",
         "can differ. Rerun ", r$step, " and the steps after it.", call. = FALSE)
  }
  invisible(TRUE)
}

#' Take an output lock (an exclusive directory), or stop
#' @keywords internal
.take_lock <- function(lock) {
  if (!dir.create(lock, showWarnings = FALSE)) {
    stop("Another dndsR process is writing these outputs (", lock, "). If none is running, an earlier run was ",
         "interrupted: remove that folder and run again.", call. = FALSE)
  }
  writeLines(c(Sys.info()[["nodename"]], as.character(Sys.getpid())), file.path(lock, "owner"))
  invisible(lock)
}

#' Hold the lock of a unit of output while `expr` runs
#'
#' For engines that write their own working folders (reusable fits) before the unit's tables are
#' published with [.publish_scope()] inside `expr`: a second writer of the same run is refused
#' for the whole time, not only during publication.
#' @keywords internal
.with_output_lock <- function(dir, record_file, expr) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  lock <- paste0(file.path(.resolved_path(dir), basename(record_file)), ".lock")
  .take_lock(lock)
  held <- .publish_state$held
  .publish_state$held <- c(held, lock)
  on.exit({ .publish_state$held <- held; unlink(lock, recursive = TRUE) }, add = TRUE)
  force(expr)
}

#' Run one unit of output work and publish its outputs atomically, with a record
#'
#' @param dir Output folder of the unit; every output must be inside it.
#' @param record_file The unit's record, in `dir`.
#' @param step Step name (a name in `.step_versions`).
#' @param inputs Named character vector of the files the work reads (NA for an absent optional
#'   one), checked by [.snapshot_inputs()] before the work.
#' @param snapshot The result of [.snapshot_inputs()], when the caller read inputs before the
#'   scope began: take it before the first read. Otherwise it is taken from `inputs` here.
#' @param settings Named list of the result-affecting settings, after validation.
#' @param expr The work. It writes outputs through [.out()]; its value is returned.
#' @param identities Named list of further identities to record (for example genome and
#'   annotation MD5s carried from upstream records, tool versions).
#' @param legacy File names (relative to `dir`) of this step's outputs that an older dndsR wrote,
#'   which may be retired, without a record, only when `identify` accepts each one.
#' @param identify Optional function of a path: TRUE if that existing file is positively an
#'   output of this step made by an older dndsR (for outputs that are not tables; a table is
#'   identified by having exactly the header the step writes now).
#' @param last Outputs to move into place after all others (for example a manifest that
#'   readers use to find the rest).
#' @details Before publishing, every file of the snapshot (inputs, upstream inputs and records)
#'   must still have its MD5; otherwise nothing is published. A file in the way of an output is
#'   replaced, or a file retired, only if it is this unit's: listed by its previous record (of the
#'   same step) and unchanged since, or, without a record, positively identified one by one. No
#'   path is written or removed through a symbolic link.
#' @keywords internal
.publish_scope <- function(dir, record_file, step, inputs = character(0), settings = list(), expr,
                           identities = list(), legacy = character(0), last = character(0), identify = NULL,
                           snapshot = NULL) {
  if (!is.null(.publish_state$scope)) stop("Internal error: nested output scopes", call. = FALSE)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  dir <- .resolved_path(dir)
  record_file <- file.path(dir, basename(record_file))
  lock <- paste0(record_file, ".lock")
  # The caller may already hold the lock, around engine work that precedes publication.
  own_lock <- !lock %in% .publish_state$held
  if (own_lock) .take_lock(lock)
  if (own_lock) on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  if (.is_link(record_file) || dir.exists(record_file)) {
    stop("The output record ", record_file, " is a symbolic link or a folder. Nothing was changed.", call. = FALSE)
  }
  .recover_interrupted(dir, record_file)
  # A private staging folder that did not exist before (never a folder of the user's).
  stage <- tempfile(paste0(".staging-", basename(record_file), "-", Sys.getpid(), "-"), tmpdir = dir)
  if (!dir.create(stage)) stop("Could not create a staging folder in ", dir, call. = FALSE)
  scope <- new.env(parent = emptyenv())
  scope$dir <- dir; scope$stage <- stage; scope$files <- character(0); scope$counts <- list()
  on.exit({
    .publish_state$scope <- NULL
    unlink(stage, recursive = TRUE)
  }, add = TRUE)
  # Read the previous record first: a malformed one, or one of another step, stops the run before anything changes.
  prev <- .read_record(record_file)
  if (!is.null(prev) && !identical(prev$step, step)) {
    stop("The output record ", record_file, " belongs to ", prev$step, ", not ", step, ". Nothing was changed; ",
         "use another output folder.", call. = FALSE)
  }
  if (is.null(snapshot)) snapshot <- .snapshot_inputs(inputs)
  # A session's first random numbers are seeded now, so that the state used is the state recorded.
  # (One draw seeds it; runif(0) does not.)
  if (!exists(".Random.seed", envir = globalenv())) stats::runif(1)
  rng <- list(kind = RNGkind(), state_md5 = .string_md5(get(".Random.seed", envir = globalenv())))
  .publish_state$scope <- scope
  value <- force(expr)
  .publish_state$scope <- NULL
  # Inputs, upstream inputs or records that changed while the work ran make its results of unknown origin.
  paths <- as.character(names(snapshot$files))
  now <- .md5(paths)
  changed <- paths[is.na(now) | now != unlist(snapshot$files, use.names = FALSE)]
  if (length(changed)) {
    stop("Input(s) changed while ", step, " was running (", paste(utils::head(changed, 3), collapse = ", "),
         if (length(changed) > 3) ", ...", "). Nothing was published; run again once they are stable.", call. = FALSE)
  }
  # Everything in the staging folder, including what forked worker processes wrote there.
  new <- sort(list.files(stage, recursive = TRUE, all.files = TRUE), method = "radix")
  new <- c(setdiff(new, last), intersect(last, new))
  if (basename(record_file) %in% new) stop("Internal error: an output has the record's name ", basename(record_file), call. = FALSE)
  present <- function(f) .exists_any(file.path(dir, f))
  ours_now <- function(f) {
    # A recorded file is still ours only if it is the same file: not a link, and unchanged.
    p <- file.path(dir, f)
    !.is_link(p) && !dir.exists(p) && identical(.md5(p), prev$files$md5[match(f, prev$files$path)])
  }
  identified <- function(f) {
    p <- file.path(dir, f)
    if (.is_link(p) || dir.exists(p)) return(FALSE)
    staged <- file.path(stage, f)
    (file.exists(staged) && .same_table_header(p, staged)) || (is.function(identify) && isTRUE(identify(p)))
  }
  candidates <- if (is.null(prev)) union(new, legacy) else union(prev$files$path, new)
  candidates <- candidates[vapply(candidates, present, logical(1))]
  # Every path to write, and every recorded path, must stay inside the folder (no link on the way).
  outside <- unique(c(new, candidates))
  outside <- outside[!vapply(outside, function(f) .confined(dir, f), logical(1))]
  if (length(outside)) {
    stop("dndsR will not write or remove ", paste(utils::head(outside, 3), collapse = ", "), if (length(outside) > 3) ", ...",
         " in ", dir, ": the path now leads outside the output folder through a symbolic link. Nothing was changed.", call. = FALSE)
  }
  owned <- candidates[vapply(candidates, function(f) if (is.null(prev)) identified(f) else (f %in% prev$files$path && ours_now(f)), logical(1))]
  outside <- unique(c(new, owned))
  outside <- outside[!vapply(outside, function(f) .confined(dir, f), logical(1))]
  if (length(outside)) {
    stop("dndsR will not write or remove ", paste(utils::head(outside, 3), collapse = ", "), if (length(outside) > 3) ", ...",
         " in ", dir, ": the path now leads outside the output folder through a symbolic link. Nothing was changed.", call. = FALSE)
  }
  in_way <- new[vapply(new, present, logical(1)) & !(new %in% owned)]
  if (length(in_way)) {
    stop("dndsR would replace ", length(in_way), " file(s) it cannot identify as its own earlier outputs (",
         paste(utils::head(in_way, 3), collapse = ", "), if (length(in_way) > 3) ", ...", ") in ", dir,
         ". Nothing was changed. Move them, or use another output folder.", call. = FALSE)
  }
  kept <- if (is.null(prev)) character(0) else setdiff(prev$files$path[vapply(prev$files$path, present, logical(1))], owned)
  if (length(kept)) {
    warning("Left in place ", length(kept), " file(s) that ", step, " wrote earlier but that have been changed or replaced since (",
            paste(utils::head(kept, 3), collapse = ", "), if (length(kept) > 3) ", ...", "); they are no longer dndsR outputs.", call. = FALSE)
  }
  record <- list(
    step = step, step_version = unname(.step_versions[step]), record_version = .record_version, status = "complete",
    dndsR = as.character(utils::packageVersion("dndsR")), written = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    inputs = as.list(snapshot$md5),
    input_paths = as.list(stats::setNames(vapply(snapshot$inputs, .stored_path, "", dir = dir), names(snapshot$inputs))),
    input_records = lapply(snapshot$input_records, .stored_path, dir = dir), input_steps = snapshot$input_steps, rng = rng,
    identities = identities, settings = settings, counts = scope$counts,
    files = data.frame(path = new, md5 = .md5(file.path(stage, new)), stringsAsFactors = FALSE)
  )
  .swap_in(dir, stage, record_file, owned, new, record)
  value
}

#' Retire a unit's outputs: publish an empty generation whose record gives the reason
#'
#' For a unit that the current invocation no longer produces (for example an automatic contrast
#' now skipped), so that its earlier outputs do not remain looking current. Does nothing if the
#' unit has no record.
#' @keywords internal
.retire_unit <- function(dir, record_file, step, reason) {
  if (!file.exists(record_file)) return(invisible(FALSE))
  .publish_scope(dir = dir, record_file = record_file, step = step, settings = list(),
                 expr = .record_counts(status = reason))
  invisible(TRUE)
}

#' Replace owned outputs with staged ones, record last; roll back on any error
#'
#' A journal in the backup folder lists what is moved, so that a run killed part-way is undone by
#' the next run of the same unit ([.recover_interrupted()]).
#' @keywords internal
.swap_in <- function(dir, stage, record_file, old, new, record) {
  backup <- paste0(stage, ".previous")
  if (!dir.create(backup)) stop("Could not create ", backup, call. = FALSE)
  moved_old <- character(0); moved_new <- character(0)
  had_record <- file.exists(record_file)
  new_md5 <- .md5(file.path(stage, new))
  writeLines(jsonlite::toJSON(list(old = old, new = new, new_md5 = new_md5, had_record = had_record), auto_unbox = FALSE),
             file.path(backup, ".journal"))
  move <- function(from, to) {
    dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE)
    if (!file.rename(from, to)) stop("Could not move ", from, " to ", to, call. = FALSE)
  }
  ok <- FALSE
  tryCatch({
    if (had_record) move(record_file, file.path(backup, ".record"))
    for (f in old) { move(file.path(dir, f), file.path(backup, "files", f)); moved_old <- c(moved_old, f) }
    for (f in new) { move(file.path(stage, f), file.path(dir, f)); moved_new <- c(moved_new, f) }
    # The record is written in the staging folder (never through a path in the output folder), then moved.
    tmp <- file.path(stage, ".record.tmp")
    writeLines(jsonlite::toJSON(record, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null"), tmp)
    move(tmp, record_file)
    ok <- TRUE
  }, error = function(e) {
    for (f in moved_new) unlink(file.path(dir, f))
    for (f in moved_old) try(move(file.path(backup, "files", f), file.path(dir, f)), silent = TRUE)
    if (had_record) try(move(file.path(backup, ".record"), record_file), silent = TRUE)
    # The backup goes only once everything in it is back; otherwise the next run recovers from it.
    if (!length(list.files(file.path(backup, "files"), recursive = TRUE, all.files = TRUE)) && !file.exists(file.path(backup, ".record"))) {
      unlink(backup, recursive = TRUE)
    }
    stop("Publishing outputs in ", dir, " failed (", conditionMessage(e), "); the previous outputs were restored.", call. = FALSE)
  })
  if (ok) unlink(backup, recursive = TRUE)
  # Empty folders left by retired outputs are removed.
  for (d in unique(dirname(old[dirname(old) != "."]))) {
    p <- file.path(dir, d)
    if (dir.exists(p) && !.is_link(p) && !length(list.files(p, all.files = TRUE, no.. = TRUE))) unlink(p, recursive = TRUE)
  }
  invisible(TRUE)
}

#' Undo a publication that was killed part-way (power loss, SIGKILL), from its journal
#'
#' Runs with the unit's lock held. New files moved in (identified by their MD5 in the journal)
#' are removed, the previous files and record moved back, and the leftover folders removed.
#' @keywords internal
.recover_interrupted <- function(dir, record_file) {
  prefix <- paste0(".staging-", basename(record_file), "-")
  cand <- list.files(dir, all.files = TRUE, no.. = TRUE)
  cand <- cand[startsWith(cand, prefix) & endsWith(cand, ".previous")]
  for (b in file.path(dir, cand)) {
    jf <- file.path(b, ".journal")
    if (!dir.exists(b) || .is_link(b) || !file.exists(jf)) next
    j <- jsonlite::read_json(jf, simplifyVector = TRUE)
    new <- as.character(unlist(j$new)); new_md5 <- as.character(unlist(j$new_md5))
    for (k in seq_along(new)) {
      p <- file.path(dir, new[k])
      if (!.is_link(p) && identical(.md5(p), new_md5[k])) unlink(p)
    }
    for (f in as.character(unlist(j$old))) {
      from <- file.path(b, "files", f); to <- file.path(dir, f)
      if (file.exists(from) && !.exists_any(to)) { dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE); file.rename(from, to) }
    }
    if (file.exists(file.path(b, ".record")) && !.exists_any(record_file)) file.rename(file.path(b, ".record"), record_file)
    message("Recovered the previous outputs of ", basename(record_file), " from an interrupted run.")
    unlink(c(b, sub("\\.previous$", "", b)), recursive = TRUE)
  }
  invisible(TRUE)
}

#' Check a file against the record of the step that wrote it
#'
#' Stops, naming what to rerun, unless the record exists, is complete, has the current format and
#' step version, lists the file at its path, and the file still has the recorded MD5; then checks
#' every upstream input and record the same way ([.verify_upstream()]). With `expect`, also checks
#' recorded input or identity MD5s (for example the genomes the comparison file names now).
#' @param file The file to use.
#' @param record_file Its step's record.
#' @param rerun What to tell the user to rerun.
#' @param expect Named character vector: recorded input name -> MD5 it must have.
#' @param step The step that must have written it (NULL: any).
#' @return The record (invisibly).
#' @keywords internal
.check_record <- function(file, record_file, rerun, expect = character(0), step = NULL) {
  fail <- function(why) stop(file, " ", why, ". Rerun ", rerun, ".", call. = FALSE)
  if (!file.exists(file)) fail("does not exist")
  if (!file.exists(record_file)) fail(paste0("has no output record (", basename(record_file), "): it was made by an older dndsR or by hand, so what made it cannot be checked"))
  r <- .read_record(record_file)
  if (!identical(r$status, "complete")) fail("comes from an incomplete run")
  if (!is.null(step) && !identical(r$step, step)) fail(paste0("has a record of ", r$step, ", not of ", step))
  i <- match(.rel_in(file, dirname(record_file)), r$files$path)
  if (is.na(i)) fail(paste("is not listed in", basename(record_file)))
  if (!identical(.md5(file), r$files$md5[i])) fail("has changed since dndsR wrote it")
  .check_current_format(r, record_file, file)
  .verify_upstream(r, record_file, file)
  for (k in names(expect)) {
    known <- c(unlist(r$inputs), unlist(r$identities))
    if (!k %in% names(known)) fail(paste0("has a record that does not say which ", gsub("_", " ", k), " it came from"))
    if (!identical(unname(known[[k]]), unname(expect[[k]]))) {
      fail(paste0("was made from a different ", gsub("_", " ", k), " than the one now given"))
    }
  }
  invisible(r)
}

#' MD5 of a string
#' @keywords internal
.string_md5 <- function(x) {
  f <- tempfile()
  on.exit(unlink(f))
  writeLines(as.character(x), f, useBytes = TRUE)
  unname(tools::md5sum(f))
}

#' Identities of the software behind a dN/dS result
#' @keywords internal
.dnds_tool_identity <- function(args, kaks = NULL) {
  ver <- function(pkg) if (requireNamespace(pkg, quietly = TRUE)) as.character(utils::packageVersion(pkg)) else NA_character_
  first_line <- function(bin, arg) {
    out <- tryCatch(suppressWarnings(system2(bin, arg, stdout = TRUE, stderr = TRUE)), error = function(e) character(0))
    if (length(out)) out[1] else NA_character_
  }
  aligner <- if (is.null(args$aligner)) "diamond" else as.character(args$aligner)
  # The executable actually used: the configured path (a file, or a folder holding it), else PATH's.
  prog <- if (identical(aligner, "diamond")) "diamond" else "blastp"
  bin <- if (!is.null(args$aligner_path) && nzchar(args$aligner_path)) {
    p <- path.expand(as.character(args$aligner_path))
    if (dir.exists(p)) file.path(p, prog) else p
  } else unname(Sys.which(prog))
  # Further executables orthologr may be pointed at; identified by their bytes.
  paths <- args[intersect(c("aa_aln_path", "kaks_calc_path", "ortho_path", "cdd.path"), names(args))]
  paths <- paths[!vapply(paths, is.null, logical(1))]
  list(orthologr = ver("orthologr"), biostrings = ver("Biostrings"), pwalign = ver("pwalign"),
       aligner = aligner, aligner_bin = if (nzchar(bin)) bin else NA_character_,
       aligner_bin_md5 = if (nzchar(bin)) .md5(bin) else NA_character_,
       aligner_version = if (nzchar(bin)) first_line(bin, if (identical(aligner, "diamond")) "version" else "-version") else NA_character_,
       other_tools = lapply(paths, function(p) {
         p <- path.expand(as.character(p))
         if (dir.exists(p)) {
           # A folder of executables: every file in it, by name and MD5.
           f <- sort(list.files(p, full.names = TRUE), method = "radix"); f <- f[!dir.exists(f)]
           stats::setNames(as.list(.md5(f)), basename(f))
         } else if (file.exists(p)) .md5(p) else p
       }),
       kaks_calculator = if (is.null(kaks)) NA_character_ else as.character(kaks$version))
}

#' The settings that identify a dN/dS result, canonically: every `orthologr::dNdS()` argument with
#' its effective value (defaults filled in), in name order
#' @keywords internal
.dnds_key_settings <- function(args, dnds_method) {
  f <- formals(orthologr::dNdS)
  for (n in setdiff(names(f), names(args))) {
    if (identical(f[[n]], quote(expr = ))) next
    d <- f[[n]]
    if (is.null(d) || is.atomic(d)) args[n] <- list(d)
  }
  drop <- c("query_file", "subject_file", "comp_cores", "quiet", "print_citation", "clean_folders")
  s <- c(list(dnds_method = dnds_method), args[setdiff(names(args), drop)])
  # Logical-like options orthologr reads as yes/no are stored as plain logicals.
  for (n in intersect(c("store_locally", "delete_corrupt_cds"), names(s))) s[[n]] <- isTRUE(as.logical(s[[n]]))
  s[sort(names(s), method = "radix")]
}

#' Why an existing dN/dS table cannot be reused, or NULL if its record matches exactly
#' @keywords internal
.dnds_reuse_problem <- function(record_file, out_tsv, key, inputs, settings, identities) {
  if (!file.exists(record_file)) {
    return(paste0("it has no output record (", basename(record_file), "): it was made by an older dndsR, or its run ",
                  "did not finish, so what produced it cannot be checked"))
  }
  r <- tryCatch(.read_record(record_file), error = function(e) NULL)
  if (is.null(r) || !identical(r$status, "complete")) return("its output record is malformed or incomplete")
  if (!identical(as.integer(r$record_version), .record_version)) return("its record was written by an earlier version of dndsR")
  if (!.rel_in(out_tsv, dirname(record_file)) %in% r$files$path) return("its record does not list the table")
  # Every file the record lists (table, provenance, flags, kept alignments) must be as written.
  now_md5 <- .md5(file.path(dirname(record_file), r$files$path))
  bad <- r$files$path[is.na(now_md5) | now_md5 != r$files$md5]
  if (length(bad)) return(paste0("its output(s) ", paste(utils::head(bad, 3), collapse = ", "), " are missing or have changed since dndsR wrote them"))
  if (identical(r$identities$key, key)) return(NULL)
  now <- .md5(unname(inputs))
  was <- unlist(r$inputs)[names(inputs)]
  changed <- names(inputs)[is.na(was) | was != now]
  if (length(changed)) return(paste0("its ", paste(gsub("_", " ", changed), collapse = " and "), " sequences have changed"))
  same <- function(a, b) identical(as.character(jsonlite::toJSON(a, auto_unbox = TRUE, digits = NA, null = "null")),
                                   as.character(jsonlite::toJSON(b, auto_unbox = TRUE, digits = NA, null = "null")))
  diff_set <- names(settings)[!vapply(names(settings), function(k) same(settings[[k]], r$settings[[k]]), logical(1))]
  diff_set <- union(diff_set, setdiff(names(r$settings), names(settings)))
  if (length(diff_set)) return(paste0("it was made with different settings (", paste(diff_set, collapse = ", "), ")"))
  diff_id <- names(identities)[!vapply(names(identities), function(k) same(identities[[k]], r$identities[[k]]), logical(1))]
  if (length(diff_id)) return(paste0("it was made from different genomes, annotations or software (", paste(diff_id, collapse = ", "), ")"))
  "its record does not match the current request"
}

#' Withdraw an output of the current scope (a working file that is not to be kept)
#' @keywords internal
.drop_output <- function(path) {
  sc <- .publish_state$scope
  if (is.null(sc)) { unlink(path); return(invisible(NULL)) }
  rel <- .rel_in(path, sc$dir)
  unlink(file.path(sc$stage, rel))
  sc$files <- setdiff(sc$files, rel)
  invisible(NULL)
}

#' The record of a dndsR table in a comparison folder (annotated or raw dN/dS)
#' @keywords internal
.record_of_table <- function(path, comp_dir, comp) {
  if (identical(basename(path), paste0(comp, "_dnds.tsv"))) return(file.path(comp_dir, paste0(comp, "_dnds_record.json")))
  .record_path_for(path)
}

#' The record beside a single output file: its name without extension, plus `_record.json`
#' @keywords internal
.record_path_for <- function(path) {
  rec <- file.path(dirname(path), paste0(sub("\\.[^./]*$", "", basename(path)), "_record.json"))
  if (identical(rec, path) || grepl("_record\\.json$", basename(path))) {
    stop("An output file name cannot end in _record.json (", path, "): dndsR names its output records that way.", call. = FALSE)
  }
  rec
}

#' MD5s of the genomes and annotations a comparison-file row names now
#'
#' For checks by later steps: a table is used only if its records name these same files' bytes.
#' @keywords internal
.genome_expect <- function(df, i) {
  out <- character(0)
  for (k in c("query_fasta", "query_gff", "subject_fasta", "subject_gff")) {
    if (!k %in% names(df)) next
    v <- as.character(df[[k]][i])
    if (is.na(v) || !nzchar(v)) next
    # The comparison must name the files the results came from: one that does not exist cannot be checked.
    if (!file.exists(v)) {
      stop("The comparison file names ", v, " (", gsub("_", " ", k), ") for ", df[[1]][i], ", which does not exist, so the ",
           "results cannot be checked against it. Correct the comparison file.", call. = FALSE)
    }
    out[[k]] <- .md5(v)
  }
  out
}

#' Identity of the GO resources behind an enrichment (results depend on the installed GO.db)
#' @keywords internal
.go_identity <- function() {
  ver <- function(pkg) if (requireNamespace(pkg, quietly = TRUE)) as.character(utils::packageVersion(pkg)) else NA_character_
  db <- tryCatch(as.character(GO.db::GO_dbInfo()$value[GO.db::GO_dbInfo()$name == "GOSOURCEDATE"]), error = function(e) NA_character_)
  list(topGO = ver("topGO"), GO.db = ver("GO.db"), GO_source_date = if (length(db)) db[1] else NA_character_,
       AnnotationDbi = ver("AnnotationDbi"))
}

#' Input paths, with NA for those that do not exist (optional inputs a step may skip)
#' @keywords internal
.existing <- function(x) {
  x[is.na(x) | !nzchar(x) | !file.exists(x)] <- NA_character_
  x
}

#' Identity of a data frame given as a setting (its content, not just "a data frame")
#' @keywords internal
.data_identity <- function(x) paste0("data frame, MD5 of content ", .string_md5(jsonlite::toJSON(x, digits = NA, dataframe = "columns")))

#' Every argument of a command that can affect its results, after validation, for its record
#'
#' Taken from the command's own environment, so defaults and validated values are what is
#' recorded. Data frames are recorded by content, expressions and functions as text.
#' @param fun The command; `env` its evaluation environment; `exclude` arguments that only say
#'   where inputs and outputs are or how fast to run.
#' @keywords internal
.settings_from_formals <- function(fun, env, exclude = c("comparison_file", "output_dir", "dnds_annot_file", "verbose", "threads")) {
  nm <- setdiff(names(formals(fun)), c(exclude, "..."))
  out <- lapply(stats::setNames(nm, nm), function(n) {
    v <- tryCatch(get(n, envir = env), error = function(e) NULL)
    if (is.data.frame(v)) .data_identity(v)
    else if (is.function(v)) paste(deparse(v), collapse = " ")
    else if (is.language(v)) paste(deparse(v), collapse = " ")
    else if (is.list(v)) lapply(v, function(x) if (is.atomic(x) || is.null(x)) x else paste(deparse(x), collapse = " "))
    else v
  })
  dots <- tryCatch(eval(quote(list(...)), env), error = function(e) list())
  if (length(dots)) out$extra <- lapply(dots, function(x) if (is.atomic(x) || is.null(x)) x else paste(deparse(x), collapse = " "))
  out
}
