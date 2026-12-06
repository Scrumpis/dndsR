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

#' Whether paths are absolute, on any platform: Unix, Windows drive letter (either slash) or UNC
#' @keywords internal
.is_abs_path <- function(x) grepl("^(/|\\\\|[A-Za-z]:[/\\\\])", x)

#' Absolute, symlink-resolved form of a path that may not exist yet
#' @keywords internal
.resolved_path <- function(p) {
  if (!.is_abs_path(p)) p <- file.path(getwd(), p)
  parts <- character(0)
  q <- p
  while (!file.exists(q) && !identical(q, dirname(q))) {
    parts <- c(basename(q), parts)
    q <- dirname(q)
  }
  parts <- parts[parts != "."]
  if (!length(parts)) return(normalizePath(q, winslash = "/"))
  do.call(file.path, as.list(c(normalizePath(q, winslash = "/"), parts)))
}

#' Where an input leads, stored like its path: relative when it resolves inside the output folder
#' (so a copied or moved folder still matches), otherwise absolute
#' @keywords internal
.stored_target <- function(x, dir) {
  t <- .resolved_path(x); root <- .resolved_path(dir)
  if (startsWith(t, paste0(root, "/"))) substring(t, nchar(root) + 2L) else t
}

#' A relative path that stays inside its folder
#' @keywords internal
.safe_rel <- function(x) {
  is.character(x) & !is.na(x) & nzchar(x) & !.is_abs_path(x) & !grepl("(^|[/\\\\])\\.\\.([/\\\\]|$)", x)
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
#'
#' The record is read through one open file, so a record that another publication replaces at the
#' same moment (records are moved in whole) is read whole or found absent, never taken for malformed.
#' @keywords internal
.read_record <- function(record_file) {
  txt <- .read_whole(record_file)
  if (is.null(txt)) return(NULL)
  r <- tryCatch(jsonlite::parse_json(txt, simplifyVector = TRUE), error = function(e) NULL)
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

#' A file's whole text, read through one open file; NULL if it cannot be opened (absent)
#'
#' Before 0.5.0, records were read by name after a check that they existed, so a record moved away
#' between the two was reported as malformed.
#' @keywords internal
.read_whole <- function(path) {
  if (dir.exists(path)) return("")   # not a record: read as malformed
  con <- tryCatch(suppressWarnings(file(path, open = "rb")), error = function(e) NULL)
  if (is.null(con)) return(NULL)
  on.exit(close(con))
  chunks <- list()
  repeat {
    b <- tryCatch(readBin(con, "raw", 1048576L), error = function(e) raw(0))
    if (!length(b)) break
    chunks[[length(chunks) + 1L]] <- b
  }
  if (!length(chunks)) return("")
  x <- rawToChar(do.call(c, chunks))
  Encoding(x) <- "UTF-8"
  x
}

#' Format of records; checks by later steps require this one
#' @keywords internal
.record_version <- 3L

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

#' Stored form of an input path: relative to the record's folder when inside it, else absolute
#' @keywords internal
.stored_path <- function(path, dir) {
  if (is.na(path)) return(NA_character_)
  rel <- .rel_in(path, dir)
  # Outside the unit's folder: the path as given (made absolute), not where a link leads; where it
  # led is recorded separately (`input_targets`) and checked by later steps.
  if (is.na(rel)) { if (.is_abs_path(path)) path else file.path(getwd(), path) } else rel
}

#' A stored input path as a path to read
#' @keywords internal
.input_path <- function(stored, record_dir) {
  if (is.null(stored) || is.na(stored)) return(NA_character_)
  if (.is_abs_path(stored)) stored else file.path(record_dir, stored)
}

#' The record that lists `path` as one of its files, or NULL
#'
#' Looks in the file's folder and the two above it (records sit beside or above their files).
#' A record that lists the file but is incomplete, or a malformed record in the file's own folder,
#' stops the run: a file dndsR made must not pass as an external input because its record is
#' damaged. Returns `list(file, record)`. Records already read for this snapshot are not read again.
#' @keywords internal
.find_record <- function(path, seen = .new_snapshot()) {
  p <- .resolved_path(path)
  d <- dirname(p)
  being_written <- function(pf) {
    stop(path, " is part of an output that is being written, or whose writing was interrupted (", basename(pf), "). ",
         "Wait for it, or run the step that writes it again, then use it.", call. = FALSE)
  }
  for (level in 1:3) {
    # A record listed but gone, or replaced, when read was moved by a publication that began meanwhile
    # (another unit of this folder, publishing at the same time): the folder is checked again, markers first.
    for (attempt in 1:20) {
      vanished <- NULL
      # A publication being written, or interrupted, that moves this file: its record may be away.
      for (pf in list.files(d, pattern = "_record\\.json\\.pending$", all.files = TRUE, full.names = TRUE)) {
        touched <- .pending_touches(pf, d)
        if (isFALSE(touched)) next   # finished while this check ran
        rel <- .rel_in(p, d)
        if (is.null(touched) || (!is.na(rel) && rel %in% touched)) being_written(pf)
      }
      for (rf in list.files(d, pattern = "_record\\.json$", full.names = TRUE)) {
        r <- .cached_record(rf, seen)
        if (is.null(r)) {
          # Absent when read, or malformed. Read once more, afresh: a record absent or readable now was
          # being replaced by a publication that began meanwhile; one unreadable again is malformed.
          seen$parsed[[rf]] <- NULL
          if (!inherits(tryCatch(.read_record(rf), error = function(e) e), "error")) { vanished <- rf; break }
          if (level == 1L) stop("The output record ", rf, " beside ", path, " is malformed, so dndsR cannot tell whether it ",
                                "describes this file. Rerun the step that made it, or remove the record.", call. = FALSE)
          next
        }
        rel <- .rel_in(p, dirname(rf))
        if (is.na(rel) || !rel %in% r$files$path) next
        if (!identical(r$status, "complete")) {
          stop(path, " is listed by ", rf, ", which comes from an incomplete run. Rerun ", r$step, ".", call. = FALSE)
        }
        return(list(file = rf, record = r))
      }
      if (is.null(vanished)) break
    }
    if (!is.null(vanished)) being_written(paste0(vanished, ".pending"))
    if (identical(dirname(d), d)) break
    d <- dirname(d)
  }
  NULL
}

#' The files a pending publication can move, for checks by other units in the same folder
#'
#' `pf` is a `<record>.pending` marker in `d` ([.swap_in()]). Returns the paths (relative to `d`)
#' that the publication moves or may move; `FALSE` if the marker is gone (the publication finished
#' while this ran); `NULL` if that cannot be told, which callers treat as touching everything.
#'
#' With a journal, the journal's lists. Without one, nothing is moving: every move, by the
#' publication, its rollback or a later recovery ([.recover_interrupted()]), happens while the journal
#' exists, and recovery from a marker without a journal moves nothing. Such a publication can touch only what its staging folder holds and what
#' its previous record lists. The order of reads makes that sound while the publication goes on: the
#' marker (unique to one publication, through its token) is read, then the staging folder and the
#' record, then the journal is confirmed still absent and the marker still the same; reads that span
#' two publications (the unit published again meanwhile) are made again. Before 0.5.0, a
#' marker without a journal was read as touching every file, which refused valid inputs while
#' another unit of the same folder was publishing (parallel query and subject jobs; CI at 0ac87fb).
#' @keywords internal
.pending_touches <- function(pf, d) {
  quiet_json <- function(f, ...) suppressWarnings(tryCatch(jsonlite::read_json(f, ...), error = function(e) NULL))
  read_marker <- function() if (.is_link(pf)) NULL else quiet_json(pf)
  # A marker can be replaced by the next publication of the same unit while this runs: then the
  # reads are of different publications, and they are made again, on the new marker.
  for (attempt in 1:20) {
    pm <- read_marker()
    if (is.null(pm)) { if (!.exists_any(pf)) return(FALSE) else return(NULL) }
    if (!is.list(pm) || !is.character(pm$backup) || !is.character(pm$stage) || !is.character(pm$token)) return(NULL)
    for (x in list(pm$backup, pm$stage)) if (length(x) != 1L || !.safe_rel(x) || grepl("[/\\\\]", x)) return(NULL)
    same <- function() identical(read_marker(), pm)
    journal_file <- file.path(d, pm$backup, ".journal")
    if (.exists_any(journal_file)) {
      j <- quiet_json(journal_file, simplifyVector = TRUE)
      if (is.list(j) && identical(j$token, pm$token)) return(as.character(c(unlist(j$old), unlist(j$new))))
      if (same()) return(NULL) else next
    }
    stage <- file.path(d, pm$stage)
    if (!dir.exists(stage) || .is_link(stage)) { if (same()) return(NULL) else next }
    staged <- list.files(stage, recursive = TRUE, all.files = TRUE)
    rf <- sub("\\.pending$", "", pf)
    prev <- if (.exists_any(rf)) suppressWarnings(tryCatch(.read_record(rf), error = function(e) NULL)) else list(files = data.frame(path = character(0)))
    if (.exists_any(journal_file) || !same()) next
    if (is.null(prev)) return(NULL)
    return(unique(c(staged, as.character(prev$files$path))))
  }
  NULL
}

#' A record read once per snapshot (NULL if malformed)
#' @keywords internal
.cached_record <- function(rf, seen) {
  if (is.null(seen$parsed[[rf]])) seen$parsed[[rf]] <- list(r = suppressWarnings(tryCatch(.read_record(rf), error = function(e) NULL)))
  seen$parsed[[rf]]$r
}

#' MD5 of a file, computed once per snapshot
#' @keywords internal
.snap_md5 <- function(p, seen) {
  if (is.null(seen$md5[[p]])) seen$md5[[p]] <- .md5(p)
  seen$md5[[p]]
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
#' Auxiliary files are written beside outputs but outside a unit's publication. dndsR lists each
#' one it writes in the folder's `.dndsr-files.json`: "open" while it is being written, then its
#' MD5 ([.aux_done()]). An existing file is replaced only if that list holds it unchanged, or open
#' (dndsR was writing it when its run was interrupted); a link, a folder, or any other file stops
#' the run, changing nothing. The list itself must be dndsR's (only MD5s or "open" as values).
#' @return `path`, invisibly.
#' @keywords internal
.aux_target <- function(path) {
  if (.is_link(path) || dir.exists(path)) {
    stop("dndsR will not write ", path, ": it is a symbolic link or a folder. Nothing was changed.", call. = FALSE)
  }
  reg <- .aux_registry(dirname(path))
  if (file.exists(path)) {
    entry <- reg[[basename(path)]]
    if (!(identical(entry, "open") || identical(entry, .md5(path)))) {
      stop("dndsR would overwrite ", path, ", which it did not write (or which has changed since). Nothing was changed. ",
           "Move it, or use another output folder.", call. = FALSE)
    }
  }
  invisible(path)
}

#' The list of auxiliary files dndsR wrote in a folder (name -> MD5 or "open")
#' @keywords internal
.aux_registry <- function(dir) {
  f <- file.path(dir, ".dndsr-files.json")
  if (.is_link(f) || dir.exists(f)) stop(f, " is a symbolic link or a folder. Nothing was changed.", call. = FALSE)
  if (!file.exists(f)) return(list())
  r <- tryCatch(jsonlite::read_json(f), error = function(e) NULL)
  ok <- is.list(r) && (!length(r) || (!is.null(names(r)) && all(vapply(r, function(v) is.character(v) && length(v) == 1L &&
                                                                         (identical(v, "open") || grepl("^[0-9a-f]{32}$", v)), logical(1)))))
  if (!ok) stop(f, " is not dndsR's list of the files it wrote. Nothing was changed; move it, or use another output folder.", call. = FALSE)
  r
}

#' Record an auxiliary file in its folder's list: "open" when dndsR starts writing it, its MD5 when done
#' @keywords internal
.aux_done <- function(path, open = FALSE) {
  if (!open && (!file.exists(path) || .is_link(path))) return(invisible(FALSE))
  dir <- dirname(path)
  lock <- file.path(dir, ".dndsr-files.lock")
  got <- FALSE
  wait <- getOption("dndsR.lock_wait", 30)
  for (k in seq_len(max(1L, ceiling(wait / 0.1)))) { if (dir.create(lock, showWarnings = FALSE)) { got <- TRUE; break }; Sys.sleep(0.1) }
  if (!got) stop("Could not lock ", lock, " (another dndsR process is updating it; if none is running, remove it).", call. = FALSE)
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  reg <- .aux_registry(dir)
  reg[[basename(path)]] <- if (open) "open" else .md5(path)
  tmp <- tempfile(".dndsr-files-", tmpdir = lock)
  writeLines(jsonlite::toJSON(reg, auto_unbox = TRUE, pretty = TRUE), tmp)
  if (!file.rename(tmp, file.path(dir, ".dndsr-files.json"))) stop("Could not update ", file.path(dir, ".dndsr-files.json"), call. = FALSE)
  invisible(TRUE)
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
  seen$files[[record_file]] <- .snap_md5(record_file, seen)
  base <- dirname(record_file)
  for (k in names(r$inputs)) {
    md5 <- r$inputs[[k]]
    if (is.null(md5) || is.na(md5)) next
    p <- .input_path(r$input_paths[[k]], base)
    now <- .snap_md5(p, seen)
    if (is.na(now)) {
      stop(what, " was made by ", r$step, " from ", p, " (", gsub("_", " ", k), "), which no longer exists. ",
           "Rerun ", r$step, " and the steps after it.", call. = FALSE)
    }
    if (!identical(now, md5)) {
      stop(what, " was made by ", r$step, " from ", p, " (", gsub("_", " ", k), "), which has changed since. ",
           "Rerun ", r$step, " and the steps after it.", call. = FALSE)
    }
    seen$files[[p]] <- now
    tg <- r$input_targets[[k]]
    if (!is.null(tg)) tg <- .input_path(as.character(unlist(tg)), .resolved_path(base))
    if (!is.null(tg) && !identical(as.character(.resolved_path(p)), tg)) {
      stop(what, " was made by ", r$step, " from ", p, ", which now leads to another file (", .resolved_path(p), "). ",
           "Rerun ", r$step, " and the steps after it.", call. = FALSE)
    }
    seen$targets[[p]] <- .resolved_path(p)
    up <- r$input_records[[k]]
    if (!is.null(up) && !is.na(up)) {
      rf <- .input_path(up, base)
      rr <- .cached_record(rf, seen)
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
  e$files <- list(); e$records <- list(); e$parsed <- list(); e$md5 <- list(); e$targets <- list(); e$listings <- list()
  e
}

#' Identify and check a unit's inputs before they are read
#'
#' Each input must exist. An input dndsR made must match its record, which is checked through
#' every upstream record back to the genomes ([.verify_upstream()]). Returns what publication
#' records (MD5s, input records and their steps) and the snapshot that [.publish_scope()] checks
#' again before publishing: the MD5 of every file checked, by the path that is read (and, for a
#' path that is a symbolic link, where it leads), and the listing of `dirs`, folders from which
#' the work picks files by name. Take it before the inputs are first read.
#' @param inputs Named character vector of input files (NA for an absent optional one).
#' @param dirs Folders whose list of files must not change while the work runs.
#' @keywords internal
.snapshot_inputs <- function(inputs = character(0), dirs = character(0)) {
  inputs <- inputs[!is.na(inputs)]
  seen <- .new_snapshot()
  as_read <- function(x) if (.is_abs_path(x)) x else file.path(getwd(), x)
  md5 <- vapply(unname(inputs), function(x) .snap_md5(as_read(x), seen), "")
  missing_in <- names(inputs)[is.na(md5)]
  if (length(missing_in)) stop("Input not found: ", paste(inputs[missing_in], collapse = ", "), call. = FALSE)
  names(md5) <- names(inputs)
  input_records <- list(); input_steps <- list()
  for (k in names(inputs)) {
    path <- as_read(inputs[[k]])
    seen$files[[path]] <- md5[[k]]
    seen$targets[[path]] <- .resolved_path(path)
    hit <- .find_record(inputs[[k]], seen)
    if (is.null(hit)) next
    rf <- hit$file; rr <- hit$record
    i <- match(.rel_in(inputs[[k]], dirname(rf)), rr$files$path)
    if (!identical(rr$files$md5[i], md5[[k]])) {
      stop(inputs[[k]], " has changed since ", rr$step, " wrote it. Rerun ", rr$step, " and the steps after it.", call. = FALSE)
    }
    .check_current_format(rr, rf, inputs[[k]])
    .verify_upstream(rr, rf, inputs[[k]], seen)
    input_records[[k]] <- rf
    input_steps[[k]] <- rr$step
  }
  dirs <- as.character(unlist(dirs))
  for (d in dirs[!is.na(dirs) & dir.exists(dirs)]) seen$listings[[as_read(d)]] <- .listing(as_read(d))
  list(inputs = inputs, md5 = md5, input_records = input_records, input_steps = input_steps,
       files = seen$files, targets = seen$targets, listings = seen$listings)
}

#' Identity of a folder's list of files (names; files are picked from these folders by name, not recursively)
#' @keywords internal
.listing <- function(d) .string_md5(sort(list.files(d, all.files = TRUE, no.. = TRUE), method = "radix"))

#' What in a snapshot has changed since it was taken (paths), or character(0)
#' @keywords internal
.snapshot_changes <- function(snapshot) {
  paths <- as.character(names(snapshot$files))
  now <- .md5(paths)
  changed <- paths[is.na(now) | now != unlist(snapshot$files, use.names = FALSE)]
  tg <- snapshot$targets
  moved <- names(tg)[vapply(names(tg), function(p) !identical(as.character(.resolved_path(p)), as.character(tg[[p]])), logical(1))]
  ls <- snapshot$listings
  relisted <- names(ls)[vapply(names(ls), function(d) !dir.exists(d) || !identical(.listing(d), ls[[d]]), logical(1))]
  unique(c(changed, moved, relisted))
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
#' @param last Outputs to move into place after all others (for example a manifest that
#'   readers use to find the rest).
#' @details Before publishing, everything in the snapshot (inputs by the path read, where links
#'   lead, upstream inputs and records, folder listings) must be unchanged; otherwise nothing is
#'   published. A file is replaced or retired only if it is this unit's: listed by its previous
#'   record (of the same step) and unchanged since. A file without a record is never replaced,
#'   whatever it contains. No path is written or removed through a symbolic link.
#' @keywords internal
.publish_scope <- function(dir, record_file, step, inputs = character(0), settings = list(), expr,
                           identities = list(), last = character(0), snapshot = NULL) {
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
  changed <- .snapshot_changes(snapshot)
  if (length(changed)) {
    stop("Input(s) changed while ", step, " was running (", paste(utils::head(changed, 3), collapse = ", "),
         if (length(changed) > 3) ", ...", "). Nothing was published; run again once they are stable.", call. = FALSE)
  }
  # Everything in the staging folder, including what forked worker processes wrote there.
  new <- sort(list.files(stage, recursive = TRUE, all.files = TRUE), method = "radix")
  new <- c(setdiff(new, last), intersect(last, new))
  if (basename(record_file) %in% new) stop("Internal error: an output has the record's name ", basename(record_file), call. = FALSE)
  present <- function(f) .exists_any(file.path(dir, f))
  recorded <- if (is.null(prev)) character(0) else prev$files$path
  candidates <- union(recorded, new)
  candidates <- candidates[vapply(candidates, present, logical(1))]
  # Every path to write, and every recorded path, must stay inside the folder (no link on the way).
  outside <- unique(c(new, candidates))
  outside <- outside[!vapply(outside, function(f) .confined(dir, f), logical(1))]
  if (length(outside)) {
    stop("dndsR will not write or remove ", paste(utils::head(outside, 3), collapse = ", "), if (length(outside) > 3) ", ...",
         " in ", dir, ": the path now leads outside the output folder through a symbolic link. Nothing was changed.", call. = FALSE)
  }
  # A file is the unit's only if its record lists it and it is the same file: not a link, unchanged.
  ours <- function(f) {
    q <- file.path(dir, f)
    f %in% recorded && !.is_link(q) && !dir.exists(q) && identical(.md5(q), prev$files$md5[match(f, prev$files$path)])
  }
  owned <- candidates[vapply(candidates, ours, logical(1))]
  in_way <- new[vapply(new, present, logical(1)) & !(new %in% owned)]
  if (length(in_way)) {
    stop("dndsR would replace ", length(in_way), " file(s) that its record of this output does not list unchanged (",
         paste(utils::head(in_way, 3), collapse = ", "), if (length(in_way) > 3) ", ...", ") in ", dir,
         ". Nothing was changed. Move them, or use another output folder.", call. = FALSE)
  }
  kept <- setdiff(recorded[vapply(recorded, present, logical(1))], owned)
  if (length(kept)) {
    warning("Left in place ", length(kept), " file(s) that ", step, " wrote earlier but that have been changed or replaced since (",
            paste(utils::head(kept, 3), collapse = ", "), if (length(kept) > 3) ", ...", "); they are no longer dndsR outputs.", call. = FALSE)
  }
  record <- list(
    step = step, step_version = unname(.step_versions[step]), record_version = .record_version, status = "complete",
    dndsR = as.character(utils::packageVersion("dndsR")), written = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    inputs = as.list(snapshot$md5),
    input_paths = as.list(stats::setNames(vapply(snapshot$inputs, .stored_path, "", dir = dir), names(snapshot$inputs))),
    input_records = lapply(snapshot$input_records, .stored_path, dir = dir), input_steps = snapshot$input_steps,
    input_targets = lapply(snapshot$inputs, .stored_target, dir = dir), rng = rng,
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
#' Before anything moves, a journal (in the backup folder) and a pending marker
#' (`<record>.pending`, naming that folder and a token) are written, so that a run killed part-way
#' is undone by the next run of the same unit ([.recover_interrupted()]).
#' @keywords internal
.swap_in <- function(dir, stage, record_file, old, new, record) {
  backup <- paste0(stage, ".previous")
  moved_old <- character(0); moved_new <- character(0)
  had_record <- file.exists(record_file)
  # The record is written in the staging folder (never through a path in the output folder), then moved.
  tmp <- file.path(stage, ".record.tmp")
  writeLines(jsonlite::toJSON(record, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null"), tmp)
  token <- basename(stage)
  # Marker first, then backup folder and journal, then moves: a marker without a journal means
  # nothing had moved yet.
  pending <- paste0(record_file, ".pending")
  if (.exists_any(pending)) stop("Internal error: ", pending, " exists", call. = FALSE)
  writeLines(jsonlite::toJSON(list(token = token, backup = basename(backup), stage = basename(stage)), auto_unbox = TRUE),
             file.path(stage, ".pending.tmp"))
  if (!file.rename(file.path(stage, ".pending.tmp"), pending)) stop("Could not write ", pending, call. = FALSE)
  if (!dir.create(backup)) stop("Could not create ", backup, call. = FALSE)
  writeLines(jsonlite::toJSON(list(token = token, old = old, new = new, new_md5 = .md5(file.path(stage, new)),
                                   new_record_md5 = .md5(tmp)), auto_unbox = FALSE),
             file.path(backup, ".journal.tmp"))
  if (!file.rename(file.path(backup, ".journal.tmp"), file.path(backup, ".journal"))) {
    unlink(c(backup, pending), recursive = TRUE)   # nothing has moved
    stop("Could not write the journal in ", backup, "; nothing was changed.", call. = FALSE)
  }
  move <- function(from, to) {
    dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE)
    if (!file.rename(from, to)) stop("Could not move ", from, " to ", to, call. = FALSE)
  }
  ok <- FALSE
  tryCatch({
    if (had_record) move(record_file, file.path(backup, ".record"))
    for (f in old) { move(file.path(dir, f), file.path(backup, "files", f)); moved_old <- c(moved_old, f) }
    for (f in new) { move(file.path(stage, f), file.path(dir, f)); moved_new <- c(moved_new, f) }
    move(tmp, record_file)
    ok <- TRUE
  }, error = function(e) {
    for (f in moved_new) unlink(file.path(dir, f))
    for (f in moved_old) try(move(file.path(backup, "files", f), file.path(dir, f)), silent = TRUE)
    if (had_record) try(move(file.path(backup, ".record"), record_file), silent = TRUE)
    # The backup and marker go only once everything is back; otherwise the next run recovers from them.
    if (!length(list.files(file.path(backup, "files"), recursive = TRUE, all.files = TRUE)) && !file.exists(file.path(backup, ".record"))) {
      unlink(c(backup, pending), recursive = TRUE)
    }
    stop("Publishing outputs in ", dir, " failed (", conditionMessage(e), "); the previous outputs were restored.", call. = FALSE)
  })
  unlink(pending)
  .remove_known(backup, c(".journal", ".record", file.path("files", old)))
  # Empty folders left by retired outputs are removed.
  for (d in unique(dirname(old[dirname(old) != "."]))) {
    p <- file.path(dir, d)
    if (dir.exists(p) && !.is_link(p) && .confined(dir, file.path(d, "x")) && !length(list.files(p, all.files = TRUE, no.. = TRUE))) {
      unlink(p, recursive = TRUE)
    }
  }
  invisible(TRUE)
}

#' Every entry under a folder (relative paths), without following links; `links` are the entries that are links
#' @keywords internal
.walk <- function(root) {
  out <- character(0); links <- character(0)
  todo <- ""
  while (length(todo)) {
    rel <- todo[1]; todo <- todo[-1]
    here <- if (nzchar(rel)) file.path(root, rel) else root
    for (e in list.files(here, all.files = TRUE, no.. = TRUE)) {
      r <- if (nzchar(rel)) file.path(rel, e) else e
      out <- c(out, r)
      q <- file.path(root, r)
      if (.is_link(q)) links <- c(links, r) else if (dir.exists(q)) todo <- c(todo, r)
    }
  }
  list(entries = out, links = links)
}

#' Remove the listed files (paths relative to `root`, confined, not links), then empty folders
#' under `root` and `root` itself. Returns TRUE if `root` is gone, FALSE if something else remains.
#' @keywords internal
.remove_known <- function(root, rels) {
  if (!dir.exists(root) || .is_link(root)) return(!.exists_any(root))
  r <- .resolved_path(root)
  for (f in unique(rels)) {
    q <- file.path(r, f)
    if (.safe_rel(f) && .confined(r, f) && !.is_link(q) && file.exists(q) && !dir.exists(q)) unlink(q)
  }
  dirs <- list.dirs(r, recursive = TRUE, full.names = TRUE)
  for (dd in dirs[order(-nchar(dirs))]) {
    if (!.is_link(dd) && !length(list.files(dd, all.files = TRUE, no.. = TRUE))) unlink(dd, recursive = TRUE)
  }
  !dir.exists(r)
}

#' Undo, or complete, a publication that was killed part-way (power loss, SIGKILL)
#'
#' Runs with the unit's lock held, and only when the unit's `<record>.pending` marker exists: it
#' names the backup folder, whose journal must carry the same token. If the new record was already
#' in place, the publication had finished and only the leftovers go. Otherwise each new file that
#' was moved in (and is unchanged) is removed and each previous file and the previous record moved
#' back, only where nothing else now stands and the path stays inside the folder. Anything that
#' cannot be resolved stops the run and leaves the backup in place, naming it.
#' @keywords internal
.recover_interrupted <- function(dir, record_file) {
  pending <- paste0(record_file, ".pending")
  if (!.exists_any(pending)) return(invisible(FALSE))
  fail <- function(why) {
    stop("An earlier publication of ", basename(record_file), " in ", dir, " was interrupted and cannot be undone automatically (",
         why, "). Nothing was changed; the previous files are kept in the folder that ", pending, " names. Restore or remove ",
         "them by hand, then remove ", pending, ".", call. = FALSE)
  }
  if (.is_link(pending)) fail("its marker is a symbolic link")
  pm <- tryCatch(jsonlite::read_json(pending), error = function(e) NULL)
  if (!is.list(pm) || !is.character(pm$backup) || !is.character(pm$stage) || !.safe_rel(pm$backup) || grepl("/", pm$backup)) {
    fail("its marker is unreadable")
  }
  b <- file.path(dir, pm$backup)
  if (.is_link(b)) fail("its backup folder is a symbolic link")
  if (!file.exists(file.path(b, ".journal"))) {
    # Interrupted before the journal was complete: nothing had moved. Only the marker (and an empty backup folder) go.
    if (dir.exists(b) && !length(setdiff(list.files(b, all.files = TRUE, no.. = TRUE), ".journal.tmp"))) unlink(b, recursive = TRUE)
    unlink(pending)
    return(invisible(TRUE))
  }
  j <- tryCatch(jsonlite::read_json(file.path(b, ".journal"), simplifyVector = TRUE), error = function(e) NULL)
  if (!is.list(j) || !identical(as.character(j$token), as.character(pm$token))) fail("its journal does not match its marker")
  cleanup <- function() {
    # Only what dndsR put in its backup and staging folders goes; anything else stays, with them.
    kept <- !.remove_known(b, c(".journal", ".record", file.path("files", as.character(unlist(j$old)))))
    if (.safe_rel(pm$stage) && !grepl("/", pm$stage) && startsWith(pm$stage, ".staging-")) {
      kept <- !.remove_known(file.path(dir, pm$stage), c(as.character(unlist(j$new)), ".record.tmp", ".pending.tmp")) || kept
    }
    unlink(pending)
    if (kept) warning("Left ", b, " or its staging folder in place: they hold files dndsR did not put there.", call. = FALSE)
  }
  if (file.exists(record_file) && identical(.md5(record_file), as.character(j$new_record_md5))) {
    cleanup()
    message("Completed the clean-up of an interrupted publication of ", basename(record_file), " (it had finished).")
    return(invisible(TRUE))
  }
  old <- as.character(unlist(j$old)); new <- as.character(unlist(j$new)); new_md5 <- as.character(unlist(j$new_md5))
  # First decide everything; change nothing unless all of it can be done.
  bad <- c(new, old)[!vapply(c(new, old), function(f) .safe_rel(f) && .confined(dir, f), logical(1))]
  if (length(bad)) fail(paste0("a path now leads through a symbolic link: ", paste(utils::head(bad, 3), collapse = ", ")))
  remove <- new[vapply(seq_along(new), function(k) {
    q <- file.path(dir, new[k])
    # Moved in by the killed run (its old file is in the backup, or it had none) and unchanged since.
    (file.exists(file.path(b, "files", new[k])) || !(new[k] %in% old)) && !.is_link(q) && identical(.md5(q), new_md5[k])
  }, logical(1))]
  restore <- old[file.exists(file.path(b, "files", old))]
  unsafe <- restore[!vapply(restore, function(f) .confined(.resolved_path(file.path(b, "files")), f) && !.is_link(file.path(b, "files", f)), logical(1))]
  if (length(unsafe)) fail(paste0("its backup now reaches outside itself through a symbolic link: ", paste(utils::head(unsafe, 3), collapse = ", ")))
  blocked <- restore[vapply(restore, function(f) .exists_any(file.path(dir, f)) && !(f %in% remove), logical(1))]
  back_record <- file.exists(file.path(b, ".record"))
  if (back_record && .exists_any(record_file)) blocked <- c(blocked, basename(record_file))
  if (length(blocked)) fail(paste0("something else now stands at ", paste(utils::head(blocked, 3), collapse = ", ")))
  for (f in remove) unlink(file.path(dir, f))
  for (f in restore) {
    dir.create(dirname(file.path(dir, f)), recursive = TRUE, showWarnings = FALSE)
    if (!file.rename(file.path(b, "files", f), file.path(dir, f))) fail(paste("could not move back", f))
  }
  if (back_record && !file.rename(file.path(b, ".record"), record_file)) fail("could not move back the record")
  cleanup()
  message("Recovered the previous outputs of ", basename(record_file), " from an interrupted run.")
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
  # An external protein aligner found on PATH (no folder given) is identified by its bytes too.
  aa_tool <- if (is.null(args$aa_aln_tool)) "NW" else as.character(args$aa_aln_tool)
  if (!identical(aa_tool, "NW") && is.null(args$aa_aln_path)) {
    w <- unname(Sys.which(aa_tool))
    paths$aa_aln_tool_on_path <- if (nzchar(w)) w else paste("not found:", aa_tool)
  }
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
    # A genome or annotation the comparison file leaves empty cannot be checked: the results could
    # come from any. (Steps that need none, as in seq_list mode, have no such column.)
    if (is.na(v) || !nzchar(trimws(v))) {
      stop("The comparison file gives no ", gsub("_", " ", k), " for ", df[[1]][i], ", so the results cannot be checked against it. ",
           "Give the file the results were made from.", call. = FALSE)
    }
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
