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

#' Run one unit of output work and publish its outputs atomically, with a record
#'
#' @param dir Output folder of the unit; every output must be inside it.
#' @param record_file The unit's record, in `dir`.
#' @param step Step name (a name in `.step_versions`).
#' @param inputs Named character vector of input files (MD5s are recorded), or extra named
#'   identities (lists) under `identities`.
#' @param settings Named list of the result-affecting settings, after validation.
#' @param expr The work. It writes outputs through [.out()]; its value is returned.
#' @param identities Named list of further identities to record (for example genome and
#'   annotation MD5s carried from upstream records, tool versions).
#' @param legacy Extra file names (relative to `dir`) that are positively this step's outputs
#'   from an older dndsR and may be retired when no record exists.
#' @param last Outputs to move into place after all others (for example a manifest that
#'   readers use to find the rest).
#' @keywords internal
.publish_scope <- function(dir, record_file, step, inputs = character(0), settings = list(), expr,
                           identities = list(), legacy = character(0), last = character(0)) {
  if (!is.null(.publish_state$scope)) stop("Internal error: nested output scopes", call. = FALSE)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  dir <- .resolved_path(dir)
  record_file <- file.path(dir, basename(record_file))
  lock <- paste0(record_file, ".lock")
  if (!dir.create(lock, showWarnings = FALSE)) {
    stop("Another dndsR process is writing these outputs (", lock, "). If none is running, an earlier run was ",
         "interrupted: remove that folder and run again.", call. = FALSE)
  }
  writeLines(c(Sys.info()[["nodename"]], as.character(Sys.getpid())), file.path(lock, "owner"))
  stage <- file.path(dir, paste0(".staging-", basename(record_file), "-", Sys.getpid()))
  unlink(stage, recursive = TRUE)
  dir.create(stage)
  scope <- new.env(parent = emptyenv())
  scope$dir <- dir; scope$stage <- stage; scope$files <- character(0); scope$counts <- list()
  .publish_state$scope <- scope
  on.exit({
    .publish_state$scope <- NULL
    unlink(stage, recursive = TRUE)
    unlink(lock, recursive = TRUE)
  }, add = TRUE)
  # Read the previous record first: a malformed one stops the run before anything changes.
  prev <- .read_record(record_file)
  value <- force(expr)
  .publish_state$scope <- NULL
  # Everything in the staging folder, including what forked worker processes wrote there.
  new <- sort(list.files(stage, recursive = TRUE, all.files = TRUE), method = "radix")
  new <- c(setdiff(new, last), intersect(last, new))
  owned <- if (is.null(prev)) intersect(c(new, legacy), list.files(dir, recursive = TRUE, all.files = TRUE))
           else prev$files$path
  in_way <- new[file.exists(file.path(dir, new)) & !(new %in% owned)]
  if (length(in_way)) {
    stop("dndsR would replace ", length(in_way), " file(s) it did not write (", paste(utils::head(in_way, 3), collapse = ", "),
         if (length(in_way) > 3) ", ...", ") in ", dir, ". Nothing was changed. Move them, or use another output folder.", call. = FALSE)
  }
  record <- list(
    step = step, step_version = unname(.step_versions[step]), status = "complete",
    dndsR = as.character(utils::packageVersion("dndsR")), written = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    inputs = if (length(inputs)) as.list(stats::setNames(.md5(unname(inputs)), names(inputs))) else list(),
    input_paths = if (length(inputs)) as.list(stats::setNames(unname(inputs), names(inputs))) else list(),
    identities = identities, settings = settings, counts = scope$counts,
    files = data.frame(path = new, md5 = .md5(file.path(stage, new)), stringsAsFactors = FALSE)
  )
  .swap_in(dir, stage, record_file, intersect(owned, list.files(dir, recursive = TRUE, all.files = TRUE)), new, record)
  value
}

#' Replace owned outputs with staged ones, record last; roll back on any error
#' @keywords internal
.swap_in <- function(dir, stage, record_file, old, new, record) {
  backup <- paste0(stage, ".previous")
  unlink(backup, recursive = TRUE)
  dir.create(backup)
  moved_old <- character(0); moved_new <- character(0)
  had_record <- file.exists(record_file)
  move <- function(from, to) {
    dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE)
    if (!file.rename(from, to)) stop("Could not move ", from, " to ", to, call. = FALSE)
  }
  ok <- FALSE
  tryCatch({
    if (had_record) move(record_file, file.path(backup, ".record"))
    for (f in old) { move(file.path(dir, f), file.path(backup, f)); moved_old <- c(moved_old, f) }
    for (f in new) { move(file.path(stage, f), file.path(dir, f)); moved_new <- c(moved_new, f) }
    tmp <- paste0(record_file, ".tmp")
    writeLines(jsonlite::toJSON(record, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null"), tmp)
    move(tmp, record_file)
    ok <- TRUE
  }, error = function(e) {
    for (f in moved_new) unlink(file.path(dir, f))
    for (f in moved_old) try(move(file.path(backup, f), file.path(dir, f)), silent = TRUE)
    if (had_record) try(move(file.path(backup, ".record"), record_file), silent = TRUE)
    stop("Publishing outputs in ", dir, " failed (", conditionMessage(e), "); the previous outputs were restored.", call. = FALSE)
  })
  if (ok) unlink(backup, recursive = TRUE)
  # Empty folders left by retired outputs are removed.
  for (d in unique(dirname(old[dirname(old) != "."]))) {
    p <- file.path(dir, d)
    if (dir.exists(p) && !length(list.files(p, all.files = TRUE, no.. = TRUE))) unlink(p, recursive = TRUE)
  }
  invisible(TRUE)
}

#' Check a file against the record of the step that wrote it
#'
#' Stops, naming what to rerun, unless the record exists, is complete, lists the file, and the
#' file still has the recorded MD5. With `expect`, also checks recorded input or identity MD5s.
#' @param file The file to use.
#' @param record_file Its step's record.
#' @param rerun What to tell the user to rerun.
#' @param expect Named character vector: recorded input name -> MD5 it must have.
#' @return The record (invisibly).
#' @keywords internal
.check_record <- function(file, record_file, rerun, expect = character(0)) {
  fail <- function(why) stop(file, " ", why, ". Rerun ", rerun, ".", call. = FALSE)
  if (!file.exists(file)) fail("does not exist")
  if (!file.exists(record_file)) fail(paste0("has no output record (", basename(record_file), "): it was made by an older dndsR or by hand, so what made it cannot be checked"))
  r <- .read_record(record_file)
  if (!identical(r$status, "complete")) fail("comes from an incomplete run")
  i <- match(basename(file), basename(r$files$path))
  if (is.na(i)) fail(paste("is not listed in", basename(record_file)))
  if (!identical(.md5(file), r$files$md5[i])) fail("has changed since dndsR wrote it")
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
  list(orthologr = ver("orthologr"), biostrings = ver("Biostrings"), pwalign = ver("pwalign"),
       aligner = aligner,
       aligner_version = if (identical(aligner, "diamond")) first_line("diamond", "version") else first_line("blastp", "-version"),
       kaks_calculator = if (is.null(kaks)) NA_character_ else as.character(kaks$version))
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
  i <- match(basename(out_tsv), basename(r$files$path))
  if (is.na(i) || !identical(.md5(out_tsv), r$files$md5[i])) return("the table has changed since dndsR wrote it")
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
  sub("\\.(tsv|txt)$", "_record.json", path)
}

#' Identity of the GO resources behind an enrichment (results depend on the installed GO.db)
#' @keywords internal
.go_identity <- function() {
  ver <- function(pkg) if (requireNamespace(pkg, quietly = TRUE)) as.character(utils::packageVersion(pkg)) else NA_character_
  db <- tryCatch(as.character(GO.db::GO_dbInfo()$value[GO.db::GO_dbInfo()$name == "GOSOURCEDATE"]), error = function(e) NA_character_)
  list(topGO = ver("topGO"), GO.db = ver("GO.db"), GO_source_date = if (length(db)) db[1] else NA_character_,
       AnnotationDbi = ver("AnnotationDbi"))
}
