# Method-agnostic runner for the phylogenetic module: inputs, QC, foreground mapping,
# HyPhy execution, multiple starts, multiple testing, and provenance. Method specifics come
# from `.hyphy_methods`.
#
# Every orthogroup ends with one status: `tested` (the method ran and its output was read),
# `excluded` (a rule kept it out; `exclusion_basis` says which kind), or `failed` (a step
# errored). `stage` says whether this happened in phylo_prepare or in the analysis.

#' Bind rows with differing columns
#' @keywords internal
.phylo_bind_rows <- function(rows) {
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) return(data.frame())
  cols <- unique(unlist(lapply(rows, names)))
  do.call(rbind, lapply(rows, function(r) {
    r <- as.list(r)
    for (cl in setdiff(cols, names(r))) r[[cl]] <- NA
    as.data.frame(r[cols], stringsAsFactors = FALSE, check.names = FALSE)
  }))
}

#' A header-only branch table, for a run in which no orthogroup produced branch values
#'
#' The columns every branch table has, plus `extra`, so an empty table still has its schema.
#' @keywords internal
.phylo_empty_branches <- function(extra = character(0)) {
  cols <- c("orthogroup", "branch", "terminal", "taxa_side", "species_tree_branches", "in_species_tree", "topology_source",
            "foreground", extra)
  stats::setNames(data.frame(matrix(nrow = 0, ncol = length(cols))), cols)
}

#' A table with at least the given columns (missing ones added as NA), whatever rows it has
#'
#' For tables whose rows come from orthogroups that failed at different stages: every table of a
#' kind has the same columns, also when no orthogroup produced values, or none at all.
#' @keywords internal
.phylo_with_columns <- function(x, cols) {
  if (!ncol(x)) x <- stats::setNames(data.frame(matrix(nrow = 0, ncol = length(cols))), cols)
  # Missing columns are added at the end: the order of columns in tables with values is unchanged.
  for (cl in setdiff(cols, names(x))) x[[cl]] <- rep(NA, nrow(x))
  x
}

#' Columns of the per-sequence QC table of an analysis
#' @keywords internal
.phylo_sequence_columns <- c("orthogroup", "seq_name", "taxon", "gene_id", "gap_fraction", "ambiguous_codon_fraction",
                             "mean_p_distance", "dissimilar_windows", "terminal_stop_masked")

#' List orthogroup alignments in a folder
#' @keywords internal
.phylo_list_alignments <- function(alignment_dir) {
  if (is.null(alignment_dir) || !dir.exists(alignment_dir)) {
    stop("Alignment folder not found: ", alignment_dir, call. = FALSE)
  }
  files <- sort(list.files(alignment_dir, pattern = "\\.(fa|fas|fasta|fna)$", ignore.case = TRUE, full.names = TRUE), method = "radix")
  og <- sub("\\.[^.]+$", "", basename(files))
  bad <- og[!grepl("^[A-Za-z0-9_.-]+$", og)]
  if (length(bad)) stop("Orthogroup file names may contain only letters, digits, '.', '_' and '-': ", paste(utils::head(bad, 5), collapse = ", "), call. = FALSE)
  if (anyDuplicated(og)) stop("Two alignments share an orthogroup name: ", paste(unique(og[duplicated(og)]), collapse = ", "), call. = FALSE)
  stats::setNames(files, og)
}

#' The alignments of a phylo_prepare folder: exactly the orthogroups its summary lists as prepared
#'
#' An analysis of a prepared folder must test what the preparation describes. Files the
#' summary does not list as prepared (left by an earlier preparation, or added by hand) are
#' not tested. Every prepared orthogroup is analysed, so one whose alignment is missing or has
#' changed since phylo_prepare recorded its MD5 becomes a failed row ([.phylo_og_setup()]),
#' never a silent omission.
#' @return Alignment paths named by orthogroup, with attribute `md5`: the recorded MD5s.
#' @keywords internal
.phylo_prepared_files <- function(prepared) {
  s <- prepared$summary
  ok <- s$status == "prepared"
  og <- s$orthogroup[ok]
  files <- stats::setNames(file.path(prepared$alignment_dir, paste0(og, ".fasta")), og)
  extra <- setdiff(names(.phylo_list_alignments(prepared$alignment_dir)), og)
  if (length(extra)) {
    message("Note: ", length(extra), " alignment file(s) in ", prepared$alignment_dir, " are not prepared orthogroups ",
            "in its summary and are not tested (", paste(utils::head(extra, 5), collapse = ", "), if (length(extra) > 5) ", ...", ").")
  }
  attr(files, "md5") <- stats::setNames(as.character(s$alignment_md5[ok]), og)
  files
}

#' Identify and check an analysis's inputs before any is read (R/utils_records.R)
#'
#' The hypothesis files, the preparation (manifest, through its record back to the sources), and
#' every alignment and tree the analysis will read. Prepared alignments or trees that no longer
#' match the preparation are left out: they become failed orthogroups (F03), not a refused run.
#' @keywords internal
.phylo_snapshot <- function(prepared_dir, inp, files, early = NULL) {
  x <- c(species_tree = inp$species_tree_file, foreground = if (is.null(inp$foreground_file)) NA_character_ else inp$foreground_file)
  use <- unname(unlist(files))
  if (!is.null(inp$prepared)) {
    x <- c(x, manifest = file.path(prepared_dir, "prepare_manifest.json"))
    rec <- .read_record(file.path(prepared_dir, "phylo_prepare_record.json"))
    in_rec <- function(p) rec$files$md5[match(.rel_in(p, prepared_dir), rec$files$path)]
    more <- unlist(lapply(c(inp$prepared$tree_dir, inp$gene_tree_dir), function(d) if (!is.null(d) && dir.exists(d)) list.files(d, full.names = TRUE)))
    cand <- c(use, more)
    cand <- cand[file.exists(cand) & !dir.exists(cand)]
    use <- cand[vapply(cand, function(p) identical(.md5(p), in_rec(p)), logical(1))]
  } else if (!is.null(inp$gene_tree_dir)) {
    gt <- list.files(inp$gene_tree_dir, full.names = TRUE)
    use <- c(use, gt[!dir.exists(gt)])
  }
  use <- unique(use)
  # Folders from which files are picked by name: a file added to one while the run goes on is a change too.
  dirs <- c(inp$alignment_dir, inp$gene_tree_dir, if (!is.null(inp$prepared)) inp$prepared$tree_dir)
  snap <- .snapshot_inputs(c(x, if (length(use)) stats::setNames(use, paste0("file_", basename(dirname(use)), "_", basename(use)))),
                           dirs = dirs)
  # The preparation was read (manifest, summary, provenance) before this snapshot: it must be the
  # same generation as when the analysis first looked at it.
  if (!is.null(early) && !identical(.phylo_prepared_state(prepared_dir), early)) {
    stop("The preparation in ", prepared_dir, " changed while the analysis was starting. Nothing was published; run again.", call. = FALSE)
  }
  snap
}

#' Fingerprint of a preparation folder's top-level files, taken before anything in it is read
#' @keywords internal
.phylo_prepared_state <- function(prepared_dir) {
  if (is.null(prepared_dir) || !dir.exists(prepared_dir)) return(NULL)
  f <- sort(list.files(prepared_dir, full.names = TRUE, all.files = TRUE, no.. = TRUE), method = "radix")
  f <- f[!dir.exists(f)]
  stats::setNames(.md5(f), basename(f))
}

#' @keywords internal
.phylo_find_gene_tree <- function(gene_tree_dir, og) {
  if (is.null(gene_tree_dir)) return(NULL)
  hits <- file.path(gene_tree_dir, paste0(og, c(".nwk", ".newick", ".tre", ".tree", ".treefile", "_tree.txt")))
  hits <- hits[file.exists(hits)]
  if (length(hits)) hits[1] else NA_character_
}

#' Whether a path inside an engine folder is one dndsR or its engines write there
#' @keywords internal
.engine_known <- function(rel) {
  parts <- strsplit(rel, "/", fixed = TRUE)[[1]]
  dirs_ok <- all(grepl("^(M0|free|two_ratio|two_ratio_null|start[0-9]+|start_seed[0-9]+)$", utils::head(parts, -1)))
  leaf <- utils::tail(parts, 1)
  dirs_ok && (leaf %in% c("alignment.phy", "alignment.fas", "tree.nwk", "record.json", "outputs.md5", "codeml.ctl", "codeml.mlc",
                          "codeml.ok", "codeml.log", "rst", "rst1", "rub", "lnf", "2NG.t", "2NG.dN", "2NG.dS", "4fold.nuc", "rates",
                          "hyphy.log", "errors.log", "messages.log", "args.txt") || grepl("\\.json$", leaf))
}

#' An engine's working folder for one orthogroup, inside the run folder, checked before any write
#'
#' Engine folders hold reusable fits, written and removed by dndsR only. The folder must be
#' reached without a symbolic link and hold none (files or folders). If it exists, its marker
#' (`.dndsr-engine`) must list exactly its files: with their MD5s when it was sealed after the
#' orthogroup was done ([.engine_seal()]), or, if a run was interrupted while the folder was open,
#' only files of the kinds dndsR and its engines write there. Anything else stops the run before
#' anything is written or removed there. The folder is then marked open until sealed again.
#' @keywords internal
.engine_dir <- function(run_dir, kind, og) {
  root <- .resolved_path(run_dir)
  dir <- file.path(root, kind, og)
  if (.is_link(file.path(root, kind)) || .is_link(dir) || !.confined(root, file.path(kind, og, ".dndsr-engine"))) {
    stop("dndsR will not use ", dir, ": the path leads through a symbolic link. Nothing was changed there.", call. = FALSE)
  }
  marker <- file.path(dir, ".dndsr-engine")
  if (dir.exists(dir)) {
    m <- if (file.exists(marker) && !.is_link(marker)) tryCatch(jsonlite::read_json(marker), error = function(e) NULL)
    if (!is.list(m) || !is.list(m$files) || !m$state %in% c("open", "sealed")) {
      stop(dir, " exists but was not made by this version of dndsR (no readable .dndsr-engine). Nothing was changed there; move ",
           "it, or use another run_name.", call. = FALSE)
    }
    # .walk, not list.files: a recursive listing skips dangling links.
    w <- .walk(dir); links <- w$links
    inside <- setdiff(w$entries[!dir.exists(file.path(dir, w$entries)) | .is_link(file.path(dir, w$entries))], ".dndsr-engine")
    differ <- if (identical(m$state, "sealed")) {
      now <- .md5(file.path(dir, inside))
      c(setdiff(inside, names(m$files)),
        names(m$files)[vapply(names(m$files), function(f) !identical(now[match(f, inside)], m$files[[f]]), logical(1))])
    } else {
      inside[!vapply(inside, .engine_known, logical(1))]
    }
    differ <- unique(c(links, differ))
    if (length(differ)) {
      stop(dir, " holds files dndsR did not leave there, links, or files that changed since (", paste(utils::head(differ, 3), collapse = ", "),
           "). Nothing was changed there; move them, or use another run_name.", call. = FALSE)
    }
  } else {
    dir.create(dir, recursive = TRUE)
  }
  .engine_seal(dir, state = "open")
  dir
}

#' Seal an engine folder: record every file dndsR and its engines wrote in it, with its MD5
#'
#' Files of other kinds (added by someone else while the engine ran) are not sealed, so the next
#' use of the folder stops on them instead of removing them.
#' @keywords internal
.engine_seal <- function(dir, state = "sealed") {
  if (!dir.exists(dir) || .is_link(dir)) return(invisible(FALSE))
  inside <- setdiff(list.files(dir, recursive = TRUE, all.files = TRUE), ".dndsr-engine")
  inside <- inside[!.is_link(file.path(dir, inside)) & vapply(inside, .engine_known, logical(1))]
  writeLines(jsonlite::toJSON(list(note = "Engine folder of dndsR: codeml or HyPhy runs, reused only when their record and outputs match.",
                                   state = state, files = as.list(stats::setNames(.md5(file.path(dir, inside)), inside))),
                              auto_unbox = TRUE, pretty = TRUE),
             file.path(dir, ".dndsr-engine"))
  invisible(TRUE)
}

#' Remove an engine folder dndsR no longer keeps: its own files only, then empty folders
#' @keywords internal
.engine_remove <- function(dir) {
  if (!dir.exists(dir) || .is_link(dir)) return(invisible(FALSE))
  inside <- setdiff(list.files(dir, recursive = TRUE, all.files = TRUE), ".dndsr-engine")
  own <- inside[vapply(inside, .engine_known, logical(1))]
  gone <- .remove_known(dir, c(own, ".dndsr-engine"))
  if (!gone) .engine_seal(dir)
  invisible(gone)
}

#' One outcome row
#' @keywords internal
.phylo_outcome <- function(base, status, reason, detail, extra = list()) {
  c(base, list(status = status, reason = reason, exclusion_basis = .phylo_reason_basis(reason), detail = detail), extra)
}

#' Run one HyPhy start and read it
#' @keywords internal
.phylo_start <- function(ctx, m, dir, seed, aln, tree) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  json_path <- file.path(dir, paste0(ctx$method, ".json"))
  run <- .hyphy_run(ctx$bin, m$hyphy_name, m$args(ctx$settings, aln, tree, basename(json_path)), dir, ctx$hyphy_cpu, seed)
  if (run$status != 0L) {
    return(list(ok = FALSE, reason = "hyphy_error",
                detail = if (is.na(run$error)) paste("HyPhy exited with status", run$status) else run$error))
  }
  .phylo_read_start(ctx, m, dir)
}

#' @keywords internal
.phylo_read_start <- function(ctx, m, dir) {
  json_path <- file.path(dir, paste0(ctx$method, ".json"))
  parsed <- tryCatch({
    j <- .hyphy_read_json(json_path, m$required)
    labels <- unlist(j$tested[["0"]])
    list(values = m$parse(j), tested = .hyphy_tested_branches(j),
         reference = sort(names(labels)[tolower(labels) == "reference"], method = "radix"),
         branch_values = if (is.null(m$parse_branches)) NULL else m$parse_branches(j))
  }, error = function(e) conditionMessage(e))
  if (is.character(parsed)) return(list(ok = FALSE, reason = "hyphy_output_invalid", detail = parsed))
  log <- file.path(dir, "hyphy.log")
  log_text <- if (file.exists(log)) readLines(log, warn = FALSE) else character()
  # With kill-zero-lengths (HyPhy's default), internal branches estimated at zero length
  # under the nucleotide model are deleted before the codon models are fitted.
  del <- grep("Deleted [0-9]+ zero-length internal branches:", log_text, value = TRUE)
  deleted <- if (length(del)) trimws(strsplit(gsub(".*: *`|`.*", "", del[1]), ",")[[1]]) else character()
  c(list(ok = TRUE, json = json_path, refit = any(grepl("Negative test LRT", log_text, fixed = TRUE)), deleted = deleted), parsed)
}

#' Diagnostics across independent starts. They never replace the primary result.
#'
#' The best alternative is the largest unconstrained log-likelihood found. The best null is
#' the largest constrained one; where HyPhy did not fit the constrained model because the
#' unconstrained fit showed no evidence, that fit is treated as a point of the null.
#' @keywords internal
.phylo_start_diagnostics <- function(starts, seeds) {
  unc <- vapply(starts, function(s) s$values$lnl_unconstrained, numeric(1))
  con <- vapply(starts, function(s) s$values$lnl_constrained, numeric(1))
  null_points <- ifelse(is.na(con), unc, con)
  lrt <- vapply(starts, function(s) s$values$lrt, numeric(1))
  best_alt <- max(unc)
  best_null <- max(null_points)
  lrt_best <- max(0, 2 * (best_alt - best_null))
  list(n_starts = length(starts), start_seeds = paste(seeds, collapse = ","),
       lrt_min_starts = min(lrt), lrt_max_starts = max(lrt),
       lnl_unconstrained_best = best_alt, lnl_null_best = best_null,
       lrt_best_fits = lrt_best, p_best_fits = 0.5 * stats::pchisq(lrt_best, 2, lower.tail = FALSE),
       primary_unconstrained_is_best = abs(unc[1] - best_alt) < 1e-6,
       primary_null_is_best = abs(null_points[1] - best_null) < 1e-6)
}

#' Benjamini-Hochberg correction across the orthogroups tested in a run
#'
#' `p_adj` corrects `p_value`, from the primary start, as always. With several starts,
#' `p_best_fits_adj` corrects `p_best_fits`, from the best alternative and best null fits
#' across starts (the stage 2 recommendation), over the same family: every orthogroup with
#' status `tested`. Any failed start makes an orthogroup `failed`, so every tested one has
#' `p_best_fits` when starts were added. Excluded and failed orthogroups get `NA`.
#'
#' @param results One row per orthogroup, with `status`, `p_value`, and, after several
#'   starts, `p_best_fits`.
#' @return `results` with `p_adj`, `p_adj_method`, `family_size`, and, when `p_best_fits`
#'   is present, `p_best_fits_adj`.
#' @keywords internal
.phylo_adjust <- function(results) {
  tested <- results$status == "tested"
  # With nothing tested (every orthogroup excluded or failed), there is no p_value column.
  bh <- function(p) {
    out <- rep(NA_real_, nrow(results))
    if (!is.null(p) && any(tested)) out[tested] <- stats::p.adjust(p[tested], method = "BH")
    out
  }
  results$p_adj <- bh(results$p_value)
  results$p_adj_method <- "BH"
  results$family_size <- sum(tested)
  if ("p_best_fits" %in% names(results)) results$p_best_fits_adj <- bh(results$p_best_fits)
  results
}

#' Prepare one orthogroup for an analysis: alignment QC, gene tree, branch mapping
#'
#' Shared by every phylogenetic method. `map_fun(hyp, present, gene_tree, mode)` maps the
#' hypothesis onto this orthogroup's branches (default: the foreground hypothesis). Against
#' a phylo_prepare folder, the tree must equal the one prepared: exactly, labels included,
#' when `ctx$compare_labels` is `TRUE` (BUSTED, which uses the prepared labels), otherwise
#' in topology only, since other analyses label branches their own way.
#'
#' @return A list. Either `done` (a finished outcome for an excluded or failed orthogroup),
#'   or `base`, `aln`, `info`, `flags`, `map`, `fg`, `seq_qc`, and `present`.
#' @keywords internal
.phylo_og_setup <- function(og, file, ctx, map_fun = NULL) {
  base <- list(orthogroup = og, stage = "analysis", alignment_md5 = if (file.exists(file)) unname(tools::md5sum(file)) else NA_character_)
  done <- function(status, reason, detail, extra = list(), branches = NULL, sequences = NULL) {
    list(done = list(row = .phylo_outcome(base, status, reason, detail, extra), branches = branches, sequences = sequences))
  }
  recorded <- ctx$prepared_md5[og]
  if (!is.null(ctx$prepared_md5)) {
    if (!file.exists(file)) return(done("failed", "prepared_alignment_missing", paste("phylo_prepare prepared this orthogroup, but its alignment is gone:", file)))
    if (!identical(unname(recorded), base$alignment_md5)) {
      return(done("failed", "prepared_alignment_mismatch", paste0("the alignment differs from the one phylo_prepare wrote (MD5 ", base$alignment_md5,
                                                                   ", recorded ", recorded, "): ", file)))
    }
  }
  aln <- .phylo_read_alignment(file)
  qc <- .phylo_check_alignment(aln, ctx$hyp$taxa, ctx$min_taxa, ctx$terminal_stops)
  if (!qc$ok) return(done("excluded", qc$reason, qc$detail))
  aln <- qc$aln
  present <- aln$taxon
  info <- c(as.list(qc$metrics), list(taxa_absent = paste(setdiff(ctx$hyp$taxa, present), collapse = ",")))
  seq_qc <- cbind(orthogroup = og, qc$sequences, stringsAsFactors = FALSE)

  gene_tree <- NULL
  gt_path <- .phylo_find_gene_tree(ctx$gene_tree_dir, og)
  if (!is.null(gt_path)) {
    if (is.na(gt_path)) return(done("excluded", "gene_tree_missing", paste("no gene tree for", og, "in", ctx$gene_tree_dir), info, sequences = seq_qc))
    g <- .phylo_try_gene_tree(gt_path, aln, ctx$aliases)
    if (is.null(g$tree)) return(done(g$status, g$reason, g$detail, info, sequences = seq_qc))
    gene_tree <- g$tree
  }
  map <- if (is.null(map_fun)) .phylo_map_foreground(ctx$hyp, present, gene_tree, ctx$gene_tree_mode) else
    map_fun(ctx$hyp, present, gene_tree, ctx$gene_tree_mode, ctx)
  info <- c(info, map$info)
  if (!map$ok) return(done("excluded", map$reason, map$detail, info, sequences = seq_qc))
  fg <- sort(map$branches$branch[map$branches$foreground], method = "radix")
  if (!is.null(ctx$prepared_tree_dir)) {
    expected <- file.path(ctx$prepared_tree_dir, paste0(og, ".nwk"))
    same <- if (!file.exists(expected)) FALSE else {
      prepared <- readLines(expected, warn = FALSE)
      if (isFALSE(ctx$compare_labels)) {
        unlabel <- function(x) gsub("\\{[A-Za-z]+\\}| #[0-9]+", "", x)
        identical(unlabel(prepared), unlabel(map$newick))
      } else identical(prepared, map$newick)
    }
    if (!same) {
      return(done("failed", "prepared_tree_mismatch", paste("the labelled tree differs from the one phylo_prepare wrote:", expected), info, sequences = seq_qc))
    }
  }
  flags <- qc$flags
  if (isTRUE(map$info$fg_absent_branches > 0)) flags <- c(flags, sprintf("foreground_branches_absent:%d", map$info$fg_absent_branches))
  if (isTRUE(map$info$gt_missing_species_splits > 0)) flags <- c(flags, "gene_tree_discordant")
  if (isTRUE(map$info$gt_discordant_near_foreground)) flags <- c(flags, "gene_tree_discordant_near_foreground")
  info <- c(info, list(n_fg_branches = length(fg), fg_branches = paste(fg, collapse = ",")))
  list(done = NULL, base = base, aln = aln, info = info, flags = flags, map = map, fg = fg, seq_qc = seq_qc, present = present,
       gene_tree = gene_tree)
}

#' Analyse one orthogroup
#' @keywords internal
.phylo_one <- function(og, file, ctx) {
  m <- .hyphy_methods[[ctx$method]]
  st <- .phylo_og_setup(og, file, ctx, m$map)
  if (!is.null(st$done)) return(st$done)
  base <- st$base; aln <- st$aln; info <- st$info; flags <- st$flags; map <- st$map; fg <- st$fg; seq_qc <- st$seq_qc
  done <- function(status, reason, detail, extra = list(), branches = NULL, sequences = NULL) {
    list(row = .phylo_outcome(base, status, reason, detail, extra), branches = branches, sequences = sequences)
  }

  dir <- .engine_dir(ctx$run_dir, "hyphy", og)
  on.exit(.engine_seal(dir), add = TRUE)
  aln_path <- file.path(dir, "alignment.fas")
  tree_path <- file.path(dir, "tree.nwk")
  record_path <- file.path(dir, "record.json")
  .phylo_write_alignment(aln, aln_path)
  writeLines(map$newick, tree_path)
  seeds <- c(ctx$seed, ctx$extra_seeds)
  record <- list(method = ctx$method, settings = ctx$settings, seed = ctx$seed, extra_seeds = ctx$extra_seeds,
                 hyphy_cpu = ctx$hyphy_cpu, hyphy_version = ctx$hyphy_version, hyphy_md5 = .md5(ctx$bin),
                 alignment_md5 = unname(tools::md5sum(aln_path)), tree_md5 = unname(tools::md5sum(tree_path)))
  record_json <- as.character(jsonlite::toJSON(record, auto_unbox = TRUE, pretty = TRUE, digits = NA))
  start_dirs <- c(dir, if (length(ctx$extra_seeds)) file.path(dir, paste0("start_seed", ctx$extra_seeds)))
  # HyPhy's outputs are reused only if they are the bytes accepted when the run finished.
  outputs_md5 <- file.path(dir, "outputs.md5")
  json_paths <- file.path(start_dirs, paste0(ctx$method, ".json"))
  reuse <- !ctx$overwrite && file.exists(record_path) &&
    identical(paste(readLines(record_path, warn = FALSE), collapse = "\n"), record_json) &&
    file.exists(outputs_md5) && !anyNA(.md5(json_paths)) && identical(readLines(outputs_md5, warn = FALSE), .md5(json_paths))
  branches <- cbind(orthogroup = og, map$branches, stringsAsFactors = FALSE)
  if (!reuse) {
    unlink(c(record_path, outputs_md5, file.path(dir, paste0(ctx$method, ".json"))))
    unlink(list.files(dir, pattern = "^start_seed", full.names = TRUE), recursive = TRUE)
  }
  starts <- list()
  for (k in seq_along(seeds)) {
    rel <- if (k == 1L) "" else "../"
    s <- if (reuse) .phylo_read_start(ctx, m, start_dirs[k]) else
      .phylo_start(ctx, m, start_dirs[k], seeds[k], paste0(rel, "alignment.fas"), paste0(rel, "tree.nwk"))
    if (!isTRUE(s$ok)) {
      return(done("failed", s$reason, paste0(if (k > 1L) sprintf("start with seed %d: ", seeds[k]), s$detail),
                  info, branches, seq_qc))
    }
    if (!identical(s$tested, fg)) {
      gone <- intersect(s$deleted, fg)
      if (length(gone) && all(s$tested %in% fg) && setequal(c(s$tested, gone), fg)) {
        return(done("excluded", "foreground_branch_zero_length", paste0(
          "HyPhy deleted requested branch(es) ", paste(gone, collapse = ","), " as zero-length (kill_zero_lengths = Yes), ",
          "so it would test only ", paste(s$tested, collapse = ","), ", a narrower hypothesis"), info, branches, seq_qc))
      }
      return(done("failed", "label_mismatch", paste0("HyPhy tested ", paste(s$tested, collapse = ","), "; dndsR labelled ", paste(fg, collapse = ",")),
                  info, branches, seq_qc))
    }
    if (!is.null(map$branches$set)) {
      ref <- sort(map$branches$branch[map$branches$set == "reference"], method = "radix")
      if (!identical(s$reference, ref)) {
        return(done("failed", "label_mismatch", paste0("HyPhy used reference ", paste(s$reference, collapse = ","),
                                                       "; dndsR labelled ", paste(ref, collapse = ",")), info, branches, seq_qc))
      }
    }
    starts[[k]] <- s
  }
  bv <- starts[[1]]$branch_values
  if (!is.null(bv)) {
    bv <- bv[match(branches$branch, bv$branch), setdiff(names(bv), "branch"), drop = FALSE]
    branches <- cbind(branches, bv, stringsAsFactors = FALSE)
  }
  if (!reuse) { writeLines(record_json, record_path); writeLines(.md5(json_paths), outputs_md5) }
  if (starts[[1]]$refit) flags <- c(flags, "hyphy_refit_after_negative_lrt")
  if (length(starts[[1]]$deleted)) flags <- c(flags, sprintf("hyphy_deleted_zero_length_branches:%d", length(starts[[1]]$deleted)))
  info$qc_flags <- paste(flags, collapse = ";")
  diag <- if (length(seeds) > 1L) .phylo_start_diagnostics(starts, seeds) else list(n_starts = 1L)
  row <- .phylo_outcome(base, "tested", NA_character_, NA_character_,
                        c(info, starts[[1]]$values, diag,
                          list(json = file.path("hyphy", og, basename(starts[[1]]$json)),
                               json_md5 = unname(tools::md5sum(starts[[1]]$json)))))
  list(row = row, branches = branches, sequences = seq_qc)
}

#' Resolve the inputs of an analysis: a phylo_prepare folder, or explicit files
#'
#' With `prepared_dir`, the alignments, species tree, and foreground come from
#' phylo_prepare's manifest, and must be unchanged since. `require_foreground = FALSE`
#' allows explicit inputs without a foreground file (analyses of all branches).
#' @keywords internal
.phylo_resolve_inputs <- function(prepared_dir, alignment_dir, species_tree_file, foreground_file, gene_tree_dir,
                                  gene_tree_mode, require_foreground = TRUE) {
  prepared <- NULL
  if (!is.null(prepared_dir)) {
    if (!is.null(alignment_dir) || !is.null(species_tree_file) || !is.null(foreground_file)) {
      stop("With prepared_dir, the alignments, species tree, and foreground come from phylo_prepare; do not give them too.", call. = FALSE)
    }
    prepared <- .phylo_read_manifest(prepared_dir)
    alignment_dir <- prepared$alignment_dir
    species_tree_file <- prepared$species_tree_file
    foreground_file <- prepared$foreground_file
    # The hypothesis must be the one prepared: same species tree and foreground files.
    for (what in c("species_tree", "foreground")) {
      file <- if (what == "species_tree") species_tree_file else foreground_file
      if (!identical(unname(tools::md5sum(file)), prepared$inputs[[what]]$md5)) {
        stop("The ", what, " in ", prepared_dir, " differs from the one phylo_prepare used. Rerun phylo_prepare.", call. = FALSE)
      }
    }
    if (is.null(gene_tree_dir)) gene_tree_dir <- prepared$gene_tree_dir
    if (is.null(gene_tree_mode)) gene_tree_mode <- prepared$gene_tree_mode
  }
  if (is.null(gene_tree_mode)) gene_tree_mode <- "topology"
  if (is.null(alignment_dir) || is.null(species_tree_file) || (require_foreground && is.null(foreground_file))) {
    stop("Give prepared_dir (from phylo_prepare), or alignment_dir, species_tree_file, and foreground_file.", call. = FALSE)
  }
  if (!is.null(gene_tree_dir) && !dir.exists(gene_tree_dir)) stop("Gene tree folder not found: ", gene_tree_dir, call. = FALSE)
  list(prepared = prepared, alignment_dir = alignment_dir, species_tree_file = species_tree_file,
       foreground_file = foreground_file, gene_tree_dir = gene_tree_dir, gene_tree_mode = gene_tree_mode)
}

#' Run a HyPhy method over a folder of orthogroup alignments
#' @keywords internal
.phylo_run <- function(method, alignment_dir, species_tree_file, foreground_file, gene_tree_dir,
                       output_dir, run_name, settings, seed, hyphy_cpu, threads, min_taxa,
                       terminal_stops, overwrite, hyphy, extra_seeds = NULL,
                       gene_tree_mode = NULL, prepared_dir = NULL, all_branches = FALSE) {
  .need_ape()
  m <- .hyphy_methods[[method]]
  early <- .phylo_prepared_state(prepared_dir)
  inp <- .phylo_resolve_inputs(prepared_dir, alignment_dir, species_tree_file, foreground_file, gene_tree_dir, gene_tree_mode,
                               require_foreground = !all_branches)
  prepared <- inp$prepared; alignment_dir <- inp$alignment_dir; species_tree_file <- inp$species_tree_file
  foreground_file <- inp$foreground_file; gene_tree_dir <- inp$gene_tree_dir; gene_tree_mode <- inp$gene_tree_mode
  gene_tree_mode <- match.arg(gene_tree_mode, c("topology", "report"))
  terminal_stops <- match.arg(terminal_stops, c("mask", "exclude"))
  seed <- as.integer(seed); hyphy_cpu <- as.integer(hyphy_cpu); threads <- max(1L, as.integer(threads))
  min_taxa <- as.integer(min_taxa)
  extra_seeds <- if (length(extra_seeds)) as.integer(extra_seeds) else integer()
  if (is.na(seed)) stop("seed must be an integer.", call. = FALSE)
  if (anyNA(extra_seeds) || seed %in% extra_seeds || anyDuplicated(extra_seeds)) {
    stop("extra_seeds must be distinct integers, different from seed.", call. = FALSE)
  }
  if (length(extra_seeds) && method != "busted") {
    stop("extra_seeds is available for phylo_busted only; use starting_points for HyPhy's own restarts.", call. = FALSE)
  }
  if (is.na(hyphy_cpu) || hyphy_cpu < 1L) stop("hyphy_cpu must be a positive integer.", call. = FALSE)
  if (is.na(min_taxa) || min_taxa < 3L) stop("min_taxa must be at least 3.", call. = FALSE)
  if (!grepl("^[A-Za-z0-9_.-]+$", run_name)) stop("run_name may contain only letters, digits, '.', '_' and '-'.", call. = FALSE)
  bin <- .hyphy_path(hyphy)
  version <- .hyphy_version(bin)
  if (!identical(version, .hyphy_validated_version)) {
    message("Note: HyPhy ", version, " has not been checked with dndsR, which was validated with ", .hyphy_validated_version, ".")
  }
  files <- if (is.null(prepared)) .phylo_list_alignments(alignment_dir) else .phylo_prepared_files(prepared)
  snapshot <- .phylo_snapshot(prepared_dir, inp, files, early)
  tree <- .phylo_read_species_tree(species_tree_file)
  hyp_ref <- NULL
  if (all_branches) {
    hyp <- .phylo_all_branches_hypothesis(tree)
  } else {
    hyp <- .phylo_read_foreground(foreground_file, tree, allow_reference = TRUE)
    hyp_ref <- .phylo_read_foreground(foreground_file, tree, set = "reference", allow_reference = TRUE)
    if (!is.null(hyp_ref) && method != "relax") {
      message("Note: the foreground file's reference rows are used only by phylo_relax; ", method, " ignores them.")
      hyp_ref <- NULL
    }
  }
  if (!length(files) && is.null(prepared)) stop("No alignments (.fa, .fas, .fasta, .fna) in ", alignment_dir, call. = FALSE)
  run_dir <- file.path(output_dir, run_name)
  dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
  ctx <- list(method = method, hyp = hyp, settings = settings, seed = seed, extra_seeds = extra_seeds,
              hyphy_cpu = hyphy_cpu, hyphy_version = version, bin = bin, run_dir = run_dir, min_taxa = min_taxa,
              terminal_stops = terminal_stops, overwrite = isTRUE(overwrite), gene_tree_dir = gene_tree_dir,
              gene_tree_mode = gene_tree_mode, aliases = NULL, hyp_ref = hyp_ref, all_branches = all_branches,
              compare_labels = method == "busted",
              prepared_tree_dir = if (is.null(prepared)) NULL else prepared$tree_dir,
              prepared_md5 = attr(files, "md5"))
  message(sprintf("[%s] %d orthogroups, HyPhy %s, %d at a time with %d HyPhy thread(s) each%s", method, length(files), version,
                  threads, hyphy_cpu, if (length(extra_seeds)) sprintf(", %d starts each", 1L + length(extra_seeds)) else ""))
  # The whole run holds the run's lock: engine folders (reusable fits) and the tables alike.
  .with_output_lock(run_dir, paste0(run_name, "_record.json"), {
    res <- .parallel_lapply(names(files), function(og) .phylo_one(og, files[[og]], ctx), threads = threads, what = method)

    rows <- lapply(res, `[[`, "row")
    if (!is.null(prepared)) {
      pre <- prepared$summary[prepared$summary$status != "prepared", , drop = FALSE]
      keep <- intersect(c("orthogroup", "status", "reason", "exclusion_basis", "detail", "n_taxa", "taxa_absent"), names(pre))
      rows <- c(rows, lapply(seq_len(nrow(pre)), function(i) c(as.list(pre[i, keep, drop = FALSE]), list(stage = "prepare"))))
    }
    results <- .phylo_bind_rows(rows)
    results <- results[order(results$orthogroup, method = "radix"), , drop = FALSE]
    results <- .phylo_adjust(results)
    tested <- results$status == "tested"
    results$method <- method
    first <- c("orthogroup", "method", "status", "stage", "reason", "exclusion_basis", "detail", "n_taxa", "n_codons",
               "taxa_absent", "n_fg_branches", "fg_branches", "lrt", "p_value", "p_adj", "p_adj_method", "family_size")
    results <- results[, c(intersect(first, names(results)), setdiff(names(results), first)), drop = FALSE]
    if ("p_best_fits_adj" %in% names(results)) {   # beside p_best_fits, which it corrects
      rest <- setdiff(names(results), "p_best_fits_adj")
      at <- match("p_best_fits", rest)
      results <- results[, c(rest[seq_len(at)], "p_best_fits_adj", rest[-seq_len(at)]), drop = FALSE]
    }
    results <- .calibration_column(results, method)
    branches <- .phylo_bind_rows(lapply(res, `[[`, "branches"))
    if (!is.null(m$adjust_branches) && nrow(branches)) branches <- m$adjust_branches(branches, results)
    branches <- .phylo_with_columns(branches, names(.phylo_empty_branches()))
    sequences <- .phylo_with_columns(.phylo_bind_rows(lapply(res, `[[`, "sequences")), .phylo_sequence_columns)

    out_file <- function(what, ext = "tsv") file.path(run_dir, sprintf("%s_%s.%s", run_name, what, ext))
    write_tsv <- function(x, path) utils::write.table(x, .out(path), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    # Run-level tables are one published unit with a record (R/utils_records.R): a rerun that
    # writes fewer optional tables retires the earlier ones, and a failed run leaves the previous set.
    .publish_scope(dir = run_dir, record_file = file.path(run_dir, paste0(run_name, "_record.json")), step = "phylo_run",
                   snapshot = snapshot, settings = list(method = method, settings = settings, seed = seed, extra_seeds = extra_seeds, hyphy_cpu = hyphy_cpu, min_taxa = min_taxa, terminal_stops = terminal_stops), identities = list(hyphy = version, prepared_provenance_md5 = if (is.null(prepared)) NULL else prepared$provenance_md5), expr = {
      write_tsv(results, out_file("results"))
      write_tsv(branches, out_file("branches"))
      write_tsv(sequences, out_file("sequences"))

      label <- ifelse(results$status == "tested", "tested", paste0(results$status, ":", results$reason))
      absent <- strsplit(ifelse(is.na(results$taxa_absent), "", results$taxa_absent), ",")
      presence <- vapply(hyp$taxa, function(tx) sum(tested & !vapply(absent, function(a) tx %in% a, logical(1))), integer(1))
      version_of <- function(pkg) if (requireNamespace(pkg, quietly = TRUE)) as.character(utils::packageVersion(pkg)) else NA_character_
      prov <- list(
        analysis = method, dndsR = version_of("dndsR"), r = paste(R.version$major, R.version$minor, sep = "."),
        ape = version_of("ape"), hyphy_version = version, hyphy_validated_version = .hyphy_validated_version,
        hyphy_path = bin, settings = settings, random_seed = seed, extra_seeds = extra_seeds, hyphy_cpu = hyphy_cpu,
        reproducibility = paste("Results are reproducible for the same HyPhy build, settings, random_seed, and hyphy_cpu.",
                                "threads only sets how many orthogroups run at once. p_value and p_adj always come",
                                "from random_seed; with extra seeds, p_best_fits and p_best_fits_adj combine every start."),
        min_taxa = min_taxa, terminal_stops = terminal_stops,
        gene_tree_mode = if (is.null(gene_tree_dir)) NA_character_ else gene_tree_mode,
        species_tree = list(path = species_tree_file, md5 = unname(tools::md5sum(species_tree_file))),
        foreground = if (is.null(foreground_file)) list(all_branches = TRUE) else
          list(path = foreground_file, md5 = unname(tools::md5sum(foreground_file)), hypothesis = hyp$spec,
               foreground_taxa = hyp$foreground_taxa, reference = if (is.null(hyp_ref)) NULL else hyp_ref$spec),
        gene_tree_dir = gene_tree_dir, alignment_dir = alignment_dir, prepared_dir = prepared_dir,
        prepared_provenance_md5 = if (is.null(prepared)) NULL else prepared$provenance_md5,
        multiple_testing = c(list(method = "BH", family = "orthogroups with status 'tested' in this run, under one foreground hypothesis and one set of settings",
                                  family_size = sum(tested)), m$testing),
        counts = as.list(table(label)), exclusions_by_basis = as.list(table(results$exclusion_basis[!tested])),
        tested_orthogroups_per_taxon = as.list(presence),
        calibration = .calibration_notes(method, results),
        alignment_check = .alignment_check(results),
        ascertainment = "Only single-copy orthogroups that pass QC and keep the foreground identifiable are tested. Excluded and failed orthogroups are listed with reasons; conclusions apply to the tested set only."
      )
      writeLines(jsonlite::toJSON(prov, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null"), .out(out_file("provenance", "json")))
    })
  })

  message(sprintf("[%s] tested %d, excluded %d, failed %d. Results: %s", method, sum(tested),
                  sum(results$status == "excluded"), sum(results$status == "failed"), out_file("results")))
  if (any(!tested)) {
    tab <- table(sprintf("%s:%s (%s, %s)", results$status[!tested], results$reason[!tested], results$exclusion_basis[!tested], results$stage[!tested]))
    message(paste0("  ", names(tab), ": ", as.integer(tab), collapse = "\n"))
  }
  if (any(results$status == "failed")) {
    warning(sum(results$status == "failed"), " orthogroup(s) failed and are not in the multiple-testing family. See ",
            out_file("results"), call. = FALSE)
  }
  if (any(tested)) .calibration_warn(method, results)
  if (any(tested)) .alignment_check_warn(method, results)
  invisible(results)
}
