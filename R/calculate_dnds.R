#' Calculate dN/dS in batch or single mode using orthologr
#'
#' Wraps \code{orthologr::dNdS()} to provide batch execution, sensible defaults,
#' reproducible container-friendly behavior, and standardized output locations.
#'
#' This function supports two input styles:
#' \itemize{
#'   \item \strong{Single mode}: provide \code{query_seq} and \code{subject_seq} paths
#'     (CDS or protein FASTAs depending on \code{seq_type}).
#'   \item \strong{Batch mode}: provide comparison_file.
#' }
#'
#' @param comparison_file Path to a whitespace-delimited (tabs/spaces) file OR a data.frame
#'   describing comparisons (batch mode).
#'   Must include columns: comparison_name, query_fasta, query_gff, subject_fasta, subject_gff.
#'   Additional columns are allowed and ignored.
#'
#'   Notes:
#'   - query_gff/subject_gff are accepted for consistency with other dndsR steps but are not used here.
#'   - For a simpler FASTA-only batch wrapper (no GFF columns), use seq_list_file (see below).
#'
#' @param seq_list_file Path to a whitespace-delimited (tabs/spaces) file OR a data.frame
#'   describing FASTA pairs to run with orthologr in batch.
#'   Must include columns: comparison_name, query_seq, subject_seq.
#'   These files are used directly as inputs to orthologr::dNdS() (CDS by default; set seq_type="protein" for proteins).
#'
#' @param comparison_name Name for the comparison (single mode). Used as the per-comparison
#'   folder name under \code{output_dir} and as the output TSV basename.
#' @param query_seq Path to the query sequence FASTA for \code{orthologr::dNdS()}
#'   (single mode). Required for single mode.
#' @param subject_seq Path to the subject sequence FASTA for \code{orthologr::dNdS()}
#'   (single mode). Required for single mode.
#'
#' @param query_fasta Path to the original query FASTA used only to derive the expected
#'   per-comparison sequence FASTA in batch mode.
#' @param subject_fasta Path to the original subject FASTA used only to derive the expected
#'   per-comparison sequence FASTA in batch mode.
#'
#' @param output_dir Root directory containing per-comparison folders. Each run uses
#'   \code{file.path(output_dir, comparison_name)}.
#' @param overwrite Logical; if \code{FALSE}, skip a comparison when the output TSV already exists.
#'   Default \code{FALSE}.
#'
#' @param seq_type Character; sequence type passed to \code{orthologr::dNdS()}.
#'   Must be \code{"cds"} or \code{"protein"}. When \code{"cds"}, input files must be CDS nucleotide
#'   FASTAs. When \code{"protein"}, input files must be protein FASTAs.
#' @param cds_suffix Filename suffix used in batch mode when \code{seq_type="cds"}.
#'   Default \code{"_CDS.fasta"}.
#' @param protein_suffix Filename suffix used in batch mode when \code{seq_type="protein"}.
#'   Default \code{"_AA.fasta"}.
#'
#' @param comp_cores Integer number of CPU cores to pass to \code{orthologr::dNdS()} as
#'   \code{comp_cores}. Default 4.
#' @param aligner Character. Aligner passed to \code{orthologr::dNdS()} (e.g. \code{"diamond"} or \code{"blast"}).
#'   If \code{"diamond"}, the \code{diamond} binary must be available on \code{PATH}.
#' @param sensitivity_mode Character. Passed to \code{orthologr::dNdS()} as \code{sensitivity_mode}.
#' @param dnds_method Character. Passed to \code{orthologr::dNdS()} as \code{dnds_est.method}.
#'
#' @param ... Additional arguments forwarded to \code{orthologr::dNdS()}. Only named arguments
#'   matching \code{formals(orthologr::dNdS)} are forwarded. If an argument overlaps a default
#'   set by this wrapper, it will override the wrapper default, except for \code{query_file},
#'   \code{subject_file}, and \code{seq_type} which are controlled by this wrapper.
#'
#' @details
#' \strong{Output path:} for each comparison, results are written to
#' \code{file.path(output_dir, comparison_name, paste0(comparison_name, "_dnds.tsv"))}.
#'
#' \strong{Batch mode file resolution:} when \code{query_fasta}/\code{subject_fasta} are used,
#' the input FASTAs are resolved as:
#' \itemize{
#'   \item \code{file.path(output_dir, comparison_name, paste0(basename(query_fasta), <suffix>))}
#'   \item \code{file.path(output_dir, comparison_name, paste0(basename(subject_fasta), <suffix>))}
#' }
#' where \code{<suffix>} is \code{cds_suffix} or \code{protein_suffix} depending on \code{seq_type}.
#'
#' This function requires the \pkg{orthologr} package. For Biostrings >= 2.77.1, alignment helpers
#' were moved into \pkg{pwalign}; ensure \pkg{pwalign} is installed if your \pkg{orthologr} version uses it.
#' We provide a patched orthologr version in the Docker image.
#'
#' \strong{Provenance:} each result has a \code{<comparison_name>_dnds_provenance.json} file
#' recording software versions, parameters, and MD5 hashes of the sequence inputs. If a
#' result already exists and \code{overwrite = FALSE}, it is kept, but dndsR says so if the
#' hashes no longer match or if the result predates this record.
#'
#' Any orthologr output files about discarded sequences are written in the comparison folder.
#'
#' @return (Invisibly) a character vector of output TSV paths (batch mode), or a single output TSV path
#'   (single mode). Missing inputs are an error.
#' @export
calculate_dnds <- function(comparison_file = NULL,
                           seq_list_file = NULL,
                           comparison_name = NULL,
                           query_seq = NULL,
                           subject_seq = NULL,
                           query_fasta = NULL,
                           subject_fasta = NULL,
                           output_dir = getwd(),
                           overwrite = FALSE,
                           seq_type = c("cds", "protein"),
                           cds_suffix = "_CDS.fasta",
                           protein_suffix = "_AA.fasta",
                           comp_cores = 4,
                           aligner = "diamond",
                           sensitivity_mode = "fast",
                           dnds_method = "Comeron",
                           ...) {

  seq_type <- match.arg(seq_type)
  if (!is.null(comparison_file) && !is.null(seq_list_file)) {
    stop("Supply only one of comparison_file (batch mode) or seq_list_file (FASTA-only list mode).", call. = FALSE)
  }

  dots <- list(...)
  dots[c("threads", "verbose")] <- NULL

  # ---- dependency guards ----
  .need_pkg <- function(pkg, msg = NULL) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      if (is.null(msg)) {
        msg <- sprintf(
          "Package '%s' is required for this step. Install it or run inside the dndsR container.",
          pkg
        )
      }
      stop(msg, call. = FALSE)
    }
  }

  .need_pkg(
    "orthologr",
    paste0(
      "This step needs 'orthologr'. Install via remotes::install_github('drostlab/orthologr') ",
      "or run inside the dndsR container (recommended)."
    )
  )
  
  if (requireNamespace("Biostrings", quietly = TRUE) &&
      utils::packageVersion("Biostrings") >= "2.77.1") {
    .need_pkg(
      "pwalign",
      paste0(
        "Biostrings >= 2.77.1 moved pairwiseAlignment()/pattern()/subject()/writePairwiseAlignments() ",
        "into the 'pwalign' package."
      )
    )
  }
  
  # ---- Optional: if using DIAMOND, confirm the binary is on PATH ----
  if (identical(tolower(aligner), "diamond")) {
    if (Sys.which("diamond") == "") {
      stop(
        "aligner='diamond' but the DIAMOND binary was not found on PATH.\n",
        "Install DIAMOND >= 2.1.8 or run inside the dndsR container.",
        call. = FALSE
      )
    }
  }

  # ---- helper: read comparison table (whitespace-delimited) ----
  .read_comparisons <- function(x) {

    # ---- helper: read whitespace-delimited ----
    read_ws <- function(hdr) {
      .read_names_table(
        x,
        header = hdr,
        sep = "",
        quote = "\"",
        stringsAsFactors = FALSE,
        comment.char = "",
        strip.white = TRUE,
        blank.lines.skip = TRUE,
        check.names = FALSE
      )
    }
  
    # ---- data.frame passthrough ----
    if (is.data.frame(x)) {
      df <- x
    } else {
  
      # ---- peek first non-empty line to detect header ----
      first_line <- ""
      con <- file(x, open = "r")
      on.exit(close(con), add = TRUE)
  
      while (length(first_line) == 0) {
        first_line <- readLines(con, n = 1)
        if (length(first_line) == 0) break
        first_line <- trimws(first_line)
        if (first_line == "") first_line <- ""
      }
  
      has_header <- FALSE
      if (nzchar(first_line)) {
        toks <- strsplit(first_line, "\\s+")[[1]]
        has_header <- any(toks %in% c(
          "comparison_name",
          "query_fasta", "subject_fasta",
          "query_gff", "subject_gff"
        ))
      }
  
      df <- read_ws(has_header)
    }
  
    # ---- ensure comparison_name exists ----
    if (!("comparison_name" %in% names(df))) {
      if (ncol(df) >= 1) {
        names(df)[1] <- "comparison_name"
      }
    }
  
    if (!("comparison_name" %in% names(df))) {
      stop(
        "comparison_file must include a 'comparison_name' column ",
        "(or be headerless with comparison_name in column 1).",
        call. = FALSE
      )
    }

    # ensure required columnts exist
    needed <- c("comparison_name", "query_fasta", "subject_fasta", "query_gff", "subject_gff")

    # headerless 5-column schema inference: comparison_name, query_fasta, query_gff, subject_fasta, subject_gff
    headerless_like <- !any(grepl("^(query_|subject_)", names(df)))
    if (!all(needed %in% names(df)) && headerless_like && ncol(df) >= 5) {
      names(df)[1:5] <- c("comparison_name", "query_fasta", "query_gff", "subject_fasta", "subject_gff")
    }

    if (!all(needed %in% names(df))) {
      stop(
        paste0(
          "comparison_file must include columns:\n",
          "* comparison_name, query_fasta, query_gff, subject_fasta, subject_gff\n",
          "For FASTA-only batch execution, use seq_list_file with columns:\n",
          "* comparison_name, query_seq, subject_seq"
        ),
        call. = FALSE
      )
    }
    
    df
  }

  # ---- helper: read FASTA-only list (comparison_name, query_seq, subject_seq) ----
  .read_seq_list <- function(x) {

    read_ws <- function(hdr) {
      .read_names_table(
        x,
        header = hdr,
        sep = "",
        quote = "\"",
        stringsAsFactors = FALSE,
        comment.char = "",
        strip.white = TRUE,
        blank.lines.skip = TRUE,
        check.names = FALSE
      )
    }

    if (is.data.frame(x)) {
      df <- x
    } else {

      first_line <- ""
      con <- file(x, open = "r")
      on.exit(close(con), add = TRUE)

      while (length(first_line) == 0) {
        first_line <- readLines(con, n = 1)
        if (length(first_line) == 0) break
        first_line <- trimws(first_line)
        if (first_line == "") first_line <- ""
      }

      has_header <- FALSE
      if (nzchar(first_line)) {
        toks <- strsplit(first_line, "\\s+")[[1]]
        has_header <- any(toks %in% c("comparison_name", "query_seq", "subject_seq"))
      }

      df <- read_ws(has_header)
    }

    if (!("comparison_name" %in% names(df)) && ncol(df) >= 1) names(df)[1] <- "comparison_name"
    if (!("query_seq" %in% names(df)) && ncol(df) >= 2) names(df)[2] <- "query_seq"
    if (!("subject_seq" %in% names(df)) && ncol(df) >= 3) names(df)[3] <- "subject_seq"

    needed <- c("comparison_name", "query_seq", "subject_seq")
    if (!all(needed %in% names(df))) {
      stop(
        "seq_list_file must include columns: comparison_name, query_seq, subject_seq (headerless 3-column files are OK).",
        call. = FALSE
      )
    }

    df
  }

  # ---- helper: resolve input FASTA paths for a comparison ----
  .resolve_inputs <- function(comp, comp_dir, row) {
    # single mode wins if provided (and non-empty)
    if ("query_seq" %in% names(row) && "subject_seq" %in% names(row)) {
      qs <- row[["query_seq"]]
      ss <- row[["subject_seq"]]
      if (!is.na(qs) && nzchar(qs) && !is.na(ss) && nzchar(ss)) {
        return(list(
          query_file = normalizePath(qs),
          subject_file = normalizePath(ss),
          mode = "single"
        ))
      }
    }

    # batch mode: derive from query_fasta/subject_fasta basename + suffix
    if (!("query_fasta" %in% names(row)) || !("subject_fasta" %in% names(row))) {
      return(list(query_file = NA_character_, subject_file = NA_character_, mode = "none"))
    }

    qfa <- row[["query_fasta"]]
    sfa <- row[["subject_fasta"]]
    if (is.na(qfa) || !nzchar(qfa) || is.na(sfa) || !nzchar(sfa)) {
      return(list(query_file = NA_character_, subject_file = NA_character_, mode = "none"))
    }

    q_base <- tools::file_path_sans_ext(basename(qfa))
    s_base <- tools::file_path_sans_ext(basename(sfa))

    suffix <- if (seq_type == "cds") cds_suffix else protein_suffix

    q_in <- file.path(comp_dir, paste0(q_base, suffix))
    s_in <- file.path(comp_dir, paste0(s_base, suffix))
    # Two genomes with one file name share one extracted file, which holds only one of them (v0.2.0 to
    # v0.4.0 made such files without complaint).
    gff <- function(key) if (key %in% names(row) && !is.na(row[[key]])) as.character(row[[key]]) else ""
    .stop_shared_outputs(data.frame(cds_path = c(q_in, s_in), fasta = c(qfa, sfa), gff = c(gff("query_gff"), gff("subject_gff"))))

    list(
      query_file = normalizePath(q_in, mustWork = FALSE),
      subject_file = normalizePath(s_in, mustWork = FALSE),
      mode = "batch"
    )
  }

  # ---- helper: one comparison ----
  run_dnds <- function(comparison_basename, row) {
    comp_dir <- file.path(output_dir, comparison_basename)
    dir.create(comp_dir, showWarnings = FALSE, recursive = TRUE)

    out_tsv <- file.path(comp_dir, paste0(comparison_basename, "_dnds.tsv"))
    prov_json <- file.path(comp_dir, paste0(comparison_basename, "_dnds_provenance.json"))

    inp <- .resolve_inputs(comparison_basename, comp_dir, row)
    q_in <- inp$query_file
    s_in <- inp$subject_file

    if (!isTRUE(overwrite) && file.exists(out_tsv) && file.info(out_tsv)$size > 0) {
      why <- .provenance_mismatch(prov_json, q_in, s_in)
      if (.dnds_ids_look_damaged(out_tsv, q_in, s_in)) {
        warning(comparison_basename, ": the existing ", basename(out_tsv), " has gene IDs that are not sequence names in ",
                "the inputs (a defect in dndsR v0.2.0 to v0.4.0, or changed inputs). Do not use it; run with --overwrite.", call. = FALSE)
      }
      if (is.null(why)) {
        message("Skipping ", comparison_basename, " (exists; inputs unchanged).")
      } else {
        message("Keeping existing result for ", comparison_basename, ", but ", why,
                ". It may not reflect current inputs or fixes. Use --overwrite to recalculate.")
      }
      return(out_tsv)
    }

    if (!nzchar(q_in) || !nzchar(s_in) || !file.exists(q_in) || !file.exists(s_in)) {
      stop(
        "Sequence files not found for ", comparison_basename, " (mode=", inp$mode, ").\n",
        "* query_file:   ", q_in, "\n",
        "* subject_file: ", s_in, "\n",
        "Run extract_cds first, and check that output_dir matches.",
        call. = FALSE
      )
    }

    # defaults you provide
    args <- list(
      query_file         = normalizePath(q_in),
      subject_file       = normalizePath(s_in),
      aligner            = aligner,
      sensitivity_mode   = sensitivity_mode,
      seq_type           = seq_type,
      format             = "fasta",
      ortho_detection    = "RBH",
      delete_corrupt_cds = TRUE,
      eval               = "1E-5",
      aa_aln_type        = "pairwise",
      aa_aln_tool        = "NW",
      codon_aln_tool     = "pal2nal",
      dnds_est.method    = dnds_method,
      comp_cores         = as.integer(comp_cores),
      quiet              = TRUE,
      clean_folders      = FALSE,
      print_citation     = FALSE
    )

    # user-supplied overrides / additions
    user <- dots
    if (length(user)) {
      nms <- names(user)

      # Drop unnamed/invalid extras
      if (is.null(nms)) {
        user <- list()
      } else {
        keep <- nzchar(nms) & !is.na(nms)
        if (!all(keep)) {
          message("Ignoring ", sum(!keep), " unnamed/invalid extra argument(s) passed via '...'.")
          user <- user[keep]
          nms  <- names(user)
        }
      }

      if (length(user)) {
        # Prevent desync: these are controlled by wrapper
        if ("seq_type" %in% names(user)) {
          message("Ignoring ...$seq_type (use calculate_dnds(seq_type=...) instead).")
          user$seq_type <- NULL
        }
        if ("query_file" %in% names(user)) {
          message("Ignoring ...$query_file (use query_seq/subject_seq in single mode instead).")
          user$query_file <- NULL
        }
        if ("subject_file" %in% names(user)) {
          message("Ignoring ...$subject_file (use query_seq/subject_seq in single mode instead).")
          user$subject_file <- NULL
        }

        # Only forward arguments orthologr::dNdS knows
        dnds_formals <- names(formals(orthologr::dNdS))
        nms <- names(user)
        if (!all(nms %in% dnds_formals)) {
          stop("Not an option of calculate_dnds or orthologr::dNdS: ",
               paste(setdiff(nms, dnds_formals), collapse = ", "), call. = FALSE)
        }

        overlap <- intersect(names(user), names(args))
        if (length(overlap)) {
          message("Overriding defaults: ", paste(overlap, collapse = ", "))
          args[overlap] <- user[overlap]
        }

        extra <- setdiff(names(user), names(args))
        if (length(extra)) {
          args <- c(args, user[extra])
        }
      }
    }

    message(
      "[calculate_dnds] Running dN/dS for: ", comparison_basename,
      " (seq_type=", seq_type, ", mode=", inp$mode, ")"
    )

    # orthologr writes files about discarded sequences to the working directory.
    previous_wd <- setwd(comp_dir)
    on.exit(setwd(previous_wd), add = TRUE)
    # orthologr sees temporary, parser-safe identifiers (see R/ids.R); originals are restored below. The
    # copies keep the input file names, which orthologr uses to name its files of discarded sequences.
    safe_dir <- tempfile("dndsr-ids-")
    dir.create(file.path(safe_dir, "query"), recursive = TRUE)
    dir.create(file.path(safe_dir, "subject"))
    on.exit(unlink(safe_dir, recursive = TRUE), add = TRUE)
    safe_names <- sub("\\.gz$", "", basename(c(q_in, s_in)))
    # orthologr names working files by file name alone: the two must differ.
    if (safe_names[1] == safe_names[2]) safe_names <- paste0(c("query_", "subject_"), safe_names)
    safe <- c(query = file.path(safe_dir, "query", safe_names[1]), subject = file.path(safe_dir, "subject", safe_names[2]))
    maps <- list(query = .write_safe_fasta(q_in, safe[["query"]], "dndsrq"),
                 subject = .write_safe_fasta(s_in, safe[["subject"]], "dndsrs"))
    call_args <- args
    # Only files this run writes are restored: earlier copies of the same files are removed first (they are
    # being replaced), and restoration also happens if the run stops.
    run_dir <- getwd()                   # comp_dir as an absolute path: we are in it
    written <- file.path(run_dir, paste0(safe_names, "_corrupted_cds_seqs.fasta"))
    alignments <- file.path(run_dir, "orthologr_alignment_files")
    # orthologr treats any truthy value (1, "TRUE") as yes: pass it a plain logical and act on the same one.
    if (!is.null(args$store_locally)) args$store_locally <- call_args$store_locally <- isTRUE(as.logical(args$store_locally))
    if (!isTRUE(args$store_locally)) alignments <- character(0)   # this run writes none: leave earlier ones
    unlink(c(written, alignments), recursive = TRUE)
    on.exit(.restore_fasta_ids(c(written[file.exists(written)],
                                 unlist(lapply(alignments, list.files, recursive = TRUE, full.names = TRUE))), maps), add = TRUE)
    call_args$query_file <- safe[["query"]]
    call_args$subject_file <- safe[["subject"]]
    res <- tryCatch(do.call(orthologr::dNdS, call_args),
                    error = function(e) {
                      msg <- conditionMessage(e)
                      msg <- gsub(safe[["query"]], q_in, gsub(safe[["subject"]], s_in, msg, fixed = TRUE), fixed = TRUE)
                      stop(msg, call. = FALSE)
                    },
                    finally = setwd(previous_wd))
    # Restore the original names, and check them, before anything is written.
    res <- .restore_id_columns(res, maps, comparison_basename)
    .check_dnds_ids(res, q_in, s_in, comparison_basename)

    utils::write.table(
      res,
      file = out_tsv,
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )

    jsonlite::write_json(
      .dnds_provenance(q_in, s_in, args),
      prov_json, auto_unbox = TRUE, pretty = TRUE, null = "null"
    )

    .report_dnds_reliability(.dnds_reliability(res$dS, res$dNdS), comparison_basename)
    message("[calculate_dnds] Finished: ", comparison_basename)
    out_tsv
  }
  
  # ---- batch vs single ----
  out_paths <- character(0)

  if (!is.null(comparison_file)) {
    df <- .read_comparisons(comparison_file)

    for (i in seq_len(nrow(df))) {
      comp <- df$comparison_name[i]
      row  <- as.list(df[i, , drop = FALSE])

      out <- run_dnds(comparison_basename = comp, row = row)
      if (!is.null(out)) out_paths <- c(out_paths, out)
    }

    message("All dN/dS calculations complete.")
    return(invisible(out_paths))
  }

  if (!is.null(seq_list_file)) {
    df <- .read_seq_list(seq_list_file)

    for (i in seq_len(nrow(df))) {
      comp <- df$comparison_name[i]
      row  <- as.list(df[i, , drop = FALSE])

      out <- run_dnds(comparison_basename = comp, row = row)
      if (!is.null(out)) out_paths <- c(out_paths, out)
    }

    message("All dN/dS calculations complete.")
    return(invisible(out_paths))
  }

  # ---- single mode ----
  if (is.null(comparison_name) || !nzchar(comparison_name)) {
    stop("In single mode, supply comparison_name.", call. = FALSE)
  }

  # single mode if query_seq+subject_seq supplied; otherwise batch mode needs query_fasta+subject_fasta
  if (!is.null(query_seq) && !is.null(subject_seq) && nzchar(query_seq) && nzchar(subject_seq)) {
    row <- list(query_seq = query_seq, subject_seq = subject_seq)
  } else {
    if (is.null(query_fasta) || is.null(subject_fasta) || !nzchar(query_fasta) || !nzchar(subject_fasta)) {
      stop(
        paste0(
          "In single mode, supply either:\n",
          "* query_seq + subject_seq (single mode), OR\n",
          "* query_fasta + subject_fasta (batch mode)."
        ),
        call. = FALSE
      )
    }
    row <- list(query_fasta = query_fasta, subject_fasta = subject_fasta)
  }

  out <- run_dnds(comparison_basename = comparison_name, row = row)
  message("All dN/dS calculations complete.")
  invisible(out)
}

# The last check before a table is written (and the test of existing tables): every ID must be one of the
# input sequence names. With temporary identifiers (R/ids.R) a failure here means something else went wrong.
.stop_dnds_ids <- function(comparison, detail) {
  stop(comparison, ": the gene IDs in the results do not match the input sequences, so no table was written (",
       detail, "). Please report this with your sequence names.", call. = FALSE)
}

.check_dnds_ids <- function(res, query_file, subject_file, comparison) {
  known <- function(path) .fasta_headers(path)$names
  bad <- c(query = sum(!as.character(res$query_id) %in% known(query_file)),
           subject = sum(!as.character(res$subject_id) %in% known(subject_file)))
  if (any(bad > 0)) .stop_dnds_ids(comparison, paste(sprintf("%d of %d %s IDs unknown", bad, nrow(res), names(bad))[bad > 0], collapse = "; "))
  invisible(TRUE)
}

# TRUE if an existing dN/dS table has IDs that are not sequence names of the present inputs. FALSE when it
# cannot be checked (inputs or columns absent).
.dnds_ids_look_damaged <- function(table_file, query_file, subject_file) {
  if (is.na(query_file) || is.na(subject_file) || !file.exists(query_file) || !file.exists(subject_file)) return(FALSE)
  t <- tryCatch(.read_id_table(table_file, quote = "", comment.char = "", stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(t) || !all(c("query_id", "subject_id") %in% names(t))) return(FALSE)
  !all(t$query_id %in% .fasta_headers(query_file)$names) || !all(t$subject_id %in% .fasta_headers(subject_file)$names)
}
