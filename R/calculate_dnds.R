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
#'   Two optional columns turn on the McDonald-Kreitman test for a comparison:
#'   \code{snp_file} (a VCF or BED of SNP positions) and \code{snp_side}
#'   (\code{"query"} or \code{"subject"}, whose genome shares the SNP coordinates).
#'   When they are present, \code{<comparison>_mk.tsv} and \code{<comparison>_mk_pooled.tsv}
#'   are written beside the dN/dS outputs. See \code{docs/mcdonald-kreitman.md}.
#'   Additional columns are allowed and ignored in a file with a header row. In a
#'   headerless file, columns 6 and 7 are read as \code{snp_file} and \code{snp_side},
#'   so a headerless file should have exactly 5 columns, or 7 for MK.
#'
#'   Notes:
#'   - query_gff/subject_gff are accepted for consistency with other dndsR steps; MK needs the
#'     SNP side's GFF3, so keep it in place when using snp_file.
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
#' @param overwrite Logical. With \code{FALSE} (default), an existing result is reused only
#'   if its record (\code{<comparison>_dnds_record.json}) shows it was made from the same CDS,
#'   genomes, annotations, effective settings and software; otherwise the run stops and says
#'   what differs. A result without a record (made by an older dndsR, or by a run that did not
#'   finish) is never reused. \code{TRUE} always recomputes.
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
#' @param unique_pairs Logical. In batch mode, skip a comparison whose two genomes
#'   already appeared in the file, in either order. A multi-species file that lists every
#'   ordered pair, such as `A_v_B` and `B_v_A`, then runs each unordered pair once, which
#'   halves the work and avoids a second, direction-dependent estimate of the same pair.
#'   The first row for a pair is kept and the later ones are reported. Default `FALSE`,
#'   which runs every row as written.
#' @param aligner Character. Aligner passed to \code{orthologr::dNdS()} (e.g. \code{"diamond"} or \code{"blast"}).
#'   If \code{"diamond"}, the \code{diamond} binary must be available on \code{PATH}.
#' @param sensitivity_mode Character. Passed to \code{orthologr::dNdS()} as \code{sensitivity_mode}.
#' @param dnds_method Character. How dN and dS are estimated for each ortholog pair.
#'   \code{"Comeron"} (default; Comeron 1995, computed in orthologr). Or one of these, computed
#'   with KaKs_Calculator 2.0 on the same codon alignments: \code{"NG"} (Nei and Gojobori
#'   1986), \code{"LWL"} (Li, Wu and Luo 1985), \code{"LPB"} (Li 1993; Pamilo and Bianchi
#'   1993), \code{"MLWL"} (Tzeng et al. 2004), \code{"YN"} (Yang and Nielsen 2000), or
#'   \code{"MYN"} (Zhang et al. 2006). Ortholog detection and alignment do not depend on the
#'   method. KaKs_Calculator writes "NA" for a value of 0; dndsR reports 0 where the
#'   alignment shows it must be. Validation and known differences from PAML:
#'   \code{docs/validation/estimators.md}.
#' @param kaks_calculator Path to the KaKs_Calculator executable, if not on \code{PATH}.
#'   Used only by methods other than \code{"Comeron"}.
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
#' recording software versions, parameters, and MD5 hashes of the sequence inputs, and a
#' \code{<comparison_name>_dnds_record.json} that identifies it for reuse and for later steps.
#' In batch mode, the CDS must be the ones \code{extract_cds} made from this comparison file's
#' genomes and GFFs; otherwise the run stops.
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
                           unique_pairs = FALSE,
                           aligner = "diamond",
                           sensitivity_mode = "fast",
                           dnds_method = "Comeron",
                           kaks_calculator = NULL,
                           ...) {

  seq_type <- match.arg(seq_type)
  if (!is.character(dnds_method) || length(dnds_method) != 1L || !dnds_method %in% .dnds_methods()) {
    stop("dnds_method must be one of: ", paste(.dnds_methods(), collapse = ", "), call. = FALSE)
  }
  kaks <- if (dnds_method %in% .kaks_methods()) .kaks_find(kaks_calculator) else NULL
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

  # ---- comparison table: shared reader in utils_pairs.R ----
  .read_comparisons <- .read_comparison_table

  # McDonald-Kreitman columns are opt-in. Check every row before any dN/dS work, so a
  # half-specified pair fails at once instead of after the earlier comparisons have run.
  .check_mk_columns <- function(df) {
    if (!any(c("snp_file", "snp_side") %in% names(df))) return(invisible(NULL))
    hint <- ""
    if (isTRUE(attr(df, "headerless_mk"))) {
      hint <- paste0(
        "\nThis comparison file has no header, so column 6 is read as snp_file and column 7 ",
        "as snp_side. Use 5 columns, or 7 with snp_file and snp_side, or add a header that ",
        "names the columns.")
    }
    for (i in seq_len(nrow(df))) {
      row <- as.list(df[i, , drop = FALSE])
      tryCatch(
        .mk_validate_snp_args(row[["snp_file"]], row[["snp_side"]], df$comparison_name[i]),
        error = function(e) stop(conditionMessage(e), hint, call. = FALSE)
      )
    }
    invisible(NULL)
  }

  # ---- helper: read FASTA-only list (comparison_name, query_seq, subject_seq) ----
  .read_seq_list <- function(x) {

    read_ws <- function(hdr) {
      .read_names_table(
        x,
        header = hdr,        sep = "",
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

      # first non-blank line; the old loop never ran, so a header was read as data
      repeat {
        ln <- readLines(con, n = 1, warn = FALSE)
        if (length(ln) == 0) break
        first_line <- trimws(ln)
        if (nzchar(first_line)) break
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
          mode = "single",
          genomes = list()
        ))
      }
    }

    # batch mode: derive from query_fasta/subject_fasta basename + suffix
    if (!("query_fasta" %in% names(row)) || !("subject_fasta" %in% names(row))) {
      return(list(query_file = NA_character_, subject_file = NA_character_, mode = "none", genomes = list()))
    }

    qfa <- row[["query_fasta"]]
    sfa <- row[["subject_fasta"]]
    if (is.na(qfa) || !nzchar(qfa) || is.na(sfa) || !nzchar(sfa)) {
      return(list(query_file = NA_character_, subject_file = NA_character_, mode = "none", genomes = list()))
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

    # The CDS must be the ones extract_cds made from this comparison's genomes and annotations now.
    genomes <- list()
    # Missing CDS are reported later, naming both files; only existing ones are checked here.
    for (side in if (file.exists(q_in) && file.exists(s_in)) c("query", "subject") else character(0)) {
      cds <- if (side == "query") q_in else s_in
      fa <- if (side == "query") qfa else sfa
      gf <- gff(paste0(side, "_gff"))
      expect <- c(fasta = .md5(fa))
      if (nzchar(gf)) expect <- c(expect, gff = .md5(gf))
      base <- file.path(comp_dir, tools::file_path_sans_ext(basename(fa)))
      .check_record(cds, paste0(base, "_CDS_record.json"), rerun = "extract_cds with this comparison file", expect = expect,
                    step = "extract_cds")
      genomes[[paste0(side, "_fasta")]] <- expect[["fasta"]]
      if (nzchar(gf)) genomes[[paste0(side, "_gff")]] <- expect[["gff"]]
    }

    list(
      query_file = normalizePath(q_in, mustWork = FALSE),
      subject_file = normalizePath(s_in, mustWork = FALSE),
      mode = "batch",
      genomes = genomes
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

    if (!nzchar(q_in) || !nzchar(s_in) || !file.exists(q_in) || !file.exists(s_in)) {
      stop(
        "Sequence files not found for ", comparison_basename, " (mode=", inp$mode, ").\n",
        "* query_file:   ", q_in, "\n",
        "* subject_file: ", s_in, "\n",
        "Run extract_cds first, and check that output_dir matches.",
        call. = FALSE
      )
    }

    # Names DIAMOND would rewrite: checked here too, for CDS files not made by extract_cds.
    # Only the first word: text after whitespace is a FASTA description.
    for (f in c(q_in, s_in)) {
      .stop_unsafe_seq_names(sub("[[:space:]].*$", "", names(Biostrings::fasta.seqlengths(f))), where = f,
                             fix = "Rename these sequences, for example by removing the tag prefix.", whitespace = FALSE)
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
      dnds_est.method    = "Comeron",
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

        if ("dnds_est.method" %in% names(user)) {
          stop("Use dnds_method, not dnds_est.method.", call. = FALSE)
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

    # ---- what identifies this result: its CDS, genomes, effective settings and tools ----
    record_file <- file.path(comp_dir, paste0(comparison_basename, "_dnds_record.json"))
    flags_tsv <- file.path(comp_dir, paste0(comparison_basename, "_dnds_reliability.tsv"))
    # orthologr treats any truthy value (1, "TRUE") as yes: pass it a plain logical and act on the same one.
    if (!is.null(args$store_locally)) args$store_locally <- isTRUE(as.logical(args$store_locally))
    # Executable paths given relative are relative to the comparison folder, where orthologr ran
    # before it moved to the staging folder: resolved here, so they mean the same.
    for (n in intersect(c("aligner_path", "aa_aln_path", "kaks_calc_path", "ortho_path", "cdd.path"), names(args))) {
      v <- args[[n]]
      if (is.character(v) && length(v) == 1L && nzchar(v) && !startsWith(path.expand(v), "/")) {
        args[[n]] <- .resolved_path(file.path(comp_dir, v))
      }
    }
    key_settings <- .dnds_key_settings(args, dnds_method)
    identities <- c(.dnds_tool_identity(args, kaks), inp$genomes)
    key <- .string_md5(jsonlite::toJSON(list(.step_versions[["calculate_dnds"]], unname(.md5(c(q_in, s_in))), key_settings, identities),
                                        auto_unbox = TRUE, digits = NA, null = "null"))
    if (!isTRUE(overwrite) && file.exists(out_tsv)) {
      if (.dnds_ids_look_damaged(out_tsv, q_in, s_in)) {
        warning(comparison_basename, ": the existing ", basename(out_tsv), " has gene IDs that are not sequence names in ",
                "the inputs (a defect in dndsR v0.2.0 to v0.4.0, or changed inputs). Do not use it; run with --overwrite.", call. = FALSE)
      }
      why <- .dnds_reuse_problem(record_file, out_tsv, key, c(query_cds = q_in, subject_cds = s_in), key_settings, identities)
      if (!is.null(why)) {
        stop(comparison_basename, ": a result already exists (", out_tsv, "), but ", why, ". dndsR does not reuse a ",
             "result it cannot match to the current inputs and settings. To recompute it, run again with overwrite = TRUE ",
             "(--overwrite), or use a new output folder.", call. = FALSE)
      }
      message("Skipping ", comparison_basename, " (exists; its record matches the inputs, settings and tools).")
      mk <- .mk_validate_snp_args(row[["snp_file"]], row[["snp_side"]], comparison_basename)
      if (!is.null(mk) && !file.exists(file.path(comp_dir, paste0(comparison_basename, "_mk.tsv")))) {
        message("  - MK: no ", comparison_basename, "_mk.tsv yet, but dN/dS was cached, so the codon ",
                "alignments are gone. Run with overwrite = TRUE to compute dN/dS and MK together.")
      }
      return(out_tsv)
    }

    compute <- function() {
      message(
        "[calculate_dnds] Running dN/dS for: ", comparison_basename,
        " (seq_type=", seq_type, ", mode=", inp$mode, ")"
      )

      # orthologr writes files about discarded sequences to the working directory. Its codon
      # alignments go to a fixed folder in the session's temporary directory; clear it, so that
      # only this comparison's alignments are there for methods computed afterwards.
      codon_dir <- file.path(tempdir(), "_alignment", "codon_aln")
      unlink(codon_dir, recursive = TRUE)
      # orthologr runs in the unit's staging folder: what it writes there (alignments kept with
      # store_locally, files of discarded sequences) is published, owned and retired with the unit.
      previous_wd <- setwd(.stage_root())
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
      # Original identifiers are restored in the files orthologr writes, also if the run stops.
      run_dir <- getwd()                   # the staging folder, as an absolute path
      written <- file.path(run_dir, paste0(safe_names, "_corrupted_cds_seqs.fasta"))
      alignments <- file.path(run_dir, "orthologr_alignment_files")
      if (!isTRUE(args$store_locally)) alignments <- character(0)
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
      if (!is.null(kaks)) {
        work <- tempfile("kaks-"); dir.create(work)
        est <- tryCatch(.kaks_estimate(list.files(codon_dir, pattern = "_pal2nal\\.aln$", full.names = TRUE),
                                       dnds_method, kaks$bin, work),
                        finally = unlink(work, recursive = TRUE))
        if (attr(est, "capped") > 0) {
          warning(comparison_basename, ": KaKs_Calculator could not estimate dN or dS for ", attr(est, "capped"),
                  " ortholog pair(s) with ", dnds_method, " (it wrote its cap, 99); they are NA.", call. = FALSE)
        }
        res <- .dnds_replace_values(res, est)
        if (attr(res, "unmatched") > 0) {
          warning(comparison_basename, ": ", attr(res, "unmatched"), " ortholog pair(s) had no codon alignment for ",
                  dnds_method, "; their dN, dS, and dN/dS are NA.", call. = FALSE)
        }
        attr(res, "unmatched") <- NULL
      }

      # Per-pair reliability flags (computed while the identifiers are temporary), then the original names are
      # restored in the results, the flags, and the codon alignments that the McDonald-Kreitman step reads.
      aln_files <- list.files(codon_dir, pattern = "_pal2nal\\.aln$", full.names = TRUE)
      flags <- .dnds_pair_flags(res, aln_files)
      res <- .restore_id_columns(res, maps, comparison_basename)
      flags <- .restore_id_columns(flags, maps, comparison_basename)
      .restore_fasta_ids(aln_files, maps)
      .check_dnds_ids(res, q_in, s_in, comparison_basename)

      utils::write.table(
        res,
        file = .out(out_tsv),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
      )

      jsonlite::write_json(
        .dnds_provenance(q_in, s_in, args, dnds_method, kaks),
        .out(prov_json), auto_unbox = TRUE, pretty = TRUE, null = "null"
      )

      .report_dnds_reliability(.dnds_reliability(res$dS, res$dNdS), comparison_basename)
      # Per-pair reliability flags, in a separate table; the dN/dS table above is unchanged.
      flags_tsv <- file.path(comp_dir, paste0(comparison_basename, "_dnds_reliability.tsv"))
      utils::write.table(flags, .out(flags_tsv), sep = "\t", quote = FALSE, row.names = FALSE)
      .record_counts(pairs = nrow(res), pairs_with_dnds = sum(!is.na(res$dNdS)))
      .report_pair_flags(flags, comparison_basename, flags_tsv)
      list(res = res, codon_dir = codon_dir)
    }
    done <- .publish_scope(
      dir = comp_dir, record_file = record_file, step = "calculate_dnds",
      inputs = c(query_cds = q_in, subject_cds = s_in), settings = key_settings,
      identities = c(identities, list(key = key)),
      legacy = c(basename(c(out_tsv, prov_json, flags_tsv)),
                 paste0(sub("\\.gz$", "", basename(c(q_in, s_in))), "_corrupted_cds_seqs.fasta")),
      # The provenance file of an older dndsR is identified by its fields (tables by their header).
      identify = function(path) endsWith(path, "_dnds_provenance.json") && .json_has(path, c("dndsR", "orthologr", "query_md5", "subject_md5")),
      expr = compute()
    )
    res <- done$res
    codon_dir <- done$codon_dir

    # ---- McDonald-Kreitman (optional; declared by snp_file/snp_side in the comparison) ----
    mk <- .mk_validate_snp_args(row[["snp_file"]], row[["snp_side"]], comparison_basename)
    if (!is.null(mk)) {
      need <- if (mk$side == "query") c("query_fasta", "query_gff") else c("subject_fasta", "subject_gff")
      missing_cols <- setdiff(need, names(row))
      empty <- vapply(need[need %in% names(row)], function(nm) {
        v <- row[[nm]]; is.na(v) || !nzchar(trimws(as.character(v)))
      }, logical(1))
      if (length(missing_cols) || any(empty)) {
        stop("MK (snp_file) needs ", paste(need, collapse = " and "), " in the comparison file; ",
             "they are missing or empty for comparison '", comparison_basename, "'. ",
             "seq_list_file mode has no GFFs, so it cannot run MK.", call. = FALSE)
      }
      aln_files <- list.files(codon_dir, pattern = "_pal2nal\\.aln$", full.names = TRUE)
      if (!length(aln_files)) {
        warning(comparison_basename, ": MK requested but orthologr wrote no codon alignments; ",
                "the MK table will have no pairs.", call. = FALSE)
      }
      .mk_run(
        comp_dir = comp_dir, comparison_name = comparison_basename,
        dnds_res = res, aln_files = aln_files,
        snp_file = mk$file, snp_side = mk$side,
        query_fasta = if ("query_fasta" %in% names(row)) as.character(row[["query_fasta"]]) else NA_character_,
        subject_fasta = if ("subject_fasta" %in% names(row)) as.character(row[["subject_fasta"]]) else NA_character_,
        query_gff = if ("query_gff" %in% names(row)) as.character(row[["query_gff"]]) else NA_character_,
        subject_gff = if ("subject_gff" %in% names(row)) as.character(row[["subject_gff"]]) else NA_character_,
        query_cds_fasta = q_in, subject_cds_fasta = s_in
      )
    }
    message("[calculate_dnds] Finished: ", comparison_basename)
    out_tsv
  }
  
  # ---- batch vs single ----
  out_paths <- character(0)

  if (!is.null(comparison_file)) {
    df <- .read_comparisons(comparison_file)
    .check_mk_columns(df)

    keep <- which(!as.character(df$comparison_name) %in%
                    .unique_pairs_skip(df, unique_pairs, "calculate_dnds"))

    for (i in keep) {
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
