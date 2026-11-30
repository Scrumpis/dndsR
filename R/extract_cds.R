#' Extract CDS (and optionally proteins) from genome+GFF using Bioconductor
#'
#' Extracts CDS sequences from a genome FASTA and GFF3 using TxDb/GenomicFeatures.
#' Optionally translates CDS to proteins and writes an amino-acid FASTA.
#'
#' In batch mode, reads a whitespace-delimited comparison file (tabs/spaces) with either:
#' \itemize{
#'   \item headered columns: comparison_name, query_fasta, query_gff, subject_fasta, subject_gff
#'   \item or headerless with the above in the first 5 columns
#' }
#' Subject inputs may be left blank/NA to run query-only extraction.
#'
#' @param comparison_name Unique identifier for a comparison (e.g., "CheAl_v_CheFo").
#' @param query_fasta Path to the query genome FASTA (required unless using comparison_file).
#' @param subject_fasta Path to the subject genome FASTA (optional in single-genome mode).
#' @param query_gff Path to the query GFF3.
#' @param subject_gff Path to the subject GFF3 (optional in single-genome mode).
#' @param output_dir Output directory; one subdir per comparison.
#' @param overwrite Kept for compatibility and ignored: outputs are always made afresh, because a reused file could come from other inputs or settings. Each unit of output is published with a record of what made it (\code{*_record.json}); see \code{docs/output-files.md}. CDS extraction takes about a minute per genome.
#' @param verbose Print progress messages if TRUE (default FALSE).
#' @param threads Integer; maximum number of parallel workers (forked processes; default 1).
#'   In batch mode, workers are applied across unique genome extraction tasks.
#'   On Windows, runs sequentially (no forking).
#' @param comparison_file Optional comparison table path or data.frame.
#' @param group_by How CDS are grouped and named. `"gene"` (default) writes one CDS per
#'   gene: the longest isoform with a valid CDS, named by gene ID. `"tx"`
#'   writes every transcript, named by transcript ID.
#' @param export_proteins If TRUE, also write translated proteins as AA FASTA.
#' @param genetic_code Integer NCBI code used for translation and stop detection
#'   (1 = Standard). dN/dS estimation itself assumes the standard code.
#' @param keep_internal_stops If FALSE (default), CDS with an in-frame stop or a length
#'   that is not a multiple of 3 are left out of the outputs and listed in the QC table.
#' @param cds_suffix Filename suffix for CDS FASTA outputs. Default "_CDS.fasta".
#' @param protein_suffix Filename suffix for AA FASTA outputs. Default "_AA.fasta".
#'
#' @details
#' TxDb genome build metadata is not required for CDS extraction and is intentionally ignored.
#'
#' Each genome also gets a QC table, `<genome>_CDS_qc.tsv`, with one row per candidate CDS:
#' `id`, `transcript`, `n_isoforms`, `length_nt`, `multiple_of_3`, `internal_stop`, `written`.
#' Existing CDS outputs without a QC table were made by dndsR before 0.3.0 and are
#' regenerated, because those versions could assemble exons incorrectly.
#'
#' @return A list (or list-of-lists in batch) with paths to CDS/protein files and metadata.
#' @export
extract_cds <- function(comparison_name = NULL,
                        query_fasta = NULL,
                        subject_fasta = NULL,
                        query_gff = NULL,
                        subject_gff = NULL,
                        output_dir = ".",
                        overwrite = FALSE,
                        verbose = FALSE,
                        threads = 1,
                        comparison_file = NULL,
                        group_by = c("gene", "tx"),
                        export_proteins = FALSE,
                        genetic_code = 1L,
                        keep_internal_stops = FALSE,
                        cds_suffix = "_CDS.fasta",
                        protein_suffix = "_AA.fasta") {

  group_by <- match.arg(group_by)

  threads <- suppressWarnings(as.integer(threads))
  if (is.na(threads) || threads < 1L) threads <- 1L

  # ---- dependency guards with clear errors ----
  .need_pkg <- function(pkg) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Package '", pkg, "' is required. Install it (or run inside the dndsR container).",
           call. = FALSE)
    }
  }
  .need_pkg("GenomicFeatures")
  .need_pkg("txdbmaker")
  .need_pkg("Biostrings")
  .need_pkg("Rsamtools")
  .need_pkg("GenomeInfoDb")
  .need_pkg("tools")
  .need_pkg("parallel")

  vmsg <- function(...) if (isTRUE(verbose)) message(...)

  # ---- helper: index the FASTA afresh (never trusting a .fai beside it); return FaFile and seqnames ----
  .open_indexed_fasta <- function(fa) {
    ix <- .fresh_fasta_index(fa)
    ff <- Rsamtools::FaFile(ix$fasta, index = ix$fai)
    idx <- Rsamtools::scanFaIndex(ff)
    list(fafile = ff, chroms = GenomeInfoDb::seqnames(idx), dir = ix$dir)
  }

  # ---- helper: build TxDb and group CDS ----
  # - Always muffle the known harmless genome-metadata warning.
  # - If verbose=TRUE, print it immediately as an informational note.
  .cds_groups <- function(gff, by = "gene") {
    if (!file.exists(gff)) stop("GFF not found: ", gff, call. = FALSE)

    meta_pat <- "genome version information is not available for this TxDb object"

    txdb <- tryCatch(
      withCallingHandlers(
        txdbmaker::makeTxDbFromGFF(gff, format = "gff3", circ_seqs = character()),
        warning = function(w) {
          msg <- conditionMessage(w)
          is_meta <- grepl(meta_pat, msg, fixed = TRUE)

          if (is_meta) {
            if (isTRUE(verbose)) vmsg("  [TxDb note] ", msg)
            invokeRestart("muffleWarning")
          }
        }
      ),
      error = function(e) {
        hint <- if (grepl("exons linked to transcripts not found", conditionMessage(e), fixed = TRUE)) {
          paste0(" This can come from a trans-spliced gene with parts on both strands, such as plastid rps12. ",
                 "Remove organelle sequences from the GFF3, which also use other genetic codes.")
        } else {
          ""
        }
        stop("Could not read gene models from ", gff, ": ", conditionMessage(e), hint, call. = FALSE)
      }
    )

    if (isTRUE(verbose)) {
      gi <- try(GenomeInfoDb::genome(txdb), silent = TRUE)
      if (inherits(gi, "try-error") || all(is.na(gi)) || !any(nzchar(trimws(gi)))) {
        vmsg("  - TxDb genome metadata not provided by GFF; safe to ignore for CDS extraction")
      }
    }

    # Group by transcript in both modes. cdsBy(by = "gene") returns the CDS parts of all
    # isoforms together in genomic order, which is not a valid coding sequence for
    # multi-isoform genes or for multi-exon genes on the minus strand.
    # Index by Bioconductor's internal ID: transcript names can be missing or duplicated,
    # for example when only some transcripts in a RefSeq GFF have transcript_id.
    tx_cds <- GenomicFeatures::cdsBy(txdb, by = "tx")
    tx_meta <- suppressMessages(AnnotationDbi::select(
      txdb, keys = names(tx_cds), keytype = "TXID", columns = c("TXNAME", "GENEID")
    ))
    tx_meta <- tx_meta[match(names(tx_cds), tx_meta$TXID), , drop = FALSE]
    named <- .label_transcripts(tx_meta$TXID, tx_meta$TXNAME, tx_meta$GENEID)
    names(tx_cds) <- named$tx
    gene <- if (by == "gene") named$gene else named$tx
    list(cds = tx_cds, gene = gene)
  }

  # ---- helper: filter out groups whose seqlevels aren't in FASTA ----
  .keep_valid_groups <- function(groups, genome_chroms) {
    parts <- BiocGenerics::unlist(groups$cds, use.names = FALSE)
    on_missing <- !(as.character(GenomeInfoDb::seqnames(parts)) %in% as.character(genome_chroms))
    owner <- rep(seq_along(groups$cds), S4Vectors::elementNROWS(groups$cds))
    keep <- !(seq_along(groups$cds) %in% owner[on_missing])
    if (any(!keep)) {
      message("  - ", sum(!keep), " transcript(s) skipped: on sequences missing from the FASTA")
    }
    list(cds = groups$cds[keep], gene = groups$gene[keep])
  }

  # ---- helper: translate CDS -> AA with options ----
  .translate_cds <- function(dna, genetic_code = 1L, keep_internal_stops = FALSE) {
    dna <- dna[Biostrings::width(dna) %% 3L == 0L]
    aa <- Biostrings::translate(
      dna,
      if.fuzzy.codon = "X",
      genetic.code = Biostrings::getGeneticCode(as.character(genetic_code))
    )

    aa_chr <- as.character(aa)
    has_internal_stop <- vapply(aa_chr, function(s) {
      n <- nchar(s)
      if (n <= 1) return(FALSE)
      grepl("*", substr(s, 1, n - 1), fixed = TRUE)
    }, logical(1))

    dropped <- sum(has_internal_stop)

    if (!keep_internal_stops && dropped > 0) {
      aa <- aa[!has_internal_stop]
      aa_chr <- aa_chr[!has_internal_stop]
    }

    aa_chr <- sub("\\*$", "", aa_chr)
    aa_out <- Biostrings::AAStringSet(aa_chr)
    names(aa_out) <- names(aa)
    attr(aa_out, "dropped_with_internal_stops") <- dropped
    aa_out
  }

  # ---- read comparison_file (whitespace-delimited, header or not) ----
  .read_comparisons <- function(x) {
    req <- c("comparison_name","query_fasta","query_gff","subject_fasta","subject_gff")

    if (is.data.frame(x)) {
      df <- x
    } else {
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
      df1 <- try(read_ws(TRUE), silent = TRUE)
      if (!inherits(df1, "try-error") && all(req %in% names(df1))) {
        df <- df1
      } else {
        df2 <- read_ws(FALSE)
        if (ncol(df2) < 5) {
          stop("comparison_file must have 5 columns or a header with: ", paste(req, collapse = ", "),
               call. = FALSE)
        }
        names(df2)[1:5] <- req
        df <- df2
      }
    }

    miss <- setdiff(req, names(df))
    if (length(miss)) {
      stop("comparison_file missing columns: ", paste(miss, collapse = ", "), call. = FALSE)
    }
    df[, req, drop = FALSE]
  }

  # ---- core extraction for one genome ----
  .extract_one <- function(fasta_path, gff_path, out_base) {
    res <- list(
      cds_path = paste0(out_base, cds_suffix),
      prot_path = paste0(out_base, protein_suffix),
      qc_path = paste0(out_base, "_CDS_qc.tsv"),
      cds_written = FALSE,
      prot_written = FALSE,
      dropped_with_internal_stops = 0L
    )

    # Always extracted afresh (about a minute per genome), so a CDS file never outlives the genome,
    # annotation or options it came from. Outputs are published with a record (R/utils_records.R).
    .publish_scope(
      dir = dirname(out_base), record_file = paste0(out_base, "_CDS_record.json"), step = "extract_cds",
      inputs = c(fasta = fasta_path, gff = gff_path),
      settings = list(group_by = group_by, genetic_code = as.integer(genetic_code), keep_internal_stops = isTRUE(keep_internal_stops),
                      export_proteins = isTRUE(export_proteins), cds_suffix = cds_suffix, protein_suffix = protein_suffix),
      legacy = basename(c(res$cds_path, res$prot_path, res$qc_path)),
      expr = .extract_one_unit(fasta_path, gff_path, out_base, res)
    )
  }

  .extract_one_unit <- function(fasta_path, gff_path, out_base, res) {
    vmsg("  - Indexing/opening FASTA: ", basename(fasta_path))
    h <- .open_indexed_fasta(fasta_path)
    on.exit({
      try(close(h$fafile), silent = TRUE)
      unlink(h$dir, recursive = TRUE)
    }, add = TRUE)

    vmsg("  - Parsing GFF and grouping CDS by ", group_by)
    cds_groups <- .cds_groups(gff_path, by = group_by)

    cds_groups2 <- .keep_valid_groups(cds_groups, h$chroms)
    if (length(cds_groups2$cds) == 0L) {
      warning("No CDS matched chromosomes in FASTA for: ", out_base, call. = FALSE)
      # Explicitly empty outputs, so no earlier CDS remains in their place.
      writeLines(character(0), .out(res$cds_path))
      utils::write.table(data.frame(id = character(0), transcript = character(0), n_isoforms = integer(0), length_nt = integer(0),
                                    multiple_of_3 = logical(0), internal_stop = logical(0), written = logical(0)),
                         .out(res$qc_path), sep = "\t", quote = FALSE, row.names = FALSE)
      if (export_proteins) writeLines(character(0), .out(res$prot_path))
      .record_counts(cds_written = 0L, cds_excluded = 0L, no_cds_matched = TRUE)
      return(res)
    }

    vmsg("  - Extracting CDS sequences (", length(cds_groups2$cds), " transcripts)")
    all_cds <- GenomicFeatures::extractTranscriptSeqs(h$fafile, cds_groups2$cds)
    names(all_cds) <- names(cds_groups2$cds)

    quality <- .cds_quality(all_cds, genetic_code)
    valid <- quality$multiple_of_3 & !is.na(quality$internal_stop) & !quality$internal_stop
    chosen <- .select_longest_isoform(names(all_cds), cds_groups2$gene, Biostrings::width(all_cds), valid)
    index <- match(chosen$tx, names(all_cds))

    cds <- all_cds[index]
    names(cds) <- chosen$gene
    qc <- data.frame(
      id = chosen$gene,
      transcript = chosen$tx,
      n_isoforms = chosen$n_isoforms,
      length_nt = chosen$length_nt,
      quality[index, , drop = FALSE],
      written = keep_internal_stops | valid[index],
      stringsAsFactors = FALSE,
      row.names = NULL
    )
    utils::write.table(qc, .out(res$qc_path), sep = "\t", quote = FALSE, row.names = FALSE)
    .record_counts(cds_written = sum(qc$written), cds_excluded = sum(!qc$written))
    message(sprintf(
      "[extract_cds] %s: %d CDS written; %d excluded (%d length not a multiple of 3, %d in-frame stop). See %s",
      basename(out_base), sum(qc$written), sum(!qc$written),
      sum(!qc$written & !qc$multiple_of_3),
      sum(!qc$written & qc$multiple_of_3),
      basename(res$qc_path)
    ))
    cds <- cds[qc$written]

    Biostrings::writeXStringSet(cds, filepath = .out(res$cds_path), compress = FALSE)
    res$cds_written <- TRUE

    if (export_proteins) {
      vmsg("  - Translating CDS -> proteins (genetic code ", genetic_code, ")")
      aa <- .translate_cds(cds, genetic_code = genetic_code, keep_internal_stops = keep_internal_stops)
      res$dropped_with_internal_stops <- attr(aa, "dropped_with_internal_stops")
      Biostrings::writeXStringSet(aa, filepath = .out(res$prot_path), compress = FALSE)
      res$prot_written <- TRUE
    }

    res
  }

  # ---- orchestrate one comparison (single mode only; batch uses unique tasks) ----
  run_extraction <- function(comparison_name, query_fasta, subject_fasta, query_gff, subject_gff) {
    comp_dir <- file.path(output_dir, comparison_name)
    dir.create(comp_dir, showWarnings = FALSE, recursive = TRUE)

    q_base <- file.path(comp_dir, tools::file_path_sans_ext(basename(query_fasta)))
    s_base <- if (!is.null(subject_fasta) && nzchar(subject_fasta)) {
      file.path(comp_dir, tools::file_path_sans_ext(basename(subject_fasta)))
    } else {
      NULL
    }

    # Query and subject with the same file name would write the same file, and one genome would silently
    # stand in for the other.
    if (!is.null(s_base) && !is.null(subject_gff) && nzchar(subject_gff)) {
      .stop_shared_outputs(data.frame(cds_path = paste0(c(q_base, s_base), cds_suffix),
                                      fasta = c(query_fasta, subject_fasta), gff = c(query_gff, subject_gff)))
    }

    vmsg("== ", comparison_name, " ==")
    q_res <- .extract_one(query_fasta, query_gff, q_base)

    s_res <- NULL
    has_subject <- !is.null(subject_fasta) && nzchar(subject_fasta) &&
      !is.null(subject_gff) && nzchar(subject_gff)

    if (has_subject) {
      s_res <- .extract_one(subject_fasta, subject_gff, s_base)
    } else {
      vmsg("  - Subject not provided: running in single-genome mode")
    }

    list(
      comparison_name = comparison_name,
      query = q_res,
      subject = s_res,
      group_by = group_by,
      export_proteins = export_proteins,
      cds_suffix = cds_suffix,
      protein_suffix = protein_suffix
    )
  }

  # ---- batch vs single ----
  if (!is.null(comparison_file)) {
    df <- .read_comparisons(comparison_file)

    # Build unique genome extraction tasks
    q <- data.frame(
      comparison_name = df$comparison_name,
      role = "query",
      fasta = df$query_fasta,
      gff = df$query_gff,
      stringsAsFactors = FALSE
    )
    s <- data.frame(
      comparison_name = df$comparison_name,
      role = "subject",
      fasta = df$subject_fasta,
      gff = df$subject_gff,
      stringsAsFactors = FALSE
    )
    tasks <- rbind(q, s)

    tasks <- tasks[!is.na(tasks$fasta) & nzchar(tasks$fasta) &
                     !is.na(tasks$gff) & nzchar(tasks$gff), , drop = FALSE]

    tasks$comp_dir <- file.path(output_dir, tasks$comparison_name)
    tasks$out_base <- file.path(tasks$comp_dir, tools::file_path_sans_ext(basename(tasks$fasta)))
    tasks$cds_path <- paste0(tasks$out_base, cds_suffix)
    tasks$prot_path <- paste0(tasks$out_base, protein_suffix)

    # Deduplicate by the actual output file target. Different inputs that would write the same file (for
    # example query and subject both called genome.fasta) must not be merged: one would silently stand in
    # for the other.
    .stop_shared_outputs(tasks)
    dedup_key <- if (isTRUE(export_proteins)) tasks$prot_path else tasks$cds_path
    tasks_unique <- tasks[!duplicated(dedup_key), , drop = FALSE]

    message(sprintf("[extract_cds] threads=%d (pid=%d)", threads, Sys.getpid()))
    if (threads > 1L && .Platform$OS.type == "windows") {
      warning("[extract_cds] threads>1 requested on Windows; running sequentially.", call. = FALSE)
      threads <- 1L
    }

    # Ensure comp dirs exist
    for (d in unique(tasks_unique$comp_dir)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

    run_one_task <- function(k) {
      t <- tasks_unique[k, , drop = FALSE]
      comp <- t$comparison_name
      comp_dir <- t$comp_dir

      out_stub <- basename(t$out_base)
      log_file <- file.path(comp_dir, sprintf("%s_%s_extract_cds.log", comp, out_stub))

      # Clean, non-jumbled progress line in the main console:
      message(sprintf("[extract_cds] %s %s (logging to %s/%s_%s_extract_cds.log)",
                      comp, t$role, comp_dir, comp, out_stub))

      .dndsr_with_log(
        log_file = log_file,
        tag = "extract_cds",
        header = c(
          sprintf("[extract_cds] comp=%s role=%s", comp, t$role),
          sprintf("[extract_cds] fasta=%s", basename(t$fasta)),
          sprintf("[extract_cds] gff=%s", basename(t$gff)),
          sprintf("[extract_cds] pid=%d threads=%d", Sys.getpid(), threads)
        ),
        expr = {
          .extract_one(t$fasta, t$gff, t$out_base)
        }
      )
    }

    res_list <- .parallel_lapply(seq_len(nrow(tasks_unique)), run_one_task, threads, "extract_cds")

    # Map results by out_base for fast per-comparison assembly
    res_by_outbase <- stats::setNames(res_list, tasks_unique$out_base)

    out <- lapply(seq_len(nrow(df)), function(i) {
      row <- df[i, , drop = FALSE]
      comp <- row$comparison_name
      comp_dir <- file.path(output_dir, comp)

      q_base <- file.path(comp_dir, tools::file_path_sans_ext(basename(row$query_fasta)))
      q_res <- res_by_outbase[[q_base]]
      if (is.null(q_res)) {
        q_res <- list(
          cds_path = paste0(q_base, cds_suffix),
          prot_path = paste0(q_base, protein_suffix),
          cds_written = FALSE,
          prot_written = FALSE,
          dropped_with_internal_stops = 0L
        )
      }

      sf <- row$subject_fasta
      sg <- row$subject_gff
      has_subject <- !is.na(sf) && nzchar(sf) && !is.na(sg) && nzchar(sg)

      s_res <- NULL
      if (has_subject) {
        s_base <- file.path(comp_dir, tools::file_path_sans_ext(basename(sf)))
        s_res <- res_by_outbase[[s_base]]
        if (is.null(s_res)) {
          s_res <- list(
            cds_path = paste0(s_base, cds_suffix),
            prot_path = paste0(s_base, protein_suffix),
            cds_written = FALSE,
            prot_written = FALSE,
            dropped_with_internal_stops = 0L
          )
        }
      }

      list(
        comparison_name = comp,
        query = q_res,
        subject = s_res,
        group_by = group_by,
        export_proteins = export_proteins,
        cds_suffix = cds_suffix,
        protein_suffix = protein_suffix
      )
    })

    message("All extract_cds tasks complete.")
    return(out)
  }

  # ---- single mode ----
  if (is.null(comparison_name) || !nzchar(comparison_name) ||
      is.null(query_fasta) || !nzchar(query_fasta) ||
      is.null(query_gff) || !nzchar(query_gff)) {
    stop("Provide comparison_file or at least comparison_name, query_fasta, and query_gff.",
         call. = FALSE)
  }

  comp_dir <- file.path(output_dir, comparison_name)
  dir.create(comp_dir, showWarnings = FALSE, recursive = TRUE)
  out_stub <- tools::file_path_sans_ext(basename(query_fasta))
  log_file <- file.path(comp_dir, sprintf("%s_%s_extract_cds.log", comparison_name, out_stub))

  message(sprintf("[extract_cds] %s (logging to %s/%s_%s_extract_cds.log)",
                  comparison_name, comp_dir, comparison_name, out_stub))

  .dndsr_with_log(
    log_file = log_file,
    tag = "extract_cds",
    header = c(
      sprintf("[extract_cds] comp=%s", comparison_name),
      sprintf("[extract_cds] pid=%d threads=%d", Sys.getpid(), threads)
    ),
    expr = {
      run_extraction(comparison_name, query_fasta, subject_fasta, query_gff, subject_gff)
    }
  )
}
