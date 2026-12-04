#' Split genomes by subgenome / haplotype / custom and emit a new comparison_file
#'
#' @param comparison_file Path to whitespace-delimited file (tabs/spaces; header or not)
#'   with columns: comparison_name, query_fasta, query_gff, subject_fasta, subject_gff.
#' @param mode One of "subgenome", "haplotype", or "custom".
#' @param custom_regex Used only when mode="custom". A regex with EXACTLY ONE capture group
#'   that extracts the label from sequence names / GFF seqids (e.g. "_hap(\\d+)$", "(A|B|C)$").
#' @param case_insensitive Logical; match labels case-insensitively (default TRUE).
#' @return Invisibly, the path to the new comparison file (with "_split" inserted before the extension).
#' @export
split_comparisons <- function(comparison_file,
                                       mode = c("subgenome","haplotype","custom"),
                                       custom_regex = NULL,
                                       case_insensitive = TRUE) {
  mode <- match.arg(mode)

  # --- helpers ---------------------------------------------------------------

  .read_ws <- function(path, header_try = TRUE) {
    .read_names_table(path, header = header_try, sep = "", quote = "\"",
                      stringsAsFactors = FALSE, comment.char = "",
                      strip.white = TRUE, blank.lines.skip = TRUE, check.names = FALSE)
  }
  .read_comparisons <- function(x) {
    req <- c("comparison_name","query_fasta","query_gff","subject_fasta","subject_gff")
    optional <- c("snp_file", "snp_side")
    df1 <- try(.read_ws(x, header_try = TRUE), silent = TRUE)
    if (!inherits(df1, "try-error") && all(req %in% names(df1))) {
      keep <- c(req, intersect(optional, names(df1)))
      return(df1[, keep, drop = FALSE])
    }
    df2 <- .read_ws(x, header_try = FALSE)
    stopifnot(ncol(df2) >= 5)
    names(df2)[1:5] <- req
    if (ncol(df2) >= 6L) names(df2)[6] <- "snp_file"
    if (ncol(df2) >= 7L) names(df2)[7] <- "snp_side"
    keep <- c(req, intersect(optional, names(df2)))
    df2[, keep, drop = FALSE]
  }
  .split_ext <- function(path) {
    # returns list(base_noext, ext_full) preserving composite extensions like .fa.gz or .gff3.gz
    bn <- basename(path)
    m <- regexec("^(.*)\\.(fa|fasta|fna|gff3?|gff)(\\.gz)?$", bn, ignore.case = TRUE)
    mm <- regmatches(bn, m)[[1]]
    if (length(mm) >= 3) {
      base <- mm[2]
      ext  <- paste0(".", mm[3], ifelse(length(mm) >= 4 && nzchar(mm[4]), mm[4], ""))
    } else {
      base <- tools::file_path_sans_ext(bn)
      ext  <- paste0(".", tools::file_ext(bn))
      if (ext == ".") ext <- ""
    }
    list(base = base, ext = ext)
  }
  .label_from <- switch(mode,
                        subgenome = function(x) {
                          # trailing letter only if immediately preceded by a digit (e.g., Chr1A, chr10b)
                          # excludes chr_cp, Chr_MT, Chr00
                          m <- regexec("(?<=\\d)([A-Za-z])$", x, perl = TRUE, ignore.case = case_insensitive)
                          z <- regmatches(x, m)
                          vapply(z, function(y) if (length(y) == 2) toupper(y[2]) else NA_character_, character(1))
                        },
                        haplotype = function(x) {
                          m <- regexec("_(\\d+)$", x, ignore.case = case_insensitive)
                          z <- regmatches(x, m)
                          vapply(z, function(y) if (length(y) == 2) y[2] else NA_character_, character(1))
                        },
                        custom = {
                          if (is.null(custom_regex) || !nzchar(custom_regex))
                            stop("For mode='custom', provide custom_regex with exactly one capture group, e.g. \"_hap(\\\\d+)$\".")
                          function(x) {
                            m <- regexec(custom_regex, x, perl = TRUE, ignore.case = case_insensitive)
                            z <- regmatches(x, m)
                            vapply(z, function(y) if (length(y) == 2) y[2] else NA_character_, character(1))
                          }
                        }
  )

  # Each input's split files are published together with a record, so files of labels that are
  # no longer present are retired rather than left looking current.
  .split_published <- function(path, fun) {
    .publish_scope(dir = dirname(path), record_file = file.path(dirname(path), paste0(basename(path), "_split_record.json")),
                   step = "split_comparisons", inputs = c(source = path),
                   settings = list(mode = mode, custom_regex = custom_regex, case_insensitive = case_insensitive),
                   expr = fun(path))
  }

  .split_fasta <- function(fa_path) .split_published(fa_path, .split_fasta_work)
  .split_gff <- function(gff_path) .split_published(gff_path, .split_gff_work)

  .split_fasta_work <- function(fa_path) {
    if (!file.exists(fa_path)) stop("FASTA not found: ", fa_path)
    x <- Biostrings::readDNAStringSet(fa_path)
    # Sequence names end at the first space; the rest of a FASTA header is a description.
    nms <- sub("\\s.*$", "", names(x))
    labs <- .label_from(nms)
    lab_set <- unique(labs[!is.na(labs) & nzchar(labs)])
    if (!length(lab_set)) return(list(labels = character(0), files = character(0)))
    se <- .split_ext(fa_path)
    out_files <- character(0)
    for (L in lab_set) {
      idx <- which(labs == L)
      out <- file.path(dirname(fa_path), sprintf("%s_%s%s", se$base, L, se$ext))
      Biostrings::writeXStringSet(x[idx], filepath = .out(out), compress = grepl("\\.gz$", se$ext, ignore.case = TRUE))
      out_files <- c(out_files, out)
    }
    list(labels = lab_set, files = out_files)
  }

  .split_gff_work <- function(gff_path) {
    if (!file.exists(gff_path)) stop("GFF not found: ", gff_path)
    lines <- readLines(gff_path)
    is_comment <- startsWith(lines, "#")
    data_lines <- lines[!is_comment]
    if (!length(data_lines)) {
      return(list(labels = character(0), files = character(0)))
    }
    # seqid is the first tab-delimited field
    seqids <- sub("\t.*$", "", data_lines, perl = TRUE)
    labs <- .label_from(seqids)
    lab_set <- unique(labs[!is.na(labs) & nzchar(labs)])
    if (!length(lab_set)) return(list(labels = character(0), files = character(0)))
    se <- .split_ext(gff_path)
    out_files <- character(0)
    for (L in lab_set) {
      keep <- which(labs == L)
      out_lines <- c(lines[is_comment], data_lines[keep])  # keep all comments + only data lines with this label
      out <- file.path(dirname(gff_path), sprintf("%s_%s%s", se$base, L, se$ext))
      writeLines(out_lines, .out(out), useBytes = TRUE)
      out_files <- c(out_files, out)
    }
    list(labels = lab_set, files = out_files)
  }

  .dq <- function(x) paste0("\"", gsub("\"", "\\\\\"", x), "\"")  # quote only paths

  # --- main ------------------------------------------------------------------

  df <- .read_comparisons(comparison_file)
  .mk_release_gate(df)
  out_rows <- list()

  for (i in seq_len(nrow(df))) {
    comp  <- df$comparison_name[i]
    qfa   <- df$query_fasta[i]
    qgff  <- df$query_gff[i]
    sfa   <- df$subject_fasta[i]
    sgff  <- df$subject_gff[i]

    message("Splitting: ", comp)

    qfa_res  <- .split_fasta(qfa)
    qgff_res <- .split_gff(qgff)
    sfa_res  <- .split_fasta(sfa)
    sgff_res <- .split_gff(sgff)

    # Any trailing _<number> counts as a haplotype, so scaffold_12 becomes haplotype 12. Many labels
    # suggest scaffold numbers instead.
    if (identical(mode, "haplotype") && max(length(qfa_res$labels), length(sfa_res$labels)) > 8L) {
      warning("split_comparisons found ", max(length(qfa_res$labels), length(sfa_res$labels)), " haplotype labels in ", comp,
              ". Mode 'haplotype' takes any trailing _<number> as a haplotype, so these may be scaffold numbers. ",
              "Check them, or use mode = 'custom'.", call. = FALSE)
    }
    q_labels <- intersect(qfa_res$labels, qgff_res$labels)
    s_labels <- intersect(sfa_res$labels, sgff_res$labels)
    both <- intersect(q_labels, s_labels)
    if (!length(both)) {
      warning("No shared labels for ", comp, " (query labels: ", paste(q_labels, collapse = ","),
              "; subject labels: ", paste(s_labels, collapse = ","), "). Skipping.")
      next
    }

    map_outfile <- function(path, labels) {
      se <- .split_ext(path)
      stats::setNames(file.path(dirname(path), sprintf("%s_%s%s", se$base, labels, se$ext)), labels)
    }
    qfa_map  <- map_outfile(qfa, q_labels)
    qgff_map <- map_outfile(qgff, q_labels)
    sfa_map  <- map_outfile(sfa, s_labels)
    sgff_map <- map_outfile(sgff, s_labels)

    for (L in both) {
      row <- data.frame(
        comparison_name = paste0(comp, "_", L),
        query_fasta     = qfa_map[[L]],
        query_gff       = qgff_map[[L]],
        subject_fasta   = sfa_map[[L]],
        subject_gff     = sgff_map[[L]],
        stringsAsFactors = FALSE
      )
      # A whole-assembly SNP file stays valid for each split genome: coordinates are
      # unchanged, and SNPs on contigs that a split file lacks are dropped (with a note)
      # when the comparison runs.
      if ("snp_file" %in% names(df)) row$snp_file <- as.character(df$snp_file[i])
      if ("snp_side" %in% names(df)) row$snp_side <- as.character(df$snp_side[i])
      out_rows[[length(out_rows) + 1]] <- row
    }
  }

  comp_dir <- dirname(comparison_file)
  comp_se  <- .split_ext(comparison_file)
  out_path <- file.path(comp_dir, sprintf("%s_split%s", comp_se$base, comp_se$ext))
  publish_list <- function(lines_writer) {
    .publish_scope(dir = comp_dir, record_file = file.path(comp_dir, paste0(basename(out_path), "_record.json")),
                   step = "split_comparisons", inputs = c(comparison_file = comparison_file),
                   settings = list(mode = mode, custom_regex = custom_regex, case_insensitive = case_insensitive),
                   expr = lines_writer(.out(out_path)))
  }
  if (!length(out_rows)) {
    # Replace any earlier split list with an empty one, so it cannot be used by mistake.
    publish_list(function(f) writeLines(character(0), f))
    stop("No split comparisons produced (", out_path, " is now empty).")
  }

  out_df <- do.call(rbind, out_rows)

  # quote ONLY the path columns; no header
  out_df$query_fasta   <- .dq(out_df$query_fasta)
  out_df$query_gff     <- .dq(out_df$query_gff)
  out_df$subject_fasta <- .dq(out_df$subject_fasta)
  out_df$subject_gff   <- .dq(out_df$subject_gff)
  if ("snp_file" %in% names(out_df)) out_df$snp_file <- .dq(out_df$snp_file)

  # write new comparison file next to the original, with "_split" inserted before extension
  publish_list(function(f) utils::write.table(out_df,
                                              file = f,
                                              sep = "\t",
                                              quote = FALSE,     # don't auto-quote anything
                                              row.names = FALSE,
                                              col.names = FALSE)) # headerless

  message("Wrote split comparison file: ", out_path)
  invisible(out_path)
}
