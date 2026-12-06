#' Term enrichment adjusted for gene length and dS
#'
#' Tests whether GO and InterPro terms hold more genes with `dNdS > pos_threshold` than their
#' genes' lengths and dS predict. Short genes and genes with small dS pass that threshold far more
#' often, so Fisher's test, as used by `go_enrichment()`, `ipr_enrichment()`, and
#' `term_enrichment()`, can call a term significant because of the kind of gene it holds. See the
#' calibration evidence in `docs/validation/enrichment-confounding.md`.
#'
#' For each universe of annotated genes, a logistic regression gives each gene's probability of
#' being positive from natural splines of log length and log dS, 3 degrees of freedom each, and no
#' probability is allowed below a tenth of the universe's positive rate. Without that floor the test is
#' badly anticonservative when few genes are positive. A term's p-value is the upper tail of the
#' Poisson-binomial distribution of its positive genes, the sum of independent Bernoulli variables
#' with those probabilities. BH then runs once across all tested terms of a term type, in
#' all requested ontologies. A term is tested if at least `min_total` genes carry it, which does not
#' depend on the outcome.
#'
#' GO terms are propagated to all their ancestors, as `go_enrichment(algorithm = "classic")` does.
#' This command does not use topGO's conditional algorithms.
#'
#' This adjusts for two known confounders, and does not make a term evidence of selection. Terms remain
#' leads to test by other means. It treats genes as independent, and treats fitted probabilities as known.
#'
#' @section Limits:
#' Its false-term rate was measured in simulation at 4 plant pairs from 2 families, for
#' `pos_threshold = 1`. This does not establish false discovery control for every dataset, and it has
#' not been validated for detecting real selection in real genomes. It does not adjust for annotation
#' completeness or for dependence between genes such as tandem duplicates and homeologs. Polyploids
#' and other clades were not part of that evidence, and at `q0.95` it exceeded 5% in one setting, so a
#' quantile is not established: for those, run the simulation on your own table, as described in
#' `docs/validation/enrichment-confounding.md`.
#'
#' @section Which genes are tested:
#' Each side and term type has its own universe: pairs in the table that pass `filter_expr` and
#' `max_dnds`, with defined dN/dS, dS above 0, a known length, and at least one term of that type.
#' Pairs with dS of 0, whose dN/dS is undefined, and unannotated genes take no part. The table's pairs
#' define the background, so a table restricted to retained homeologs asks about those homeologs, not
#' about the whole genome. Query and subject share each pair's dN/dS, and comparisons sharing genes share
#' their signal, so agreement between sides or between comparisons of one genome is not independent
#' replication.
#'
#' @param dnds_annot_file Path to one `<comparison>_dnds_annot.tsv`.
#' @param comparison_file Batch mode: a comparison file, as for the other commands.
#' @param output_dir Root folder with per-comparison folders (batch mode).
#' @param terms Term types to test, among `"go"` and `"ipr"`. A type with no column is skipped.
#' @param sides Sides to test, among `"query"` and `"subject"`.
#' @param ontologies GO branches, among `"BP"`, `"MF"`, and `"CC"`.
#' @param pos_threshold `dNdS > pos_threshold` defines a positive gene (default 1). As in
#'   `go_enrichment()`, it can be a quantile of dN/dS, `"q0.95"` or `"quantile:0.95"`, taken separately in
#'   each universe. The value used is in the `threshold` column.
#' @param max_dnds Drops rows with `dNdS >= max_dnds` or undefined `dNdS` (default 10).
#' @param filter_expr Optional logical expression evaluated in the table.
#' @param min_total A term is tested if at least this many genes in the universe carry it (default 10).
#' @param min_pos A term is written if at least this many of its genes are positive (default 2). It is
#'   applied after correction, and changes which rows are written, not their p-values.
#' @param threads Maximum parallel workers across comparisons and sides (forked; default 1).
#' @param verbose If `TRUE`, reports what was tested.
#'
#' @param unique_pairs Logical. In batch mode, skip the comparisons that
#'   `calculate_dnds(unique_pairs = TRUE)` skips: a later row naming the same two
#'   genomes, in either order, with no McDonald-Kreitman inputs of its own. Pass the
#'   same value to every step of one analysis. Default `FALSE`, which uses every row.
#' @return Invisibly, the paths of the TSV files written. Columns: `term`, `term_type`, `ontology`,
#'   `term_name`, `threshold`, `universe`, `pos_total`, `total_count`, `pos_count`, `expected` (positive genes
#'   predicted from length and dS, after the floor), `obs_over_expected`, `fisher_p` (without adjustment, for
#'   comparison), `p_value`, `p_adj` (BH), `n_tested`, and `model`.
#' @export
covariate_enrichment <- function(dnds_annot_file = NULL,
                                 comparison_file = NULL,
                                 output_dir = getwd(),
                                 terms = c("go", "ipr"),
                                 sides = c("query", "subject"),
                                 ontologies = c("BP", "MF", "CC"),
                                 pos_threshold = 1,
                                 max_dnds = 10,
                                 filter_expr = NULL,
                                 min_total = 10,
                                 min_pos = 2,
                                 threads = 1,
                                 verbose = TRUE,
                                 unique_pairs = FALSE) {
  terms <- match.arg(terms, choices = c("go", "ipr"), several.ok = TRUE)
  sides <- match.arg(sides, choices = c("query", "subject"), several.ok = TRUE)
  ontologies <- match.arg(ontologies, choices = c("BP", "MF", "CC"), several.ok = TRUE)
  threads <- max(1L, suppressWarnings(as.integer(threads)), na.rm = TRUE)
  .covariate_threshold(pos_threshold, 1) # stops now if the value is not usable
  if (is.null(dnds_annot_file) == is.null(comparison_file)) {
    stop("Provide either comparison_file (batch) or dnds_annot_file (single).", call. = FALSE)
  }
  files <- if (!is.null(dnds_annot_file)) {
    dnds_annot_file
  } else {
    comparisons <- .read_names_table(comparison_file, header = FALSE, sep = "", quote = "\"", comment.char = "",
                                     stringsAsFactors = FALSE, strip.white = TRUE, blank.lines.skip = TRUE)
    names_found <- setdiff(comparisons[[1]], c("comparison_name", .unique_pairs_skip(comparison_file, unique_pairs, "covariate_enrichment")))
    file.path(output_dir, names_found, paste0(names_found, "_dnds_annot.tsv"))
  }
  missing_files <- files[!file.exists(files)]
  if (length(missing_files)) {
    stop("Annotated table not found: ", paste(missing_files, collapse = ", "), ". Run append_annotations first.", call. = FALSE)
  }
  if (!is.null(comparison_file)) {
    # Each table must be the one append_annotations wrote from this comparison file's GFFs.
    rows <- comparisons[match(names_found, comparisons[[1]]), , drop = FALSE]
    # Columns by header, or in the standard order of a headerless comparison file.
    hdr <- if (identical(comparisons[[1]][1], "comparison_name")) unlist(comparisons[1, ]) else NULL
    named <- rows
    names(named) <- if (!is.null(hdr)) hdr[seq_len(ncol(rows))] else
      c("comparison_name", "query_fasta", "query_gff", "subject_fasta", "subject_gff", paste0("V", seq_len(max(0L, ncol(rows) - 5L))))[seq_len(ncol(rows))]
    for (k in seq_along(files)) {
      .check_record(files[k], .record_of_table(files[k], dirname(files[k]), names_found[k]),
                    rerun = "append_annotations with this comparison file", expect = .genome_expect(named, k), step = "append_annotations")
    }
  }
  settings <- list(terms = terms, ontologies = ontologies, pos_threshold = pos_threshold, max_dnds = max_dnds,
                   filter_expr = if (is.null(filter_expr)) NULL else paste(deparse(filter_expr), collapse = " "),
                   min_total = min_total, min_pos = min_pos)
  jobs <- expand.grid(file = files, side = sides, stringsAsFactors = FALSE)
  run <- function(i) {
    f <- jobs$file[i]
    base <- sub("_dnds_annot\\.tsv$", "", basename(f))
    .publish_scope(dir = dirname(f), record_file = file.path(dirname(f), sprintf("%s_%s_covariate_enrichment_record.json", base, jobs$side[i])),
                   step = "covariate_enrichment", inputs = c(table = f), settings = settings,
                   identities = if ("go" %in% terms) .go_identity() else list(),
                   expr = .covariate_enrichment_side(f, jobs$side[i], terms, ontologies, pos_threshold, max_dnds, filter_expr,
                                                     min_total, min_pos, verbose))
  }
  out <- if (threads > 1L && .Platform$OS.type != "windows") {
    parallel::mclapply(seq_len(nrow(jobs)), run, mc.cores = threads, mc.preschedule = FALSE)
  } else {
    lapply(seq_len(nrow(jobs)), run)
  }
  failed <- vapply(out, inherits, logical(1), "try-error")
  if (any(failed)) stop(paste(unlist(out[failed]), collapse = "\n"), call. = FALSE)
  invisible(unlist(out, use.names = FALSE))
}

#' The dN/dS value above which a gene is positive
#'
#' @param pos_threshold One number, or a quantile written `"q0.95"` or `"quantile:0.95"`.
#' @param dnds dN/dS of the genes in a universe. The quantile definition matches `go_enrichment()`.
#' @return One number.
#' @keywords internal
.covariate_threshold <- function(pos_threshold, dnds) {
  if (is.numeric(pos_threshold) && length(pos_threshold) == 1L && is.finite(pos_threshold)) return(as.numeric(pos_threshold))
  if (is.character(pos_threshold) && length(pos_threshold) == 1L && grepl("^(q|quantile:)\\s*0?\\.[0-9]+$", trimws(pos_threshold), ignore.case = TRUE)) {
    q <- as.numeric(sub("^(q|quantile:)\\s*", "", trimws(pos_threshold), ignore.case = TRUE))
    if (q > 0 && q < 1) return(as.numeric(stats::quantile(dnds, probs = q, na.rm = TRUE, names = FALSE, type = 7)))
  }
  stop("[covariate_enrichment] pos_threshold must be one number, or a quantile such as 'q0.95' or 'quantile:0.95'.", call. = FALSE)
}

#' Upper tail of a Poisson-binomial distribution
#'
#' Exact, by dynamic programming, and absorbing at `k`, so the cost is length(p) * k.
#'
#' @param p Success probability of each independent trial.
#' @param k Number of successes.
#' @return `P(S >= k)`.
#' @keywords internal
.poisson_binomial_upper <- function(p, k) {
  if (k <= 0L) return(1)
  if (k > length(p)) return(0)
  f <- c(1, numeric(k))
  for (q in p) {
    top <- f[k + 1L] + f[k] * q
    f[-1L] <- f[-1L] * (1 - q) + f[-(k + 1L)] * q
    f[1L] <- f[1L] * (1 - q)
    f[k + 1L] <- top
  }
  min(1, f[k + 1L])
}

#' Test one universe of genes for term enrichment, adjusted for length and dS
#'
#' @param positive Logical, whether each gene is positive.
#' @param len,ds Gene length and dS, positive numbers.
#' @param gene_terms List with each gene's terms.
#' @param min_total Smallest term to test.
#' @return Data frame with a row per tested term, not corrected.
#' @keywords internal
.covariate_test_universe <- function(positive, len, ds, gene_terms, min_total) {
  n_genes <- length(positive); n_pos <- sum(positive)
  if (n_pos == 0L || n_pos == n_genes) {
    probability <- rep(n_pos / n_genes, n_genes)
    model <- "none: all genes have the same outcome"
  } else {
    fit <- suppressWarnings(stats::glm(positive ~ splines::ns(log(len), 3) + splines::ns(log(ds), 3), family = stats::binomial()))
    probability <- pmax(stats::fitted(fit), 0.1 * n_pos / n_genes)
    model <- "logistic: ns(log length, 3) + ns(log dS, 3); floor 0.1 * positive rate"
    if (!isTRUE(fit$converged)) model <- paste(model, "(did not converge)")
  }
  members <- split(rep(seq_along(gene_terms), lengths(gene_terms)), unlist(gene_terms, use.names = FALSE))
  members <- members[lengths(members) >= min_total]
  if (!length(members)) return(NULL)
  rows <- lapply(members, function(i) {
    k <- sum(positive[i])
    c(total_count = length(i), pos_count = k, expected = sum(probability[i]),
      fisher_p = stats::phyper(k - 1L, n_pos, n_genes - n_pos, length(i), lower.tail = FALSE),
      p_value = .poisson_binomial_upper(probability[i], k))
  })
  m <- do.call(rbind, rows)
  data.frame(term = names(members), universe = n_genes, pos_total = n_pos, m, model = model, stringsAsFactors = FALSE, row.names = NULL)
}

#' @noRd
.covariate_enrichment_side <- function(path, side, terms, ontologies, pos_threshold, max_dnds, filter_expr, min_total, min_pos, verbose) {
  d <- .read_id_table(path, sep = "\t", header = TRUE, stringsAsFactors = FALSE, quote = "", comment.char = "", check.names = FALSE)
  prefix <- if (side == "query") "q" else "s"
  len_col <- paste0(prefix, "_len")
  needed <- c("dS", "dNdS", len_col)
  if (!all(needed %in% names(d))) {
    stop("covariate_enrichment needs columns ", paste(setdiff(needed, names(d)), collapse = ", "), " in ", path, call. = FALSE)
  }
  d <- .filter_dnds(d, filter_expr = filter_expr, max_dnds = max_dnds)
  ds <- suppressWarnings(as.numeric(d$dS)); len <- suppressWarnings(as.numeric(d[[len_col]]))
  usable <- is.finite(ds) & ds > 0 & is.finite(len) & len > 0
  d <- d[usable, , drop = FALSE]; ds <- ds[usable]; len <- len[usable]
  dnds <- as.numeric(d$dNdS)
  base <- sub("_dnds_annot\\.tsv$", "", basename(path))
  split_terms <- function(x) {
    x <- as.character(x)
    x[is.na(x)] <- ""
    lapply(strsplit(x, "[;,|]"), function(t) unique(t[nzchar(t) & t != "NA"]))
  }
  written <- character(0)
  test_universe <- function(gene_terms) {
    has <- lengths(gene_terms) > 0L
    if (!any(has)) return(NULL)
    threshold <- .covariate_threshold(pos_threshold, dnds[has])
    r <- .covariate_test_universe(dnds[has] > threshold, len[has], ds[has], gene_terms[has], min_total)
    if (!is.null(r)) r$threshold <- threshold
    r
  }
  for (type in terms) {
    col <- paste0(prefix, "_", type)
    if (!col %in% names(d)) next
    gene_terms <- split_terms(d[[col]])
    # No usable gene with a term (for example every dS zero): a header-only table below.
    res <- if (!any(lengths(gene_terms) > 0L)) NULL else if (type == "go") {
      if (!requireNamespace("GO.db", quietly = TRUE)) {
        stop("Package 'GO.db' is required for GO terms. Install it from Bioconductor.", call. = FALSE)
      }
      ids <- unique(unlist(gene_terms, use.names = FALSE))
      maps <- list(BP = GO.db::GOBPANCESTOR, MF = GO.db::GOMFANCESTOR, CC = GO.db::GOCCANCESTOR)
      parts <- lapply(ontologies, function(o) {
        known <- intersect(ids, AnnotationDbi::keys(maps[[o]]))
        ancestors <- AnnotationDbi::mget(known, maps[[o]])
        closure <- stats::setNames(lapply(seq_along(known), function(i) setdiff(c(known[i], ancestors[[i]]), "all")), known)
        # A term with no ancestors in this branch is a branch root, and belongs here as well.
        roots <- c(BP = "GO:0008150", MF = "GO:0003674", CC = "GO:0005575")[[o]]
        if (roots %in% ids) closure[[roots]] <- roots
        r <- test_universe(lapply(gene_terms, function(t) unique(unlist(closure[t], use.names = FALSE))))
        if (!is.null(r)) r$ontology <- o
        r
      })
      do.call(rbind, parts)
    } else {
      r <- test_universe(gene_terms)
      if (!is.null(r)) r$ontology <- NA_character_
      r
    }
    out <- file.path(dirname(path), sprintf("%s_%s_%s_covariate_enrichment.tsv", base, prefix, toupper(type)))
    cols <- c("term", "term_type", "ontology", "term_name", "threshold", "universe", "pos_total", "total_count", "pos_count",
              "expected", "obs_over_expected", "fisher_p", "p_value", "p_adj", "n_tested", "model")
    if (is.null(res) || !nrow(res)) {
      # No result is still a result: a header-only table and the reason in the record.
      utils::write.table(stats::setNames(data.frame(matrix(nrow = 0, ncol = length(cols))), cols), .out(out),
                         sep = "\t", quote = FALSE, row.names = FALSE)
      do.call(.record_counts, stats::setNames(list(list(status = if (!any(lengths(gene_terms) > 0L)) "no usable gene (dS > 0, length > 0) with a term" else "no term reaches min_total in any universe", tested = 0L, reported = 0L)), basename(out)))
      written <- c(written, out)
      next
    }
    res$p_adj <- stats::p.adjust(res$p_value, "BH")
    res$n_tested <- nrow(res)
    res$term_type <- toupper(type)
    res$obs_over_expected <- ifelse(res$expected > 0, res$pos_count / res$expected, NA_real_)
    res$term_name <- .covariate_term_names(res$term, type)
    n_tested <- nrow(res)
    if (max(res$pos_total) < 30L) {
      message(sprintf("[covariate_enrichment] %s %s %s: at most %d positive genes in a universe. Power is low, so few or no terms is not evidence of absence.",
                      base, side, toupper(type), max(res$pos_total)))
    }
    res <- res[res$pos_count >= min_pos, , drop = FALSE]
    res <- res[order(res$p_value, res$term), cols, drop = FALSE]
    utils::write.table(res, .out(out), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
    do.call(.record_counts, stats::setNames(list(list(status = if (nrow(res)) "reported" else "no tested term reaches min_pos",
                                                       tested = n_tested, reported = nrow(res))), basename(out)))
    if (isTRUE(verbose)) {
      message(sprintf("[covariate_enrichment] %s %s %s: %d terms significant at p_adj <= 0.05 of %d tested",
                      base, side, toupper(type), sum(res$p_adj <= 0.05), n_tested))
    }
    written <- c(written, out)
  }
  written
}

#' @noRd
.covariate_term_names <- function(ids, type) {
  if (type == "go") {
    found <- suppressMessages(AnnotationDbi::select(GO.db::GO.db, keys = unique(ids), columns = "TERM", keytype = "GOID"))
    return(found$TERM[match(ids, found$GOID)])
  }
  entries <- system.file("extdata", "interpro_entry.list.tsv", package = "dndsR")
  if (!nzchar(entries)) return(rep(NA_character_, length(ids)))
  e <- utils::read.delim(entries, quote = "", stringsAsFactors = FALSE)
  e$ENTRY_NAME[match(ids, e$ENTRY_AC)]
}
