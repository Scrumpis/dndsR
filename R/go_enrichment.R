#' GO enrichment with topGO (DAG-aware) for query/subject columns
#'
#' Uses topGO algorithms (classic/elim/weight/weight01) to test enrichment of GO terms
#' among positively selected pairs (dNdS > pos_threshold) vs background, with an
#' annotation-aware universe (drop rows with no GO for that side) by default.
#'
#' @section Calibration:
#' This test does not adjust for gene length or dS, and short genes or genes with small dS pass a dN/dS
#' threshold far more often. In simulated evolution with annotation unrelated to omega, default settings
#' reported at least one false term in up to 43% of runs at one plant pair, and much less at others:
#' `docs/validation/enrichment-confounding.md`. With every term null, that rate is both the family-wise
#' error rate and the false discovery rate. It comes from confounding by length and dS: when the call did
#' not depend on them, the correction held (`docs/validation/enrichment-error-calibration.md`). Treat
#' terms as exploratory. Defaults are unchanged.
#' Each run gives a warning, and writes it with its settings to `<comparison>_go_enrichment_notice.json`.
#' `covariate_enrichment()` adjusts for length and dS, and has its own limits.
#'
#' @param dnds_annot_file Path to single <comp>_dnds_annot.tsv (single mode).
#' @param comparison_file Batch mode: whitespace-delimited file with
#'   columns: comparison_name, query_fasta, query_gff, subject_fasta, subject_gff.
#' @param output_dir Root directory that contains per-comparison folders (batch mode).
#' @param sides c("query","subject") which side(s) to analyze.
#' @param ontologies c("BP","MF","CC") which GO branches.
#' @param algorithm topGO algorithm: one of "weight01","elim","classic","weight".
#' @param statistic topGO statistic: usually "fisher" (default) or "ks".
#' @param pos_threshold Numeric OR character quantile spec. If numeric, dNdS > pos_threshold defines "positive".
#'   If character, use "q<prob>" or "quantile:<prob>" (e.g., "q0.95") to set the threshold to that quantile
#'   of dNdS *after filtering* (and after drop_rows_without_go if enabled).
#' @param max_dnds Drop rows with dNdS >= max_dnds or NA (default 10).
#' @param filter_expr Optional character filter evaluated in the data
#'   (e.g., "q_gff_seqname == s_gff_seqname").
#' @param drop_rows_without_go If TRUE (default), universe is genes with >=1 GO for that side.
#' @param node_min Minimum term size (topGO nodeSize) to keep (default 10).
#' @param node_max Maximum term size (filtered after test; default Inf).
#' @param p_adjust "BH" (default) or "none". "BH" is Benjamini-Hochberg across the family set by
#'   \code{adjust_scope}, applied to whatever p-values \code{algorithm} gives. "none" copies
#'   \code{raw_p} to \code{p_adj} unchanged. topGO's topology-aware algorithms test each term
#'   conditional on others, so their p-values are not independent; see the interpretation guide.
#' @param make_plots If TRUE, writes a top-N bubble plot per result.
#' @param top_n Number of rows to plot.
#' @param exclude_gos Character vector of GO IDs to exclude globally
#'   from positives/background and from tested nodes (default NULL).
#' @param exclude_descendants If TRUE, also exclude descendants of each GO ID (default FALSE).
#' @param exclude_descendants_depth Integer depth limit for descendant exclusion;
#'   1 = direct children only, Inf = entire subtree (default Inf).
#' @param exclude_descendants_limit Hard cap on total excluded nodes per (side,ontology)
#'   run to avoid accidentally nuking huge swaths (default 5000).
#' @param include_definition If TRUE (default), append TERM definition from GO.db.
#' @param alpha Numeric FDR reference level for color scale (default 0.05).
#' @param verbose If TRUE, prints summary of GO filtering (default FALSE).
#' @param threads Integer; maximum number of parallel workers (forked processes; default 4). 
#'   In batch mode, workers are applied across (comparison, side) jobs. 
#'   On Windows, runs sequentially (no forking).
#' @param adjust_scope "global" (default) corrects once across every tested term in all requested
#'   \code{ontologies}, separately for each comparison and side. "per_ontology" corrects each
#'   ontology alone. Output records it as \code{adjust_scope}, with the family size in \code{n_tested}.
#' @param ... Additional arguments passed on to 'topGO::runTest()', e.g. `score`,
#'   `ties.method`, etc. Core arguments `object`, `algorithm`, and `statistic`
#'   are always set by dndsR and cannot be overridden.
#'
#' @param unique_pairs Logical. In batch mode, skip the comparisons that
#'   `calculate_dnds(unique_pairs = TRUE)` skips: a later row naming the same two
#'   genomes, in either order, with no McDonald-Kreitman inputs of its own. Pass the
#'   same value to every step of one analysis. Default `FALSE`, which uses every row.
#' @return Invisibly: vector of output TSV paths (batch or single).
#' @export
go_enrichment <- function(
  dnds_annot_file = NULL,
  comparison_file = NULL,
  output_dir = getwd(),
  sides = c("query", "subject"),
  ontologies = c("BP", "MF", "CC"),
  algorithm = c("weight01", "elim", "classic", "weight"),
  statistic = c("fisher", "ks"),
  pos_threshold = 1,
  max_dnds = 10,
  filter_expr = NULL,
  drop_rows_without_go = TRUE,
  node_min = 10,
  node_max = Inf,
  p_adjust = c("BH", "none"),
  make_plots = TRUE,
  top_n = 20,
  exclude_gos = NULL,
  exclude_descendants = FALSE,
  exclude_descendants_depth = Inf,
  exclude_descendants_limit = 5000,
  include_definition = TRUE,
  alpha = 0.05,
  verbose = FALSE,
  threads = 4,
  adjust_scope = c("global", "per_ontology"),
  unique_pairs = FALSE,
  ...
) {

  # ---- deps ----
  if (!requireNamespace("topGO", quietly = TRUE)) {
    stop("Package 'topGO' is required. Install via Bioconductor.", call. = FALSE)
  }
  if (!requireNamespace("GO.db", quietly = TRUE)) {
    stop("Package 'GO.db' is required. Install via Bioconductor.", call. = FALSE)
  }
  if (!requireNamespace("AnnotationDbi", quietly = TRUE)) {
    stop("Package 'AnnotationDbi' is required. Install via Bioconductor.", call. = FALSE)
  }

  # Ensure topGO is ATTACHED so its on-attach side effects (GOBPTerm/GOMFTerm/GOCCTerm)
  # exist for topGO internals that refer to them as plain symbols.
  if (!"package:topGO" %in% search()) {
    suppressMessages(base::attachNamespace("topGO"))
  }
  
  # sanity check (now safe to look in the attached package env)
  topgo_pkg <- as.environment("package:topGO")
  ok_terms <- exists("GOBPTerm", envir = topgo_pkg, inherits = FALSE) &&
              exists("GOMFTerm", envir = topgo_pkg, inherits = FALSE) &&
              exists("GOCCTerm", envir = topgo_pkg, inherits = FALSE)
  
  if (!ok_terms) {
    stop(
      "topGO did not create GOBPTerm/GOMFTerm/GOCCTerm on attach. ",
      "This usually indicates a broken/partial topGO installation.",
      call. = FALSE
    )
  }

  # extra args to pass to topGO::runTest()
  topgo_dots <- list(...)

  sides      <- match.arg(sides, choices = c("query", "subject"), several.ok = TRUE)
  ontologies <- match.arg(ontologies, choices = c("BP", "MF", "CC"), several.ok = TRUE)
  algorithm  <- match.arg(algorithm, choices = c("weight01", "elim", "classic", "weight"))
  statistic  <- match.arg(statistic, choices = c("fisher", "ks"))
  p_adjust   <- match.arg(p_adjust, choices = c("BH", "none"))
  adjust_scope <- match.arg(adjust_scope, choices = c("global", "per_ontology"))
  threads <- suppressWarnings(as.integer(threads))
  if (is.na(threads) || threads < 1L) threads <- 1L
  message(sprintf("[go_enrichment] threads=%d (pid=%d)", threads, Sys.getpid()))
  warning(.enrichment_notice("go_enrichment"), call. = FALSE)
  record_settings <- .settings_from_formals(go_enrichment, environment())
  notice_settings <- list(algorithm = algorithm, statistic = statistic, pos_threshold = pos_threshold, max_dnds = max_dnds,
                          filter_expr = filter_expr, node_min = node_min, p_adjust = p_adjust, adjust_scope = adjust_scope,
                          ontologies = ontologies, sides = sides)
  if (isTRUE(make_plots) && threads > 8L && !is.null(comparison_file)) {
    warning(
      "[go_enrichment] make_plots=TRUE with threads>8 may be I/O-heavy (many SVG writes). ",
      "Consider lowering threads.",
      call. = FALSE
    )
  }

  # --- helpers ---
  .read_ws <- function(path, header_try = TRUE) {
    .read_names_table(
      path,
      header = header_try,      sep = "",
      quote = "\"",
      stringsAsFactors = FALSE,
      comment.char = "",
      strip.white = TRUE,
      blank.lines.skip = TRUE,
      check.names = FALSE
    )
  }

  .read_comparisons <- function(x) {
    req <- c("comparison_name", "query_fasta", "query_gff", "subject_fasta", "subject_gff")
    if (is.data.frame(x)) {
      stopifnot(all(req %in% names(x)))
      return(x[, req, drop = FALSE])
    }
    df1 <- try(.read_ws(x, header_try = TRUE), silent = TRUE)
    if (!inherits(df1, "try-error") && all(req %in% names(df1))) {
      return(df1[, req, drop = FALSE])
    }
    df2 <- .read_ws(x, header_try = FALSE)
    stopifnot(ncol(df2) >= 5)
    names(df2)[1:5] <- req
    df2[, req, drop = FALSE]
  }

  .apply_filter <- function(d) {
    .filter_dnds(d, filter_expr = filter_expr, max_dnds = max_dnds)
  }

  .resolve_pos_threshold <- function(dnds_vals, pos_threshold, verbose = FALSE) {
    # numeric threshold: keep existing behavior
    if (is.numeric(pos_threshold) && length(pos_threshold) == 1L && is.finite(pos_threshold)) {
      return(as.numeric(pos_threshold))
    }

    # character quantile spec: "q0.95" or "quantile:0.95"
    if (is.character(pos_threshold) && length(pos_threshold) == 1L && nzchar(pos_threshold)) {
      s <- trimws(pos_threshold)

      q <- NA_real_
      if (grepl("^q\\s*\\d*\\.?\\d+$", s, ignore.case = TRUE)) {
        q <- suppressWarnings(as.numeric(sub("^q\\s*", "", s, ignore.case = TRUE)))
      } else if (grepl("^quantile\\s*:\\s*\\d*\\.?\\d+$", s, ignore.case = TRUE)) {
        q <- suppressWarnings(as.numeric(sub("^quantile\\s*:\\s*", "", s, ignore.case = TRUE)))
      }

      if (!is.na(q) && is.finite(q) && q > 0 && q < 1) {
        thr <- as.numeric(stats::quantile(dnds_vals, probs = q, na.rm = TRUE, names = FALSE, type = 7))
        if (isTRUE(verbose)) {
          message(sprintf("  [go_enrichment] pos_threshold=%s -> quantile %.3f threshold=%.6g", s, q, thr))
        }
        return(thr)
      }

      stop(
        "[go_enrichment] Invalid pos_threshold character spec: '", pos_threshold,
        "'. Use e.g. 'q0.95' or 'quantile:0.95'.",
        call. = FALSE
      )
    }

    stop(
      "[go_enrichment] pos_threshold must be a single numeric value or a character quantile spec (e.g., 'q0.95').",
      call. = FALSE
    )
  }
  # Named logical vector (GOID = TRUE) for fast membership checks
  .build_exclude_set <- function(excl) {
    if (is.null(excl) || !length(excl)) return(NULL)
    x <- unique(as.character(excl))
    stats::setNames(rep(TRUE, length(x)), x)
  }

  # Depth-/limit-aware descendant expansion using CHILDREN maps
  .expand_descendants <- function(seeds, ontology, depth = Inf, limit = Inf) {
    if (!length(seeds)) return(seeds)
    ontology <- as.character(ontology)
    if (length(ontology) != 1L) ontology <- ontology[[1L]]

    child_map <- switch(
      ontology,
      BP = GO.db::GOBPCHILDREN,
      MF = GO.db::GOMFCHILDREN,
      CC = GO.db::GOCCCHILDREN,
      stop("Unknown ontology: ", ontology, call. = FALSE)
    )

    seen <- unique(seeds)
    frontier <- unique(seeds)
    cur_depth <- 0L

    while (length(frontier) && cur_depth < depth) {
      kids <- unique(
        unlist(
          AnnotationDbi::mget(frontier, child_map, ifnotfound = NA),
          use.names = FALSE
        )
      )
      kids <- kids[!is.na(kids)]
      kids <- setdiff(kids, seen)
      if (!length(kids)) break
      seen <- c(seen, kids)
      if (is.finite(limit) && length(seen) > limit) {
        warning(
          sprintf(
            "Descendant exclusion capped at %d nodes for ontology %s.",
            limit, ontology
          ),
          call. = FALSE
        )
        seen <- unique(seen)[seq_len(limit)]
        break
      }
      frontier <- kids
      cur_depth <- cur_depth + 1L
    }
    unique(seen)
  }

  # Extract GO IDs from one row's GO string (semicolon-delimited), with exclusions applied
  .extract_go_ids <- function(s, exclude_set = NULL) {
    s <- as.character(s)
    if (is.na(s) || !nzchar(s)) return(character(0))
    v <- strsplit(s, ";", fixed = TRUE)[[1L]]
    ids <- unique(grep("^GO:\\d{7}$", v, value = TRUE))
    if (!length(ids)) return(character(0))

    if (!is.null(exclude_set)) {
      ex <- as.logical(exclude_set[ids])
      ex[is.na(ex)] <- FALSE
      ids <- ids[!ex]
    }
    ids
  }

  # ---- plotting helpers (match IPR style) ----
  .upper_padj <- function(d, alpha) {
    max_p <- suppressWarnings(max(d$p_adj, na.rm = TRUE))
    if (!is.finite(max_p)) max_p <- alpha
    eps <- max(1e-12, alpha * 1e-6)
    max(max_p, alpha + eps)
  }

  .padj_scale <- function(upper, legend_name) {
    oob_fun <- if (requireNamespace("scales", quietly = TRUE)) scales::squish else NULL
    ggplot2::scale_color_viridis_c(
      option = "viridis",
      direction = -1,
      limits = c(0, upper),
      oob = oob_fun,
      name = legend_name
    )
  }

  # ---------- font & plotting helpers (match ipr_enrichment) ----------
  .bundled_font_path <- function() {
    ttf <- system.file("fonts", "LiberationSans-Bold.ttf", package = "dndsR")
    if (!nzchar(ttf) || !file.exists(ttf)) return(NULL)
    ttf
  }

  .setup_showtext <- function() {
    ttf <- .bundled_font_path()
    if (is.null(ttf)) return(NULL)

    if (!requireNamespace("showtext", quietly = TRUE)) return(NULL)
    if (!requireNamespace("sysfonts", quietly = TRUE)) return(NULL)

    ok <- try({
      sysfonts::font_add(family = "Liberation Sans Bold", regular = ttf)
      showtext::showtext_auto(TRUE)
      TRUE
    }, silent = TRUE)

    if (isTRUE(ok)) "Liberation Sans Bold" else NULL
  }

  .register_svglite_mapping <- function() {
    if (!requireNamespace("svglite", quietly = TRUE)) return(NULL)
    ttf <- .bundled_font_path()
    if (is.null(ttf)) return(NULL)

    function(file, ...) svglite::svglite(
      file,
      user_fonts = list(`Liberation Sans Bold` = ttf),
      ...
    )
  }

  .pick_sans_family <- function() {
    fam <- .setup_showtext()
    if (!is.null(fam)) return(fam)
    "sans"
  }

  .svg_device <- function() {
    dev_map <- .register_svglite_mapping()
    if (!is.null(dev_map)) return(dev_map)
    if (requireNamespace("svglite", quietly = TRUE)) return(function(file, ...) svglite::svglite(file, ...))
    NULL
  }
                                             
  # ---- FAST ontology/obsolete cache (preserves logic, avoids per-gene select()) ----
  .build_go_cache <- function(go_vec, exclude_set = NULL, verbose = FALSE) {
    go_vec <- as.character(go_vec)

    raw_list <- lapply(go_vec, .extract_go_ids, exclude_set = exclude_set)
    all_ids <- unique(unlist(raw_list, use.names = FALSE))
    all_ids <- all_ids[!is.na(all_ids) & nzchar(all_ids)]

    if (!length(all_ids)) {
      return(list(raw_list = raw_list, id2ont = character(0)))
    }

    # Drop obsolete ONCE
    obs <- AnnotationDbi::mget(all_ids, GO.db::GOOBSOLETE, ifnotfound = NA)
    is_obs <- vapply(
      obs,
      function(x) is.character(x) && length(x) >= 1L && nzchar(x[1L]),
      logical(1)
    )
    ids2 <- all_ids[!is_obs]
    if (!length(ids2)) {
      return(list(raw_list = raw_list, id2ont = character(0)))
    }

    # Lookup ontology ONCE
    tab <- try(
      if (isTRUE(verbose)) {
        AnnotationDbi::select(
          GO.db::GO.db,
          keys = ids2,
          keytype = "GOID",
          columns = "ONTOLOGY"
        )
      } else {
        suppressMessages(
          AnnotationDbi::select(
            GO.db::GO.db,
            keys = ids2,
            keytype = "GOID",
            columns = "ONTOLOGY"
          )
        )
      },
      silent = TRUE
    )

    if (inherits(tab, "try-error") || is.null(tab) || !nrow(tab)) {
      return(list(raw_list = raw_list, id2ont = character(0)))
    }

    tab <- tab[!is.na(tab$GOID) & !is.na(tab$ONTOLOGY), c("GOID", "ONTOLOGY"), drop = FALSE]
    # If select() returns duplicates, keep the first ONTOLOGY per GOID deterministically
    tab <- tab[order(tab$GOID), , drop = FALSE]
    tab <- tab[!duplicated(tab$GOID), , drop = FALSE]
    id2ont <- stats::setNames(as.character(tab$ONTOLOGY), as.character(tab$GOID))

    list(raw_list = raw_list, id2ont = id2ont)
  }

  # Build gene2GO mapping, ontology-aware and GO.db-aware (cached)
  .make_gene2go_cached <- function(ids, go_vec, ont, exclude_set = NULL, verbose = FALSE) {
    ids <- as.character(ids)
    go_vec <- as.character(go_vec)
    ont <- as.character(ont)[1L]

    cache <- .build_go_cache(go_vec, exclude_set = exclude_set, verbose = verbose)
    raw_list <- cache$raw_list
    id2ont <- cache$id2ont

    raw_n <- sum(lengths(raw_list))

    filt_list <- lapply(raw_list, function(x) {
      if (!length(x) || !length(id2ont)) return(character(0))
      o <- id2ont[x]
      x[!is.na(o) & o == ont]
    })
    filt_n <- sum(lengths(filt_list))

    keep <- lengths(filt_list) > 0L
    mapping <- stats::setNames(filt_list[keep], ids[keep])

    if (isTRUE(verbose)) {
      message(
        sprintf(
          "  [go_enrichment] %s: GO tokens=%d, kept_after_filter=%d, genes_with_go=%d/%d",
          ont, raw_n, filt_n, sum(keep), length(ids)
        )
      )
    }

    list(
      mapping = mapping,
      genes = ids[keep],
      raw_token_count = raw_n,
      kept_token_count = filt_n
    )
  }                                                            
                                                            
  base_exclude_set <- .build_exclude_set(exclude_gos)

  # Tests one ontology, without correcting or writing, so a family can span ontologies.
  .go_out_file <- function(comp, comp_dir, side, ont) {
    file.path(
      comp_dir,
      sprintf(
        "%s_%s_GO_%s_topGO_%s_%s.tsv",
        comp,
        if (side == "query") "q" else "s",
        ont,
        algorithm,
        statistic
      )
    )
  }

  .test_one <- function(d, side, ont, comp, comp_dir, runTest_args = NULL) {
    ont <- as.character(ont)
    if (length(ont) != 1L) ont <- ont[[1L]]

    id_col <- if (side == "query") "query_id" else "subject_id"
    go_col <- if (side == "query") "q_go" else "s_go"
    if (!(go_col %in% names(d))) return(NULL)
    d[[go_col]] <- as.character(d[[go_col]])

    d <- .apply_filter(d)
    if (!nrow(d)) return(NULL)

    if (drop_rows_without_go) {
      d <- d[!is.na(d[[go_col]]) & d[[go_col]] != "", , drop = FALSE]
    }
    if (!nrow(d)) return(NULL)

    pos_thr <- .resolve_pos_threshold(d$dNdS, pos_threshold, verbose = verbose)
    pos_ids <- d[[id_col]][d$dNdS > pos_thr]

    exclude_set_run <- base_exclude_set
    if (isTRUE(exclude_descendants) &&
        !is.null(exclude_set_run) &&
        length(exclude_set_run)) {
      seeds <- names(exclude_set_run)
      seeds_exp <- .expand_descendants(
        seeds,
        ont,
        depth = exclude_descendants_depth,
        limit = exclude_descendants_limit
      )
      exclude_set_run <- .build_exclude_set(seeds_exp)
    }

    g2 <- .make_gene2go_cached(
      d[[id_col]],
      d[[go_col]],
      ont = ont,
      exclude_set = exclude_set_run,
      verbose = verbose
    )
    gene2GO <- g2$mapping
    if (!length(gene2GO)) return(NULL)

    universe <- unique(names(gene2GO))
    pos_ids <- intersect(pos_ids, universe)

    geneList <- factor(as.integer(universe %in% pos_ids), levels = c(0L, 1L))
    names(geneList) <- universe

    tgd <- methods::new(
      "topGOdata",
      ontology = ont,
      allGenes = geneList,
      annot = topGO::annFUN.gene2GO,
      gene2GO = gene2GO,
      nodeSize = as.integer(node_min)
    )

    if (is.null(runTest_args)) runTest_args <- list()
    protected <- c("object", "algorithm", "statistic")
    bad <- intersect(names(runTest_args), protected)
    if (length(bad)) {
      warning(
        "[dndsR::go_enrichment] Ignoring arguments in ... that conflict with core topGO::runTest params: ",
        paste(bad, collapse = ", "),
        call. = FALSE
      )
      runTest_args[bad] <- NULL
    }

    run_args <- list(
      object = tgd,
      algorithm = algorithm,
      statistic = statistic
    )
    res <- do.call(topGO::runTest, c(run_args, runTest_args))

    raw_scores <- topGO::score(res)
    all_terms <- names(raw_scores)
    if (!length(all_terms)) return(NULL)

    if (!is.null(exclude_set_run) && length(all_terms)) {
      all_terms <- setdiff(all_terms, names(exclude_set_run))
    }
    if (!length(all_terms)) return(NULL)

    # Index by name: counts below are matched to all_terms by position.
    term_genes <- topGO::genesInTerm(tgd, all_terms)[all_terms]
    annotated <- vapply(term_genes, length, integer(1))
    sig_counts <- vapply(
      term_genes,
      function(gs) {
        sum(
          as.integer(as.character(geneList[gs])) == 1L,
          na.rm = TRUE
        )
      },
      integer(1)
    )

    keep_idx <- annotated <= node_max
    all_terms <- all_terms[keep_idx]
    annotated <- annotated[keep_idx]
    sig_counts <- sig_counts[keep_idx]
    raw_p <- unname(raw_scores[all_terms])

    cols_want <- c("TERM")
    if (isTRUE(include_definition)) cols_want <- c("TERM", "DEFINITION")

    term_map <- try(
      if (isTRUE(verbose)) {
        AnnotationDbi::select(
          GO.db::GO.db,
          keys = all_terms,
          keytype = "GOID",
          columns = cols_want
        )
      } else {
        suppressMessages(
          AnnotationDbi::select(
            GO.db::GO.db,
            keys = all_terms,
            keytype = "GOID",
            columns = cols_want
          )
        )
      },
      silent = TRUE
    )
    
    if (inherits(term_map, "try-error") || is.null(term_map) || !nrow(term_map)) {
      term_name <- rep(NA_character_, length(all_terms))
      term_def <- rep(NA_character_, length(all_terms))
    } else {
      term_map <- term_map[match(all_terms, term_map$GOID), , drop = FALSE]
      term_name <- term_map$TERM
      term_def <- if ("DEFINITION" %in% names(term_map)) {
        term_map$DEFINITION
      } else {
        NA_character_
      }
    }

    n_pos <- sum(as.integer(as.character(geneList)) == 1L)
    n_nonpos <- length(geneList) - n_pos
    # Same definition as ipr_enrichment and term_enrichment: rate in positives / rate in the rest.
    pos_rate <- if (n_pos > 0L) sig_counts / n_pos else rep(0, length(sig_counts))
    nonpos_rate <- if (n_nonpos > 0L) (annotated - sig_counts) / n_nonpos else rep(NA_real_, length(sig_counts))
    enrichment <- ifelse(nonpos_rate == 0 & pos_rate > 0, Inf,
                         ifelse(nonpos_rate == 0 & pos_rate == 0, 1, pos_rate / nonpos_rate))

    out <- data.frame(
      GO_ID = all_terms,
      term_name = term_name,
      term_def = term_def,
      annotated = annotated,
      significant = sig_counts,
      raw_p = raw_p,
      p_adj = 1,
      p_adjust_method = p_adjust,
      adjust_scope = if (p_adjust == "none") "none" else adjust_scope,
      n_tested = 0L,
      enrichment = enrichment,
      label = ifelse(
        is.na(term_name) | !nzchar(term_name),
        all_terms,
        paste0(all_terms, " ", term_name)
      ),
      side = side,
      ontology = ont,
      comparison = comp,
      stringsAsFactors = FALSE
    )
    if (!isTRUE(include_definition)) out$term_def <- NULL

    out_file <- .go_out_file(comp, comp_dir, side, ont)

    # An ontology with no positive genes writes nothing, but its terms were tested, so they
    # stay in a global family: whether to count them must not depend on the outcome.
    list(out = out, out_file = out_file, ont = ont, side = side, n_pos = n_pos)
  }

  .adjust_family <- function(p) {
    ok <- is.finite(p) & !is.na(p) & p >= 0 & p <= 1
    adj <- rep(1, length(p))
    if (!any(ok)) {
      warning("[go_enrichment] No valid p-values from topGO; setting all p_adj=1.", call. = FALSE)
      return(list(p_adj = adj, n_tested = 0L))
    }
    adj[ok] <- if (p_adjust == "BH") stats::p.adjust(p[ok], method = "BH") else p[ok]
    list(p_adj = adj, n_tested = sum(ok))
  }

  .write_one <- function(res) {
    out <- res$out; out_file <- res$out_file; ont <- res$ont; side <- res$side
    sorted <- order(out$p_adj, out$raw_p, -out$enrichment, out$GO_ID)
    utils::write.table(
      out[sorted, ],
      file = .out(out_file),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )

    if (isTRUE(make_plots)) {
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
      warning(
        "Skipping plots: package 'ggplot2' is required for plotting.",
        call. = FALSE
      )
    } else {
        plt <- out[sorted, , drop = FALSE]
        plt <- utils::head(plt, top_n)

        # What are we actually plotting?
        legend_name <- if (p_adjust == "BH") "adj p" else "p"
        sig_label   <- if (p_adjust == "BH") "adj p" else "p"

        # define significance using whatever p_adj contains (BH-adjusted or raw)
        plt$is_significant <- is.finite(plt$p_adj) & !is.na(plt$p_adj) & (plt$p_adj <= alpha)

        # Order rows: most significant first (top of plot)
        plt <- plt[order(plt$p_adj, -plt$enrichment, plt$GO_ID), , drop = FALSE]

        # Make a discrete y with TOP = first row in plt
        # (ggplot discrete scale puts the LAST factor level at the TOP)
        plt$y_lab <- factor(plt$label, levels = rev(plt$label))

        # Compute cut line: below the last significant term in THIS ordered plt
        cut_y <- NULL
        sig_idx <- which(plt$is_significant)
        if (length(sig_idx) > 0L && max(sig_idx) < nrow(plt)) {
          i_last_sig <- max(sig_idx)

          # With levels=rev(label), ggplot's numeric y positions are:
          # position(i) = nrow(plt) - i + 1  (bottom=1, top=n)
          n <- nrow(plt)
          pos_last_sig <- n - i_last_sig + 1
          # boundary between last_sig and next row is halfway down:
          cut_y <- pos_last_sig - 0.5
        }

        upper <- .upper_padj(plt, alpha)

        base_family <- .pick_sans_family()

        gg <- ggplot2::ggplot(
          plt,
          ggplot2::aes(
            x = enrichment,
            y = y_lab,
            size = significant,
            color = p_adj
          )
        ) +
          ggplot2::geom_point() +
          .padj_scale(upper = upper, legend_name = legend_name) +
          ggplot2::labs(
            x = "Enrichment (pos/bg)",
            y = sprintf("GO %s (%s)", ont, side),
            size = "# pos"
          ) +
          ggplot2::theme_minimal(base_size = 12, base_family = base_family)

        if (!is.null(cut_y)) {
          gg <- gg +
            ggplot2::geom_hline(yintercept = cut_y, linetype = "dashed", linewidth = 0.6) +
            ggplot2::annotate(
              "text",
              x = -Inf,
              y = cut_y,
              label = sprintf("%s \u2264 %.3g", sig_label, alpha),
              hjust = -0.05,
              vjust = -0.4,
              size = 3.5
            ) +
            ggplot2::coord_cartesian(clip = "off")
        }

        out_svg <- sub("\\.tsv$", "_topN.svg", out_file)
        dev_fun <- .svg_device()

        if (!is.null(dev_fun)) {
          ggplot2::ggsave(.out(out_svg), gg, device = dev_fun, width = 11, height = 9)
        } else {
          ggplot2::ggsave(.out(out_svg), gg, width = 11, height = 9)
        }
      }
    }
    out_file
  }

  # All requested ontologies for one comparison and side: test, correct, then write.
  .run_side <- function(d, side, comp, comp_dir) {
    tested <- list()
    for (ont in ontologies) {
      r <- .test_one(d, side, ont, comp, comp_dir, runTest_args = topgo_dots)
      if (!is.null(r)) tested[[ont]] <- r
    }
    if (length(tested) && identical(adjust_scope, "global")) {
      fam <- .adjust_family(unlist(lapply(tested, function(r) r$out$raw_p), use.names = FALSE))
      ends <- cumsum(vapply(tested, function(r) nrow(r$out), integer(1)))
      starts <- c(1L, utils::head(ends, -1L) + 1L)
      for (i in seq_along(tested)) {
        tested[[i]]$out$p_adj <- fam$p_adj[starts[i]:ends[i]]
        tested[[i]]$out$n_tested <- fam$n_tested
      }
    } else if (length(tested)) {
      for (i in seq_along(tested)) {
        fam <- .adjust_family(tested[[i]]$out$raw_p)
        tested[[i]]$out$p_adj <- fam$p_adj
        tested[[i]]$out$n_tested <- fam$n_tested
      }
    }
    paths <- character(0)
    for (ont in ontologies) {
      r <- tested[[ont]]
      if (!is.null(r) && r$n_pos > 0L) {
        paths <- c(paths, .write_one(r))
        do.call(.record_counts, stats::setNames(list(list(status = "reported", positive_genes = r$n_pos, tested = nrow(r$out))),
                                                basename(r$out_file)))
        next
      }
      # No result is still a result: a header-only table and the reason in the record.
      f <- .go_out_file(comp, comp_dir, side, ont)
      cols <- c("GO_ID", "term_name", if (isTRUE(include_definition)) "term_def", "annotated", "significant", "raw_p", "p_adj",
                "p_adjust_method", "adjust_scope", "n_tested", "enrichment", "label", "side", "ontology", "comparison")
      utils::write.table(stats::setNames(data.frame(matrix(nrow = 0, ncol = length(cols))), cols), file = .out(f),
                         sep = "\t", quote = FALSE, row.names = FALSE)
      why <- if (is.null(r)) "no genes, GO terms or testable terms" else sprintf("no positive genes (%d terms tested)", nrow(r$out))
      do.call(.record_counts, stats::setNames(list(list(status = why, positive_genes = if (is.null(r)) 0L else r$n_pos,
                                                         tested = if (is.null(r)) 0L else nrow(r$out))), basename(f)))
      message(sprintf("[go_enrichment] %s %s %s: nothing reported (%s); wrote a header-only %s", comp, side, ont, why, basename(f)))
      paths <- c(paths, f)
    }
    paths
  }

  .run_comp_side <- function(comp, comp_dir, side) {
    in_file <- file.path(comp_dir, paste0(comp, "_dnds_annot.tsv"))
    if (!file.exists(in_file)) {
      stop("Missing annotated file: ", in_file, ". Run append_annotations first.", call. = FALSE)
    }
    d <- .read_id_table(
      in_file,
      sep = "\t",
      header = TRUE,
      stringsAsFactors = FALSE,
      quote = "",
      comment.char = ""
    )

    paths <- .run_side(d, side, comp, comp_dir)
    if (!length(paths)) message("No GO enrichments produced for ", comp, " side=", side)
    paths
  }
                                                            
  # ---- batch vs single ----
  if (!is.null(comparison_file)) {
    df <- .read_comparisons(comparison_file)
    df <- .drop_comparisons(df, .unique_pairs_skip(comparison_file, unique_pairs, "go_enrichment"))

    jobs <- expand.grid(
      i = seq_len(nrow(df)),
      side = sides,
      KEEP.OUT.ATTRS = FALSE,
      stringsAsFactors = FALSE
    )

    run_one_job <- function(k) {
      i <- jobs$i[k]
      side <- jobs$side[k]
      comp <- df$comparison_name[i]
      comp_dir <- file.path(output_dir, comp)
      dir.create(comp_dir, showWarnings = FALSE, recursive = TRUE)
      # Clean, non-jumbled progress line in the main console:
      message(sprintf("[go_enrichment] %s %s (logging to %s/%s_%s_topGO.log)",
                      comp, side, comp_dir, comp, side))
      log_file <- file.path(comp_dir, sprintf("%s_%s_topGO.log", comp, side))
      
      .dndsr_with_log(
        log_file = log_file,
        tag = "go_enrichment",
        header = c(
          sprintf("[go_enrichment] comp=%s side=%s", comp, side),
          sprintf("[go_enrichment] pid=%d threads=%d", Sys.getpid(), threads)
        ),
        expr = {
          in_file <- file.path(comp_dir, paste0(comp, "_dnds_annot.tsv"))
          .check_record(in_file, .record_of_table(in_file, comp_dir, comp), rerun = "append_annotations with this comparison file",
                        expect = .genome_expect(df, i), step = "append_annotations")
          .publish_scope(dir = comp_dir, record_file = file.path(comp_dir, sprintf("%s_%s_go_enrichment_record.json", comp, side)),
                         step = "go_enrichment", inputs = c(table = in_file), settings = record_settings,
                         identities = .go_identity(), expr = .run_comp_side(comp, comp_dir, side))
        }
      )
    }

    outs_list <- .parallel_lapply(seq_len(nrow(jobs)), run_one_job, threads, "go_enrichment")

    outs <- unlist(outs_list, use.names = FALSE)
    for (comp in df$comparison_name) {
      .write_enrichment_notice(file.path(output_dir, comp), comp, "go_enrichment", notice_settings)
    }
    message("All topGO enrichments complete.")
    return(invisible(outs))
  }
                                                            
  # ---- single mode ----
  if (is.null(dnds_annot_file)) {
    stop(
      "Provide either comparison_file (batch) OR dnds_annot_file (single).",
      call. = FALSE
    )
  }

  comp_dir <- dirname(dnds_annot_file)
  comp_name <- sub("_dnds_annot\\.tsv$", "", basename(dnds_annot_file))

  d <- .read_id_table(
    dnds_annot_file,
    sep = "\t",
    header = TRUE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = ""
  )

  run_one_side <- function(sd) {
    message(sprintf("[go_enrichment] %s %s (logging to %s/%s_%s_topGO.log)",
                    comp_name, sd, comp_dir, comp_name, sd))
    
    log_file <- file.path(comp_dir, sprintf("%s_%s_topGO.log", comp_name, sd))
    
    .dndsr_with_log(
      log_file = log_file,
      tag = "go_enrichment",
      header = c(
        sprintf("[go_enrichment] comp=%s side=%s", comp_name, sd)
      ),
      expr = .publish_scope(dir = comp_dir, record_file = file.path(comp_dir, sprintf("%s_%s_go_enrichment_record.json", comp_name, sd)),
                            step = "go_enrichment", inputs = c(table = dnds_annot_file), settings = record_settings,
                            identities = .go_identity(), expr = .run_side(d, sd, comp_name, comp_dir))
    )

  }

  outs_list <- .parallel_lapply(sides, run_one_side, threads, "go_enrichment")
                                                                                                                    
  outs <- unlist(outs_list, use.names = FALSE)
  .write_enrichment_notice(comp_dir, comp_name, "go_enrichment", notice_settings)
  message("topGO enrichment complete for: ", dnds_annot_file)
  invisible(outs)                                                            
}
