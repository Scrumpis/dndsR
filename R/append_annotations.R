#' Append annotations from query & subject GFFs to dN/dS results
#'
#' Appends annotation strings and extracted term IDs (e.g., InterPro/IPR, GO) from
#' query and subject GFF3 files onto a dN/dS results table. Supports single-file
#' mode and batch mode via a comparison table.
#'
#' @param dnds_file Path to a dN/dS TSV (single mode). Must contain columns
#'   \code{query_id} and \code{subject_id}.
#' @param query_gff Path to a query GFF3 file (single mode).
#' @param subject_gff Path to a subject GFF3 file (single mode).
#' @param output_file Optional output path (single mode). If \code{NULL}, returns
#'   the annotated data.frame instead of writing to disk.
#' @param comparison_file Path to a whitespace-delimited file (tabs/spaces; header or not)
#'   with columns: \code{comparison_name}, \code{query_fasta}, \code{query_gff},
#'   \code{subject_fasta}, \code{subject_gff}. If provided, batch mode is used and
#'   outputs are written beside each per-comparison dN/dS file.
#' @param output_dir Root directory containing per-comparison folders (batch mode).
#' @param custom Optional comma-separated patterns like \code{"REX{5},TOM{8}"} meaning
#'   PREFIX followed by exactly N digits; produces \code{q_<prefix>} / \code{s_<prefix>}
#'   columns (lowercased) when present.
#' @param threads Integer threads to use for per-ID annotation. If \code{NULL}/\code{NA},
#'   uses \code{options(dndsR.threads)} or \code{DNDSR_THREADS}; defaults to 1.
#' @param overwrite Kept for compatibility and ignored: outputs are always made afresh, because a reused file could come from other inputs or settings. Each unit of output is published with a record of what made it (\code{*_record.json}); see \code{docs/output-files.md}. In batch mode, the dN/dS table must be the one \code{calculate_dnds} wrote from this comparison file's genomes and GFFs (its record is checked); otherwise the run stops, naming the step to rerun.
#'
#' @details
#' In batch mode, each comparison is expected at:
#' \code{file.path(output_dir, comparison_name, paste0(comparison_name, "_dnds.tsv"))}.
#' The annotated output is written as \code{<comparison_name>_dnds_annot.tsv} in the
#' same folder.
#'
#' Verbose messages can be enabled with \code{options(dndsR.verbose = TRUE)} (or
#' \code{options(dndsR.cli.verbose = TRUE)}).
#'
#' @param unique_pairs Logical. In batch mode, skip the comparisons that
#'   `calculate_dnds(unique_pairs = TRUE)` skips: a later row naming the same two
#'   genomes, in either order, with no McDonald-Kreitman inputs of its own. Pass the
#'   same value to every step of one analysis. Default `FALSE`, which uses every row.
#' @return In single mode: a data.frame (unless \code{output_file} is provided, in which
#'   case the output path is returned). In batch mode: (invisibly) a character vector
#'   of output paths.
#'
#' @export
append_annotations <- function(dnds_file = NULL,
                               query_gff = NULL,
                               subject_gff = NULL,
                               output_file = NULL,
                               comparison_file = NULL,
                               output_dir = getwd(),
                               custom = NULL,
                               threads = NULL,
                               overwrite = FALSE,
                               unique_pairs = FALSE) {

  ## ---------- lightweight verbose helper ----------
  vmsg <- function(...) {
    if (isTRUE(getOption("dndsR.verbose")) || isTRUE(getOption("dndsR.cli.verbose"))) {
      message(...)
    }
  }

  ## ---------- thread resolver & parallel lapply ----------
  .resolve_threads <- function(th) {
    if (is.null(th) || is.na(th)) {
      opt <- getOption("dndsR.threads", NULL)
      if (is.null(opt)) {
        env <- Sys.getenv("DNDSR_THREADS", "")
        if (nzchar(env) && grepl("^[0-9]+$", env)) as.integer(env) else 1L
      } else as.integer(opt)
    } else {
      as.integer(th)
    }
  }

  plapply <- function(X, FUN, threads = 1L, ...) {
    threads <- max(1L, as.integer(threads))
    if (.Platform$OS.type != "windows" && threads > 1L) {
      # Prescheduled, because there can be one job per gene ID.
      res <- suppressWarnings(parallel::mclapply(X, FUN, mc.cores = threads, mc.preschedule = TRUE, ...))
      .check_workers(res, "append_annotations", lost = any(vapply(res, is.null, logical(1))))
      return(res)
    } else {
      return(lapply(X, FUN, ...))
    }
  }

  ## ---------- readers ----------
  .read_ws <- function(path, header_try = TRUE) {
    .read_names_table(path, header = header_try, sep = "", quote = "\"",
                      stringsAsFactors = FALSE, comment.char = "",
                      strip.white = TRUE, blank.lines.skip = TRUE, check.names = FALSE)
  }

  .read_comparisons <- function(x) {
    req <- c("comparison_name","query_fasta","query_gff","subject_fasta","subject_gff")
    if (is.data.frame(x)) { stopifnot(all(req %in% names(x))); return(x[, req, drop = FALSE]) }
    df1 <- try(.read_ws(x, header_try = TRUE), silent = TRUE)
    if (!inherits(df1, "try-error") && all(req %in% names(df1))) return(df1[, req, drop = FALSE])
    df2 <- .read_ws(x, header_try = FALSE)
    if (ncol(df2) < 5) stop("comparison_file must have 5 cols or a header with: ", paste(req, collapse = ", "))
    names(df2)[1:5] <- req
    df2[, req, drop = FALSE]
  }

  ## ---------- term patterns & normalizers ----------
  .default_term_patterns <- function() {
    list(
      GO      = "(?<![A-Za-z0-9])GO:\\d{7}(?![A-Za-z0-9])",
      IPR     = "(?<![A-Za-z0-9])(?:InterPro:)?IPR\\d{6}(?![A-Za-z0-9])",
      KEGG    = "(?<![A-Za-z0-9])(?:KEGG:)?(?:K\\d{5}|map\\d{5})(?![A-Za-z0-9])",
      PANTHER = "(?<![A-Za-z0-9])PTHR\\d{5,6}(?:\\:SF\\d+)?(?![A-Za-z0-9])",
      PFAM    = "(?<![A-Za-z0-9])PF\\d{5}(?![A-Za-z0-9])",
      TIGRFAM = "(?<![A-Za-z0-9])TIGR\\d{5}(?![A-Za-z0-9])",
      COG     = "(?<![A-Za-z0-9])COG\\d{4}(?![A-Za-z0-9])"
    )
  }
  .default_normalizers <- function() {
    list(
      IPR = function(x) sub("^InterPro:", "", x, ignore.case = TRUE),
      KEGG = function(x) sub("^KEGG:", "", x, ignore.case = TRUE)
    )
  }

  .parse_custom <- function(custom) {
    if (is.null(custom) || !nzchar(custom)) return(NULL)
    toks <- strsplit(custom, ",", fixed = TRUE)[[1]]
    toks <- trimws(toks)
    out <- list()
    for (tk in toks) {
      m <- regexec("^([A-Za-z][A-Za-z0-9_]*)\\{(\\d+)\\}$", tk)
      mm <- regmatches(tk, m)[[1]]
      if (length(mm) == 3) {
        key <- toupper(mm[2])
        n   <- as.integer(mm[3])
        out[[key]] <- paste0(mm[2], "\\d{", n, "}")
      } else {
        warning("Ignoring custom token (expects PREFIX{N}): ", tk)
      }
    }
    if (!length(out)) NULL else out
  }

  # Works on many lines at once. Identifiers such as ID=K12345.1 name the feature, and are not functional
  # terms. GFF3 encodes separators inside values, as in GO:0000001%2CGO:0000002, so these are decoded so
  # that each term stands alone. Decoding follows removal of IDs.
  .term_text <- function(attributes) {
    s <- gsub("(^|;)\\s*(ID|Parent)=[^;]*", "\\1", attributes, perl = TRUE)
    encoded <- !is.na(s) & grepl("%", s, fixed = TRUE)
    s[encoded] <- .decode_gff3(s[encoded])
    s
  }

  .extract_terms_from_text <- function(s, patterns, normalizers, case_insensitive = TRUE) {
    out <- structure(vector("list", length(patterns)), names = names(patterns))
    if (isTRUE(is.na(s)) || !nzchar(s)) return(out)
    for (lab in names(patterns)) {
      rx <- patterns[[lab]]
      hits <- unlist(regmatches(s, gregexpr(rx, s, perl = TRUE,
                                            ignore.case = case_insensitive)))
      if (length(hits)) {
        if (!is.null(normalizers[[lab]])) hits <- normalizers[[lab]](hits)
        out[[lab]] <- unique(hits[nzchar(hits)])
      }
    }
    out
  }

  ## Build graph + pre-extract OWN terms/attrs + OWN coords (seqid/start/end/type)
  .precompute_maps_and_terms <- function(gff_df, patterns, normalizers) {
    children    <- new.env(hash = TRUE, parent = emptyenv())
    own_terms   <- new.env(hash = TRUE, parent = emptyenv())
    own_attrs   <- new.env(hash = TRUE, parent = emptyenv())
    own_coords  <- new.env(hash = TRUE, parent = emptyenv())  # id -> list(seqid,start,end,type)

    any_rx <- paste(sprintf("(?:%s)", unname(patterns)), collapse = "|")

    .union_term_lists <- function(a, b) {
      labs <- unique(c(names(a), names(b)))
      out <- structure(vector("list", length(labs)), names = labs)
      for (lab in labs) {
        va <- if (!is.null(a[[lab]])) a[[lab]] else character(0)
        vb <- if (!is.null(b[[lab]])) b[[lab]] else character(0)
        out[[lab]] <- unique(c(va, vb))
      }
      out
    }

    .union_coords <- function(old, new) {
      # old/new are lists: seqid,start,end,type; union start=min, end=max
      if (is.null(old)) return(new)
      s1 <- suppressWarnings(as.numeric(old$start)); e1 <- suppressWarnings(as.numeric(old$end))
      s2 <- suppressWarnings(as.numeric(new$start)); e2 <- suppressWarnings(as.numeric(new$end))
      seqid <- if (!is.null(old$seqid) && !is.null(new$seqid) && identical(old$seqid, new$seqid)) old$seqid else NA_character_
      type  <- if (!is.null(old$type)  && !is.null(new$type)  && identical(old$type,  new$type))  old$type  else NA_character_
      list(
        seqid = seqid,
        start = suppressWarnings(min(c(s1, s2), na.rm = TRUE)),
        end   = suppressWarnings(max(c(e1, e2), na.rm = TRUE)),
        type  = type
      )
    }

    # Each key's first value, up to the next = or ;, once for all lines. Most lines have no term,
    # so term patterns run only on text where one matches.
    attributes <- gff_df$attributes
    first_value <- function(key) {
      value <- rep(NA_character_, length(attributes))
      present <- grepl(paste0("(?:^|;)", key, "="), attributes, perl = TRUE)
      value[present] <- sub(paste0("^(?:[^;]*;)*?", key, "=([^;=]*).*$"), "\\1", attributes[present], perl = TRUE)
      value
    }
    ids <- first_value("ID")
    # Features with no ID at all, before normalization (an ID such as "gene-" normalizes to "",
    # but the feature has an ID and keeps the behavior it had).
    anonymous <- is.na(ids) | !nzchar(ids)
    lookup <- .gff_lookup(ids, first_value("Parent"), as.character(gff_df$type))
    # extract_cds names sequences as Bioconductor does, without prefixes such as gene-.
    ids <- .gff_node(ids, lookup$separate)
    parents <- first_value("Parent")
    matches_term <- grepl(any_rx, attributes, perl = TRUE, ignore.case = TRUE)
    text <- .term_text(attributes)
    may_have_terms <- grepl(any_rx, text, perl = TRUE, ignore.case = TRUE)
    no_terms <- structure(vector("list", length(patterns)), names = names(patterns))

    for (i in which(!is.na(ids) & nzchar(ids))) {
      attr <- attributes[i]
      id <- ids[i]
      par <- parents[i]

      # children edges
      if (!is.na(par) && nzchar(par)) {
        for (p in .gff_node(strsplit(par, ",", fixed = TRUE)[[1]], lookup$separate)) {
          if (identical(p, id)) next
          cur <- if (exists(p, envir = children, inherits = FALSE)) get(p, envir = children) else character(0)
          assign(p, unique(c(cur, id)), envir = children)
        }
      }

      # own terms
      new_terms <- if (may_have_terms[i]) .extract_terms_from_text(text[i], patterns, normalizers) else no_terms
      if (exists(id, envir = own_terms, inherits = FALSE)) {
        old <- get(id, envir = own_terms)
        assign(id, .union_term_lists(old, new_terms), envir = own_terms)
      } else {
        assign(id, new_terms, envir = own_terms)
      }

      # own attrs: keep only rows with terms
      if (matches_term[i]) {
        if (exists(id, envir = own_attrs, inherits = FALSE)) {
          assign(id, unique(c(get(id, envir = own_attrs), attr)), envir = own_attrs)
        } else {
          assign(id, attr, envir = own_attrs)
        }
      } else if (!exists(id, envir = own_attrs, inherits = FALSE)) {
        assign(id, character(0), envir = own_attrs)
      }

      # own coords (union across duplicate IDs)
      new_coord <- list(
        seqid = as.character(gff_df$seqid[i]),
        start = suppressWarnings(as.numeric(gff_df$start[i])),
        end   = suppressWarnings(as.numeric(gff_df$end[i])),
        type  = as.character(gff_df$type[i])
      )
      if (exists(id, envir = own_coords, inherits = FALSE)) {
        oldc <- get(id, envir = own_coords)
        assign(id, .union_coords(oldc, new_coord), envir = own_coords)
      } else {
        assign(id, new_coord, envir = own_coords)
      }
    }

    # A feature without an ID (allowed in GFF3, common for CDS and exons) still belongs to its
    # parents: its terms and term-bearing attributes go to each of them, as a child's would.
    # Coordinates come only from features with IDs, as before.
    # Only parents that are features with IDs receive terms: a Parent naming no feature is ignored.
    for (i in which(anonymous & !is.na(parents) & nzchar(parents) & may_have_terms)) {
      new_terms <- .extract_terms_from_text(text[i], patterns, normalizers)
      for (p in unique(.gff_node(strsplit(parents[i], ",", fixed = TRUE)[[1]], lookup$separate))) {
        if (is.na(p) || !nzchar(p) || !exists(p, envir = own_coords, inherits = FALSE)) next
        old <- if (exists(p, envir = own_terms, inherits = FALSE)) get(p, envir = own_terms) else no_terms
        assign(p, .union_term_lists(old, new_terms), envir = own_terms)
        if (matches_term[i]) {
          cur <- if (exists(p, envir = own_attrs, inherits = FALSE)) get(p, envir = own_attrs) else character(0)
          assign(p, unique(c(cur, attributes[i])), envir = own_attrs)
        }
      }
    }

    list(children = children, own_terms = own_terms, own_attrs = own_attrs, own_coords = own_coords, resolve = lookup$resolve)
  }

  .union_lists <- function(lst) {
    labs <- unique(unlist(lapply(lst, names)))
    out <- structure(vector("list", length(labs)), names = labs)
    for (lab in labs) {
      vals <- unlist(lapply(lst, function(x) if (!is.null(x[[lab]])) x[[lab]] else character(0)),
                     use.names = FALSE)
      out[[lab]] <- unique(vals[nzchar(vals)])
    }
    out
  }

  ## Memoized subtree unions WITH CYCLE GUARDS.
  ## An ID is only unique within one GFF, and annotation tools often reuse names such as
  ## g1 across genomes, so these caches must be emptied before each GFF.
  subtree_caches <- list(
    terms = new.env(hash = TRUE, parent = emptyenv()),
    attrs = new.env(hash = TRUE, parent = emptyenv()),
    coords = new.env(hash = TRUE, parent = emptyenv())
  )
  .reset_subtree_caches <- function() {
    for (e in subtree_caches) rm(list = ls(e, all.names = TRUE), envir = e)
  }
  .subtree_terms <- local({
    cache <- subtree_caches$terms
    INPROG <- new.env(hash = TRUE, parent = emptyenv())

    function(id, children_env, own_terms_env) {
      if (is.null(id) || !nzchar(id)) return(structure(list(), names = character(0)))
      if (exists(id, envir = cache, inherits = FALSE)) return(get(id, envir = cache))
      if (exists(id, envir = INPROG, inherits = FALSE)) return(structure(list(), names = character(0)))

      assign(id, TRUE, envir = INPROG)
      on.exit({ if (exists(id, envir = INPROG, inherits = FALSE)) rm(list = id, envir = INPROG) }, add = TRUE)

      own  <- if (exists(id, envir = own_terms_env, inherits = FALSE)) get(id, envir = own_terms_env) else structure(list(), names = character(0))
      kids <- if (exists(id, envir = children_env,  inherits = FALSE)) get(id, envir = children_env)  else character(0)

      res <- if (length(kids)) .union_lists(c(list(own), lapply(kids, .subtree_terms, children_env = children_env, own_terms_env = own_terms_env))) else own
      assign(id, res, envir = cache); res
    }
  })

  .subtree_attrs <- local({
    cache <- subtree_caches$attrs
    INPROG <- new.env(hash = TRUE, parent = emptyenv())

    function(id, children_env, own_attrs_env) {
      if (is.null(id) || !nzchar(id)) return(character(0))
      if (exists(id, envir = cache, inherits = FALSE)) return(get(id, envir = cache))
      if (exists(id, envir = INPROG, inherits = FALSE)) return(character(0))

      assign(id, TRUE, envir = INPROG)
      on.exit({ if (exists(id, envir = INPROG, inherits = FALSE)) rm(list = id, envir = INPROG) }, add = TRUE)

      own  <- if (exists(id, envir = own_attrs_env, inherits = FALSE)) get(id, envir = own_attrs_env) else character(0)
      kids <- if (exists(id, envir = children_env,  inherits = FALSE)) get(id, envir = children_env)  else character(0)

      res <- if (length(kids)) unique(c(own, unlist(lapply(kids, .subtree_attrs, children_env = children_env, own_attrs_env = own_attrs_env), use.names = FALSE))) else own
      assign(id, res, envir = cache); res
    }
  })

  .subtree_coords <- local({
    cache <- subtree_caches$coords
    INPROG <- new.env(hash = TRUE, parent = emptyenv())

    function(id, children_env, own_coords_env) {
      if (is.null(id) || !nzchar(id)) {
        return(list(seqid = NA_character_, start = NA_real_, end = NA_real_, type = NA_character_))
      }
      if (exists(id, envir = cache, inherits = FALSE)) return(get(id, envir = cache))
      if (exists(id, envir = INPROG, inherits = FALSE)) {
        return(list(seqid = NA_character_, start = NA_real_, end = NA_real_, type = NA_character_))
      }

      assign(id, TRUE, envir = INPROG)
      on.exit({ if (exists(id, envir = INPROG, inherits = FALSE)) rm(list = id, envir = INPROG) }, add = TRUE)

      own <- if (exists(id, envir = own_coords_env, inherits = FALSE)) get(id, envir = own_coords_env) else NULL
      kids <- if (exists(id, envir = children_env, inherits = FALSE)) get(id, envir = children_env) else character(0)

      coords_list <- list()
      if (!is.null(own)) coords_list <- c(coords_list, list(own))
      if (length(kids)) {
        coords_list <- c(coords_list, lapply(kids, .subtree_coords, children_env = children_env, own_coords_env = own_coords_env))
      }

      if (!length(coords_list)) {
        res <- list(seqid = NA_character_, start = NA_real_, end = NA_real_, type = NA_character_)
        assign(id, res, envir = cache)
        return(res)
      }

      seqs <- vapply(coords_list, function(x) as.character(x$seqid), character(1))
      seqs <- seqs[!is.na(seqs) & nzchar(seqs)]
      seqid_out <- if (length(seqs) && length(unique(seqs)) == 1L) unique(seqs) else NA_character_

      starts <- suppressWarnings(as.numeric(vapply(coords_list, function(x) x$start, numeric(1))))
      ends   <- suppressWarnings(as.numeric(vapply(coords_list, function(x) x$end, numeric(1))))
      start_out <- if (any(is.finite(starts))) min(starts[is.finite(starts)]) else NA_real_
      end_out   <- if (any(is.finite(ends)))   max(ends[is.finite(ends)])     else NA_real_

      types <- vapply(coords_list, function(x) as.character(x$type), character(1))
      types <- types[!is.na(types) & nzchar(types)]
      type_out <- if (length(types) && length(unique(types)) == 1L) unique(types) else NA_character_

      res <- list(seqid = seqid_out, start = start_out, end = end_out, type = type_out)
      assign(id, res, envir = cache)
      res
    }
  })

  ## Annotate a set of IDs -> data.frame(ID, GFF_SEQID, GFF_START, GFF_END, ATTR, <terms...>)
  .annotate_id_set <- function(ids, children_env, own_terms_env, own_attrs_env, own_coords_env,
                               labs, collapse_sep = ";", threads = 1L) {
    .reset_subtree_caches()
    to_row <- function(id) {
      terms  <- .subtree_terms(id, children_env, own_terms_env)
      attrs  <- .subtree_attrs(id, children_env, own_attrs_env)
      coords <- .subtree_coords(id, children_env, own_coords_env)

      row <- c(
        ID        = id,
        GFF_SEQID = if (!is.null(coords$seqid) && nzchar(coords$seqid)) coords$seqid else NA_character_,
        GFF_START = if (!is.null(coords$start) && is.finite(coords$start)) as.character(coords$start) else NA_character_,
        GFF_END   = if (!is.null(coords$end)   && is.finite(coords$end))   as.character(coords$end)   else NA_character_,
        ATTR      = if (length(attrs)) paste(unique(attrs), collapse = collapse_sep) else NA_character_
      )
      for (L in labs) {
        v <- terms[[L]]
        row[[L]] <- if (!is.null(v) && length(v)) paste(v, collapse = collapse_sep) else NA_character_
      }
      row
    }

    rows <- plapply(ids, to_row, threads = threads)
    df <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
    rownames(df) <- NULL

    # Coerce coords to numeric where possible
    df$GFF_START <- suppressWarnings(as.numeric(df$GFF_START))
    df$GFF_END   <- suppressWarnings(as.numeric(df$GFF_END))

    df
  }

  ## ---------- single comparison ----------
  .annotate_single <- function(dnds_path, q_gff, s_gff, out_path = NULL, threads = 1L) {
    if (!file.exists(dnds_path)) stop("dN/dS file not found: ", dnds_path)
    if (!file.exists(q_gff))     stop("query_gff not found: ", q_gff)
    if (!file.exists(s_gff))     stop("subject_gff not found: ", s_gff)

    vmsg(sprintf("Reading dN/dS: %s", dnds_path))
    dnds <- .read_id_table(dnds_path, sep = "\t", header = TRUE,
                             stringsAsFactors = FALSE, quote = "", comment.char = "")

    if (!all(c("query_id","subject_id") %in% names(dnds))) {
      stop("dN/dS file must have columns 'query_id' and 'subject_id'.")
    }

    patterns    <- .default_term_patterns()
    customs     <- .parse_custom(custom)
    if (!is.null(customs)) patterns[names(customs)] <- unname(customs)
    normalizers <- .default_normalizers()

    std_order <- c("IPR","GO","KEGG","PANTHER","PFAM","TIGRFAM","COG")
    labs <- c(std_order[std_order %in% names(patterns)],
              setdiff(names(patterns), std_order))

    vmsg("Precomputing query-side maps...")
    q_maps <- .precompute_maps_and_terms(.read_gff_features(q_gff), patterns, normalizers)
    vmsg("Precomputing subject-side maps...")
    s_maps <- .precompute_maps_and_terms(.read_gff_features(s_gff), patterns, normalizers)

    q_ids <- unique(dnds$query_id)
    s_ids <- unique(dnds$subject_id)
    # Names that fit more than one feature are looked up as nothing, so their columns stay empty.
    nodes <- function(ids, maps, gff) {
      x <- as.character(ids)
      hit <- x %in% names(maps$resolve)
      x[hit] <- unname(maps$resolve[x[hit]])
      .warn_ambiguous(as.character(ids)[is.na(x)], gff)
      x[is.na(x)] <- ""
      x
    }
    q_nodes <- nodes(q_ids, q_maps, "the query GFF")
    s_nodes <- nodes(s_ids, s_maps, "the subject GFF")
    vmsg(sprintf("Annotating IDs (q=%d, s=%d) with threads=%d...", length(q_ids), length(s_ids), threads))

    tq <- max(1L, threads %/% 2L)
    ts <- max(1L, threads - tq)

    if (.Platform$OS.type != "windows" && threads > 1L) {
      j1 <- parallel::mcparallel(
        .annotate_id_set(q_nodes, q_maps$children, q_maps$own_terms, q_maps$own_attrs, q_maps$own_coords, labs, threads = tq),
        silent = TRUE
      )
      j2 <- parallel::mcparallel(
        .annotate_id_set(s_nodes, s_maps$children, s_maps$own_terms, s_maps$own_attrs, s_maps$own_coords, labs, threads = ts),
        silent = TRUE
      )
      res <- parallel::mccollect(list(j1, j2), wait = TRUE)
      .check_workers(res, "append_annotations", lost = length(res) < 2L || any(vapply(res, is.null, logical(1))))
      q_ann <- res[[1]]; s_ann <- res[[2]]
    } else {
      q_ann <- .annotate_id_set(q_nodes, q_maps$children, q_maps$own_terms, q_maps$own_attrs, q_maps$own_coords, labs, threads = tq)
      s_ann <- .annotate_id_set(s_nodes, s_maps$children, s_maps$own_terms, s_maps$own_attrs, s_maps$own_coords, labs, threads = ts)
    }

    q_ann$ID <- as.character(q_ids)    # same order as asked for
    s_ann$ID <- as.character(s_ids)
    .check_id_match(q_ann$GFF_SEQID, "query")
    .check_id_match(s_ann$GFF_SEQID, "subject")

    present_labs <- labs[vapply(labs, function(L) {
      qa <- q_ann[[L]]; sa <- s_ann[[L]]
      any(!is.na(qa) & qa != "") || any(!is.na(sa) & sa != "")
    }, logical(1))]

    d <- dnds
    mapv <- function(df, col) { v <- df[[col]]; names(v) <- df$ID; v }

    # Existing behavior: attributes + terms
    d$q_attributes <- mapv(q_ann, "ATTR")[match(d$query_id,   q_ann$ID)]
    d$s_attributes <- mapv(s_ann, "ATTR")[match(d$subject_id, s_ann$ID)]

    # Term columns an earlier annotation left, for which nothing is found now, are emptied, not kept.
    for (L in setdiff(labs, present_labs)) {
      for (col in intersect(paste0(c("q_", "s_"), tolower(L)), names(d))) d[[col]] <- NA
    }

    for (L in present_labs) {
      lname <- tolower(L)
      d[[paste0("q_", lname)]] <- mapv(q_ann, L)[match(d$query_id,   q_ann$ID)]
      d[[paste0("s_", lname)]] <- mapv(s_ann, L)[match(d$subject_id, s_ann$ID)]
    }

    # NEW: GFF coordinates (non-colliding names)
    d$q_gff_seqname <- mapv(q_ann, "GFF_SEQID")[match(d$query_id,   q_ann$ID)]
    d$q_gff_start   <- mapv(q_ann, "GFF_START")[match(d$query_id,   q_ann$ID)]
    d$q_gff_end     <- mapv(q_ann, "GFF_END")[match(d$query_id,     q_ann$ID)]

    d$s_gff_seqname <- mapv(s_ann, "GFF_SEQID")[match(d$subject_id, s_ann$ID)]
    d$s_gff_start   <- mapv(s_ann, "GFF_START")[match(d$subject_id, s_ann$ID)]
    d$s_gff_end     <- mapv(s_ann, "GFF_END")[match(d$subject_id,   s_ann$ID)]

    # Ensure numeric for downstream overlap tools
    d$q_gff_start <- suppressWarnings(as.numeric(d$q_gff_start))
    d$q_gff_end   <- suppressWarnings(as.numeric(d$q_gff_end))
    d$s_gff_start <- suppressWarnings(as.numeric(d$s_gff_start))
    d$s_gff_end   <- suppressWarnings(as.numeric(d$s_gff_end))

    if (!is.null(out_path)) {
      vmsg(sprintf("Writing: %s", out_path))
      utils::write.table(d, file = .out(out_path), sep = "\t", quote = FALSE, row.names = FALSE)
      .record_counts(rows = nrow(d))
      return(out_path)
    }
    d
  }

  # Annotation is always recomputed (seconds to minutes), and a written table is published with a
  # record of the dN/dS table, GFFs and patterns it came from.
  .annotate_to_file <- function(dnds_path, q_gff, s_gff, out_path, threads, identities = list()) {
    .publish_scope(
      dir = dirname(out_path), record_file = sub("\\.tsv$", "_record.json", out_path), step = "append_annotations",
      inputs = c(dnds = dnds_path, query_gff = q_gff, subject_gff = s_gff),
      settings = list(custom = if (is.null(custom)) NULL else as.character(custom)), identities = identities,
      legacy = basename(out_path),
      expr = .annotate_single(dnds_path, q_gff, s_gff, out_path, threads = threads)
    )
  }

  ## ---------- batch vs single ----------
  threads <- .resolve_threads(threads)
  if (threads < 1L || is.na(threads)) threads <- 1L

  if (!is.null(comparison_file)) {
    df <- .read_comparisons(comparison_file)
    df <- .drop_comparisons(df, .unique_pairs_skip(comparison_file, unique_pairs, "append_annotations"))
    vmsg(sprintf("Batch mode: %d comparison(s). Using threads=%d per comparison.", nrow(df), threads))
    out_paths <- character(0)
    for (i in seq_len(nrow(df))) {
      comp      <- df$comparison_name[i]
      comp_dir  <- file.path(output_dir, comp)
      dnds_path <- file.path(comp_dir, paste0(comp, "_dnds.tsv"))
      out_path  <- file.path(comp_dir, paste0(comp, "_dnds_annot.tsv"))

      # The dN/dS table must be the one calculate_dnds wrote, from genomes annotated by these GFFs.
      rec <- .check_record(dnds_path, file.path(comp_dir, paste0(comp, "_dnds_record.json")),
                           rerun = "extract_cds and calculate_dnds with this comparison file",
                           expect = c(query_gff = .md5(df$query_gff[i]), subject_gff = .md5(df$subject_gff[i])))
      vmsg(sprintf("[%s] reading GFFs & appending annotations...", comp))
      out <- .annotate_to_file(dnds_path, df$query_gff[i], df$subject_gff[i], out_path, threads = threads,
                               identities = rec$identities[intersect(c("query_fasta", "query_gff", "subject_fasta", "subject_gff"), names(rec$identities))])
      vmsg(sprintf("[%s] wrote %s", comp, out))
      out_paths <- c(out_paths, out)
    }
    message("All annotation appends complete.")
    return(invisible(out_paths))
  }

  if (is.null(dnds_file) || is.null(query_gff) || is.null(subject_gff)) {
    stop("Provide either comparison_file (batch) OR dnds_file + query_gff + subject_gff (single).")
  }
  if (is.null(output_file)) return(.annotate_single(dnds_file, query_gff, subject_gff, NULL, threads = threads))
  .annotate_to_file(dnds_file, query_gff, subject_gff, output_file, threads = threads)
}
