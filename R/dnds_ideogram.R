#' Genome-wide dN/dS ideograms (RIdeogram) for query/subject
#'
#' For each comparison, reads a dN/dS table (first existing among
#' \code{<comp>_dnds.tsv}, \code{<comp>_dnds_annot.tsv}, or \code{<comp>_merged.tsv}),
#' derives genomic coordinates for \code{query_id}/\code{subject_id} from the
#' provided GFFs (first attribute match per ID), writes a temporary
#' \code{<comp>/<comp>_ideogram_input.tsv} containing \code{q_gff_seqname},
#' \code{q_gff_start}, \code{s_gff_seqname}, \code{s_gff_start}, and then generates
#' chromosome ideograms per side with two heatmaps: inverted negative selection
#' (\code{dNdS < 1}) overlaid, and positive selection (\code{dNdS >= 1}) as the
#' label heatmap. Outputs are \code{<comp>_{query|subject}_ideogram.{svg,png}}.
#'
#' @param dnds_annot_file Path to a single prebuilt table that already contains
#'   \code{q_gff_seqname/q_gff_start} and/or \code{s_gff_seqname/s_gff_start}
#'   (single mode), such as a \code{<comp>_dnds_annot.tsv}. Most users should prefer
#'   batch mode via \code{comparison_file}.
#' @param comparison_file Whitespace-delimited file with columns:
#'   \code{comparison_name}, \code{query_fasta}, \code{query_gff},
#'   \code{subject_fasta}, \code{subject_gff}. (Header optional.) In batch mode,
#'   the function will look for the dN/dS table inside
#'   \code{file.path(output_dir, comparison_name)} using the first existing among
#'   \code{<comp>_dnds.tsv}, \code{<comp>_dnds_annot.tsv}, \code{<comp>_merged.tsv},
#'   build the intermediate by joining coordinates from the GFFs, and plot.
#' @param query_fasta Single mode: FASTA for the query side (required if \code{sides} includes "query").
#' @param subject_fasta Single mode: FASTA for the subject side (required if \code{sides} includes "subject").
#' @param output_dir Root directory containing per-comparison folders in batch
#'   mode. Default: current working directory.
#' @param sides Character vector among \code{c("query","subject")}. Default both.
#' @param window_size Integer window size (bp) for binning genes (default \code{300000}).
#' @param max_dnds Drop rows with \code{dNdS >= max_dnds} or \code{NA} (default \code{10}).
#' @param filter_expr Optional character with a logical expression evaluated in
#'   the augmented table (e.g. \code{"q_gff_seqname == s_gff_seqname"}). Rows failing are removed.
#'   (No chromosome mapping is performed; this is a raw filter.)
#' @param make_png Logical; if \code{TRUE} (default) also write a PNG via \code{convertSVG()}.
#' @param overwrite Kept for compatibility and ignored: outputs are always made afresh, because a reused file could come from other inputs or settings. Each unit of output is published with a record of what made it (\code{*_record.json}); see \code{docs/output-files.md}.
#' @param keep_intermediate Logical; keep the generated
#'   \code{<comp>_ideogram_input.tsv} (\code{<comp>_ideogram_dS_dN_input.tsv} with
#'   \code{dS_dN = TRUE}) (default \code{FALSE}).
#' @param chr_strip_leading_chr0 Logical; optionally strip leading "chr" and optional "0"
#'   (e.g., \code{chr01}->\code{1}). Case-insensitive by default. Default \code{FALSE}.
#' @param chr_strip_leading Character (regex) to strip from the start (e.g., \code{"Cf0"}).
#'   Default \code{NULL} (no stripping).
#' @param chr_strip_trailing Character (regex) to strip from the end (e.g., \code{"_random"}).
#'   Default \code{NULL} (no stripping).
#' @param chr_case_insensitive Logical; apply the above stripping case-insensitively
#'   (default \code{TRUE}).
#' @param restrict_gff_to_gene Logical; if \code{TRUE}, only use GFF rows with \code{type=="gene"}
#'   when indexing coordinates. Default \code{FALSE}.
#' @param verbose Logical; print progress.
#' @param dS_dN Logical; if \code{TRUE}, plot \code{dS} as the red heatmap and \code{dN}
#'   as the blue heatmap (per window). Output files will be named
#'   \code{<comp>_{query|subject}_ideogram_dS_dN.{svg,png}} so users can also generate
#'   the default dN/dS selection-pressure ideograms.
#' @param min_dS,max_dS Numeric thresholds applied to \code{dS} when \code{dS_dN=TRUE}.
#'   Rows outside the range are dropped before windowing. Defaults: \code{min_dS=0}, \code{max_dS=Inf}.
#' @param min_dN,max_dN Numeric thresholds applied to \code{dN} when \code{dS_dN=TRUE}.
#'   Rows outside the range are dropped before windowing. Defaults: \code{min_dN=0}, \code{max_dN=Inf}.
#' @param ... Additional arguments passed to \code{RIdeogram::ideogram()}, such
#'   as layout or color options. Arguments that would override core mappings
#'   (\code{karyotype}, \code{overlaid}, \code{label}) are ignored.
#'
#' @details
#' Coordinates are derived by parsing the GFF attribute column and matching common
#' keys (\code{ID}, \code{gene_id}, \code{Parent}, \code{Name}, \code{gene},
#' \code{locus_tag}, \code{geneID}); the first occurrence of an ID is used,
#' taking seqid (col 1) and start (col 4). Header lines beginning with \code{'#'}
#' are ignored. Chromosome labels are kept \emph{raw} by default; optional
#' normalization flags can be used to strip site-specific prefixes/suffixes.
#'
#' @param unique_pairs Logical. In batch mode, skip the comparisons that
#'   `calculate_dnds(unique_pairs = TRUE)` skips: a later row naming the same two
#'   genomes, in either order, with no McDonald-Kreitman inputs of its own. Pass the
#'   same value to every step of one analysis. Default `FALSE`, which uses every row.
#' @return Invisibly, a character vector of output file paths written.
#' @export
dnds_ideogram <- function(dnds_annot_file = NULL,
                          comparison_file  = NULL,
                          query_fasta      = NULL,
                          subject_fasta    = NULL,
                          output_dir       = getwd(),
                          sides            = c("query","subject"),
                          window_size      = 300000,
                          max_dnds         = 10,
                          filter_expr      = NULL,
                          make_png         = TRUE,
                          overwrite        = FALSE,
                          keep_intermediate= FALSE,
                          # dS_dN:
                          dS_dN            = FALSE,
                          min_dS           = 0,
                          max_dS           = Inf,
                          min_dN           = 0,
                          max_dN           = Inf,
                          # label normalization (opt-in; raw by default)
                          chr_strip_leading_chr0 = FALSE,
                          chr_strip_leading      = NULL,
                          chr_strip_trailing     = NULL,
                          chr_case_insensitive   = TRUE,
                          # GFF parsing
                          restrict_gff_to_gene   = FALSE,
                          verbose          = TRUE,
                          unique_pairs = FALSE,
                          ...) {

  sides <- match.arg(sides, choices = c("query","subject"), several.ok = TRUE)
  req_cli <- function(...) if (verbose) message("[dndsR::dnds_ideogram] ", sprintf(...))
  die <- function(...) stop(sprintf(...), call. = FALSE)

  ideogram_dots <- list(...)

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
    if (ncol(df2) < 5) stop("comparison_file must have 5 columns (or header) with: ", paste(req, collapse = ", "))
    names(df2)[1:5] <- req
    df2[, req, drop = FALSE]
  }

  # Chromosome lengths come from a fresh index: a .fai beside the genome may be stale.
  .karyotype_of <- function(fasta) {
    ix <- .fresh_fasta_index(fasta)
    on.exit(unlink(ix$dir, recursive = TRUE), add = TRUE)
    .read_karyotype(ix$fai)
  }

  .read_karyotype <- function(fai_path) {
    fai <- .read_names_table(fai_path, sep = "\t", header = FALSE,                             stringsAsFactors = FALSE, quote = "", comment.char = "")
    if (!nrow(fai)) stop("FAI appears empty: ", fai_path, call. = FALSE)
    data.frame(
      Chr   = as.character(fai[[1]]),
      Start = 0L,
      End   = as.integer(fai[[2]]),
      stringsAsFactors = FALSE
    )
  }

  .order_by_karyotype <- function(tbl, karyo, chr_col = "Chr") {
    if (!nrow(tbl)) return(tbl)
    lev <- karyo$Chr
    f <- factor(tbl[[chr_col]], levels = lev, ordered = TRUE)
    tbl <- tbl[order(f, tbl$Start), , drop = FALSE]
    tbl[[chr_col]] <- as.character(tbl[[chr_col]])
    tbl
  }

  .normalize_chr <- function(x,
                             strip_chr0 = FALSE,
                             strip_lead = NULL,
                             strip_trail= NULL,
                             ci = TRUE) {
    if (!length(x)) return(x)
    out <- as.character(x)
    if (strip_chr0) {
      rx <- if (ci) "(?i)^chr0?" else "^chr0?"
      out <- sub(rx, "", out, perl = TRUE)
    }
    if (!is.null(strip_lead) && nzchar(strip_lead)) {
      rx <- if (ci) paste0("(?i)^(", strip_lead, ")") else paste0("^(", strip_lead, ")")
      out <- sub(rx, "", out, perl = TRUE)
    }
    if (!is.null(strip_trail) && nzchar(strip_trail)) {
      rx <- if (ci) paste0("(?i)(", strip_trail, ")$") else paste0("(", strip_trail, ")$")
      out <- sub(rx, "", out, perl = TRUE)
    }
    out
  }

  .gff_index <- function(gff_path, restrict_gene = FALSE) {
    if (!file.exists(gff_path)) die("GFF not found: %s", gff_path)
    g <- try(.read_gff_features(gff_path), silent = TRUE)
    if (inherits(g, "try-error")) die("Could not read GFF: %s", gff_path)
    names(g) <- paste0("V", 1:9)
    attr_value <- function(key) {
      has <- grepl(paste0("(^|;)", key, "="), g$V9)
      value <- rep(NA_character_, nrow(g))
      value[has] <- sub(paste0("^(?:[^;]*;)*?", key, "=([^;]*).*$"), "\\1", g$V9[has], perl = TRUE)
      value
    }
    lookup <- .gff_lookup(attr_value("ID"), attr_value("Parent"), as.character(g$V3))
    # The features that ambiguous or separated names mean, from the whole file.
    node <- .gff_node(attr_value("ID"), lookup$separate)
    # Every line of the feature a separated name means; none if two features fit it.
    chosen <- lapply(lookup$resolve, function(id) if (is.na(id)) NULL else g[which(node == id), , drop = FALSE])
    genes_only <- restrict_gene && any(g$V3 == "gene", na.rm = TRUE)
    if (restrict_gene && "V3" %in% names(g) && any(g$V3 == "gene", na.rm = TRUE)) {
      g <- g[g$V3 == "gene", , drop = FALSE]
    }
    attrs <- g$V9
    seqid <- g$V1
    start <- suppressWarnings(as.integer(g$V4))
    split_attrs <- strsplit(attrs, ";", fixed = TRUE)
    grab_val <- function(parts, key) {
      kv <- parts[startsWith(parts, paste0(key, "="))]
      if (!length(kv)) return(NA_character_)
      sub(paste0("^", key, "="), "", kv[1])
    }
    keys <- c("ID","gene_id","Parent","Name","gene","locus_tag","geneID")
    collect_first <- function(parts) {
      for (k in keys) {
        v <- grab_val(parts, k)
        if (!is.na(v) && nzchar(v)) return(v)
      }
      NA_character_
    }
    ids <- .gff_node(vapply(split_attrs, collect_first, character(1)), lookup$separate)
    keep <- !is.na(ids) & nzchar(ids)
    has_id <- vapply(split_attrs, function(x) !is.na(grab_val(x, "ID")), logical(1))
    df <- data.frame(id = ids[keep], chr = seqid[keep], start = start[keep], own = has_id[keep], stringsAsFactors = FALSE)
    for (name in names(lookup$resolve)) {
      lines <- chosen[[name]]
      if (genes_only && !is.null(lines)) lines <- lines[lines$V3 == "gene", , drop = FALSE]
      df <- df[df$id != name, , drop = FALSE]
      if (!is.null(lines) && nrow(lines)) {
        df <- rbind(df, data.frame(id = name, chr = lines$V1, start = suppressWarnings(as.integer(lines$V4)), own = TRUE))
      }
    }
    # A name's position comes from all its features that have their own ID (else from those named by another
    # attribute): the smallest start, as in annotation, and no sequence if they lie on several. Never from
    # whichever line happens to come first.
    df <- df[df$own | !df$id %in% df$id[df$own], , drop = FALSE]
    lowest <- vapply(split(df$start, df$id), function(x) if (all(is.na(x))) NA_integer_ else min(x, na.rm = TRUE), integer(1))
    several <- vapply(split(df$chr, df$id), function(x) length(unique(x)) > 1L, logical(1))
    df <- df[!duplicated(df$id), c("id", "chr", "start"), drop = FALSE]
    df$start <- unname(lowest[df$id])
    df$chr[several[df$id]] <- NA
    rownames(df) <- df$id
    attr(df, "ambiguous") <- names(lookup$resolve)[is.na(lookup$resolve)]
    df
  }

  .augment_with_coords <- function(d, id_map, id_col, out_prefix) {
    miss <- setdiff(id_col, names(d))
    if (length(miss)) die("Input missing required column(s): %s", paste(miss, collapse = ", "))
    ids <- d[[id_col]]
    .warn_ambiguous(intersect(ids, attr(id_map, "ambiguous")), paste("the", if (out_prefix == "q") "query" else "subject", "GFF"))
    # Exact matching: rownames lookup would let g10 partially match g101.
    m   <- id_map[match(ids, rownames(id_map)), , drop = FALSE]
    d[[paste0(out_prefix, "_gff_seqname")]] <- m$chr
    d[[paste0(out_prefix, "_gff_start")]]   <- m$start
    d
  }

  .find_dnds_table <- function(comp_dir, comp) {
    candidates <- file.path(comp_dir, c(
      sprintf("%s_dnds.tsv", comp),
      sprintf("%s_dnds_annot.tsv", comp),
      sprintf("%s_merged.tsv", comp)
    ))
    ex <- file.exists(candidates)
    if (!any(ex)) return(NA_character_)
    candidates[which(ex)[1]]
  }

  crop_svg_by_bottom_margin <- function(svg, cut_px) {
    root <- xml2::xml_root(svg)

    vb <- xml2::xml_attr(root, "viewBox")
    if (is.na(vb) || !nzchar(vb)) {
      w <- suppressWarnings(as.numeric(sub("px$", "", xml2::xml_attr(root, "width"))))
      h <- suppressWarnings(as.numeric(sub("px$", "", xml2::xml_attr(root, "height"))))
      if (!is.finite(w) || !is.finite(h)) { w <- 1200; h <- 800 }
      xml2::xml_attr(root, "viewBox") <- sprintf("0 0 %g %g", w, h)
      vb <- xml2::xml_attr(root, "viewBox")
    }

    nums <- as.numeric(strsplit(vb, "[ ,]+")[[1]])
    minX <- nums[1]; minY <- nums[2]; vw <- nums[3]; vh <- nums[4]

    new_vh <- max(10, vh - cut_px)

    xml2::xml_attr(root, "viewBox") <- sprintf("%g %g %g %g", minX, minY, vw, new_vh)

    old_h <- suppressWarnings(as.numeric(sub("px$", "", xml2::xml_attr(root, "height"))))
    if (is.finite(old_h) && vh > 0) {
      xml2::xml_attr(root, "height") <- paste0(old_h * (new_vh / vh), "px")
    }

    bg <- xml2::xml_find_first(root, ".//rect[@id='svg-bg-rect']")
    if (!inherits(bg, "xml_missing")) {
      xml2::xml_set_attr(bg, "x", as.character(minX))
      xml2::xml_set_attr(bg, "y", as.character(minY))
      xml2::xml_set_attr(bg, "width",  as.character(vw))
      xml2::xml_set_attr(bg, "height", as.character(new_vh))
    }

    svg
  }

  .one_side <- function(merged_path, side, fasta, window_size, max_dnds, filter_expr,
                        make_png, overwrite,
                        chr_strip_leading_chr0, chr_strip_leading, chr_strip_trailing, chr_case_insensitive,
                        ideogram_args = NULL,
                        dS_dN = FALSE,
                        min_dS = 0, max_dS = Inf,
                        min_dN = 0, max_dN = Inf) {

    if (!requireNamespace("RIdeogram", quietly = TRUE)) die("Please install RIdeogram: install.packages('RIdeogram')")
    if (!requireNamespace("xml2", quietly = TRUE))      die("Please install xml2: install.packages('xml2')")

    side <- match.arg(side, c("query","subject"))
    short <- substr(side, 1, 1) # 'q' or 's'
    comp_dir  <- dirname(.resolved_path(merged_path))
    comp_base <- sub("\\.(tsv|txt)$", "", basename(merged_path))

    # NEW: mode-specific output names so users can keep both
    suffix <- if (isTRUE(dS_dN)) "ideogram_dS_dN" else "ideogram"
    out_svg <- file.path(comp_dir, sprintf("%s_%s_%s.svg", comp_base, side, suffix))
    out_png <- file.path(comp_dir, sprintf("%s_%s_%s.png", comp_base, side, suffix))

    # Always rendered afresh; outputs are published with a record by the caller's scope.
    req_cli("Loading: %s", merged_path)
    d <- .read_id_table(.staged_or_final(merged_path), sep = "\t", header = TRUE, stringsAsFactors = FALSE, quote = "", comment.char = "")

    # required cols
    need0 <- c("query_id","subject_id")
    miss0 <- setdiff(need0, names(d))
    if (length(miss0)) die("Table missing columns: %s", paste(miss0, collapse = ", "))

    # Mode-specific required numeric columns
    if (isTRUE(dS_dN)) {
      need_num <- c("dN","dS")
    } else {
      need_num <- c("dNdS")
    }
    missn <- setdiff(need_num, names(d))
    if (length(missn)) die("Table missing columns: %s", paste(missn, collapse = ", "))

    # Filtering
    if (isTRUE(dS_dN)) {
      keep <- is.finite(d$dN) & is.finite(d$dS) &
              d$dS >= min_dS & d$dS <= max_dS &
              d$dN >= min_dN & d$dN <= max_dN
      d <- d[keep, , drop = FALSE]
    } else {
      keep <- !is.na(d$dNdS) & d$dNdS < max_dnds
      d <- d[keep, , drop = FALSE]
    }
    if (!nrow(d)) { req_cli("No rows after filtering -> skip"); return(character(0)) }

    need <- c(sprintf("%s_gff_seqname", short), sprintf("%s_gff_start", short))
    if (!all(need %in% names(d))) die("Internal error: expected coord columns %s in intermediate.", paste(need, collapse = ", "))

    if (!is.null(filter_expr) && nzchar(filter_expr)) {
      ok <- try(eval(parse(text = filter_expr), envir = d, enclos = parent.frame()), silent = TRUE)
      if (inherits(ok, "try-error")) die("Bad filter_expr: %s", filter_expr)
      ok[is.na(ok)] <- FALSE
      d <- d[ok, , drop = FALSE]
    }
    if (!nrow(d)) { req_cli("No rows after filter_expr -> skip"); return(character(0)) }

    chr_col   <- sprintf("%s_gff_seqname", short)
    start_col <- sprintf("%s_gff_start", short)

    # ---- windowing ----
    if (isTRUE(dS_dN)) {
      d$ln_dS <- log(d$dS + 1)
      d$ln_dN <- log(d$dN + 1)

      win <- stats::aggregate(
        list(total_ln_dS = d$ln_dS,
             total_ln_dN = d$ln_dN,
             n_genes     = rep(1L, nrow(d))),
        by = list(Chr = d[[chr_col]],
                  Start = (d[[start_col]] %/% window_size) * window_size),
        FUN = function(x) sum(x, na.rm = TRUE)
      )

      win$End <- win$Start + window_size
      win$avg_ln_dS <- ifelse(win$n_genes == 0, NA_real_, win$total_ln_dS / pmax(win$n_genes, 1))
      win$avg_ln_dN <- ifelse(win$n_genes == 0, NA_real_, win$total_ln_dN / pmax(win$n_genes, 1))

    } else {
      win <- .ideogram_windows(d$dNdS, d[[chr_col]], d[[start_col]], window_size)
    }

    if (!nrow(win)) { req_cli("No windows formed -> skip"); return(character(0)) }

    # Karyotype (RAW names), then optional normalization
    karyotype <- .karyotype_of(fasta)

    karyotype$Chr <- .normalize_chr(
      karyotype$Chr,
      strip_chr0 = chr_strip_leading_chr0,
      strip_lead = chr_strip_leading,
      strip_trail= chr_strip_trailing,
      ci = chr_case_insensitive
    )
    win$Chr <- .normalize_chr(
      win$Chr,
      strip_chr0 = chr_strip_leading_chr0,
      strip_lead = chr_strip_leading,
      strip_trail= chr_strip_trailing,
      ci = chr_case_insensitive
    )

    win <- win[win$Chr %in% karyotype$Chr, , drop = FALSE]
    if (!nrow(win)) { req_cli("No windows remain after matching chromosomes to FASTA -> skip"); return(character(0)) }

    chr_len <- stats::setNames(karyotype$End, karyotype$Chr)
    win$End <- pmin(win$End, chr_len[win$Chr])
    win$Start[is.na(win$Start)] <- 0L
    win$End[is.na(win$End)]     <- win$Start[is.na(win$End)]
    win <- win[is.finite(win$Start) & is.finite(win$End) & win$End > win$Start, , drop = FALSE]
    if (!nrow(win)) { req_cli("All windows invalid after clamping -> skip"); return(character(0)) }

    # RIdeogram writes chromosome.svg in the working directory: use a private one, so that
    # comparisons rendered at the same time cannot overwrite each other's images.
    work <- tempfile("dndsr_ideogram_")
    dir.create(work)
    old_wd <- setwd(work)
    on.exit({ setwd(old_wd); unlink(work, recursive = TRUE) }, add = TRUE)

    # ---- heatmaps ----
    if (isTRUE(dS_dN)) {
      ds <- subset(win, is.finite(avg_ln_dS), select = c("Chr","Start","End","avg_ln_dS"))
      dn <- subset(win, is.finite(avg_ln_dN), select = c("Chr","Start","End","avg_ln_dN"))
      if (!nrow(ds) && !nrow(dn)) { req_cli("No heatmap data -> skip"); return(character(0)) }

      if (nrow(ds)) { ds <- .order_by_karyotype(ds, karyotype, "Chr"); names(ds)[4] <- "Value" }
      if (nrow(dn)) { dn <- .order_by_karyotype(dn, karyotype, "Chr"); names(dn)[4] <- "Value" }
      karyotype <- .order_by_karyotype(karyotype, karyotype, "Chr")

      req_cli(sprintf("Rendering ideogram (%s) [dS red / dN blue]", side))

      if (is.null(ideogram_args)) ideogram_args <- list()
      protected <- c("karyotype","overlaid","label")
      bad <- intersect(names(ideogram_args), protected)
      if (length(bad)) {
        warning("[dndsR::dnds_ideogram] Ignoring arguments in ... that conflict with core RIdeogram params: ",
                paste(bad, collapse = ", "))
        ideogram_args[bad] <- NULL
      }

      base_args <- list(
        karyotype  = karyotype,
        overlaid   = if (nrow(ds)) ds else NULL,  # red
        label      = if (nrow(dn)) dn else NULL,  # blue
        label_type = "heatmap",
        colorset1  = c("#FFFFCC", "#e34a33"),     # dS: yellow->red
        colorset2  = c("#FFFFCC", "#2c7fb8"),     # dN: yellow->blue
        Ly = 3
      )

      do.call(RIdeogram::ideogram, c(base_args, ideogram_args))

    } else {
      neg <- subset(win, is.finite(avg_ln_neg_dNdS), select = c("Chr","Start","End","avg_ln_neg_dNdS"))
      pos <- subset(win, is.finite(avg_ln_pos_dNdS), select = c("Chr","Start","End","avg_ln_pos_dNdS"))
      if (!nrow(neg) && !nrow(pos)) { req_cli("No heatmap data -> skip"); return(character(0)) }

      if (nrow(neg)) { neg <- .order_by_karyotype(neg, karyotype, "Chr"); names(neg)[4] <- "Value"; neg$Value <- -1 * neg$Value }
      if (nrow(pos)) { pos <- .order_by_karyotype(pos, karyotype, "Chr"); names(pos)[4] <- "Value" }
      karyotype <- .order_by_karyotype(karyotype, karyotype, "Chr")

      req_cli(sprintf("Rendering ideogram (%s)", side))

      if (is.null(ideogram_args)) ideogram_args <- list()
      protected <- c("karyotype","overlaid","label")
      bad <- intersect(names(ideogram_args), protected)
      if (length(bad)) {
        warning("[dndsR::dnds_ideogram] Ignoring arguments in ... that conflict with core RIdeogram params: ",
                paste(bad, collapse = ", "))
        ideogram_args[bad] <- NULL
      }

      base_args <- list(
        karyotype  = karyotype,
        overlaid   = if (nrow(neg)) neg else NULL,
        label      = if (nrow(pos)) pos else NULL,
        label_type = "heatmap",
        colorset1  = c("#FFFFCC", "#e34a33"),  # inverted negative: yellow->red
        colorset2  = c("#FFFFCC", "#2c7fb8"),  # positive: yellow->blue
        Ly = 3
      )

      do.call(RIdeogram::ideogram, c(base_args, ideogram_args))
    }

    if (file.exists("Rplots.pdf")) suppressWarnings(file.remove("Rplots.pdf"))
    if (!file.exists("chromosome.svg")) die("RIdeogram did not write chromosome.svg")

    svg <- xml2::read_xml("chromosome.svg")
    tn  <- xml2::xml_find_all(svg, ".//text")
    xml2::xml_attr(tn, "font-size")   <- "14"
    xml2::xml_attr(tn, "font-weight") <- "bold"

    txt <- xml2::xml_text(tn)

    # --- legend relabeling ---
    low  <- which(txt == "Low")
    high <- which(txt == "High")

    if (isTRUE(dS_dN)) {
      # keep it simple: just rename the two legends
      if (length(low))  xml2::xml_text(tn[low]) <- "Low"
      if (length(high) >= 2) {
        xml2::xml_text(tn[high[1]]) <- "dS"
        xml2::xml_text(tn[high[2]]) <- "dN"
        parent <- xml2::xml_parent(tn[high[1]])
        hdr <- xml2::xml_add_child(parent, "text", "Divergence")
        xml2::xml_set_attr(hdr, "x", "600"); xml2::xml_set_attr(hdr, "y", "0")
        xml2::xml_set_attr(hdr, "font-size", "14"); xml2::xml_set_attr(hdr, "font-weight", "bold")
        xml2::xml_set_attr(hdr, "font-family", "Liberation Sans, Arial, sans-serif"); xml2::xml_set_attr(hdr, "text-anchor", "middle")
      }
    } else {
      if (length(low))  xml2::xml_text(tn[low]) <- "Neut"
      if (length(high) >= 2) {
        xml2::xml_text(tn[high[1]]) <- "Neg"
        xml2::xml_text(tn[high[2]]) <- "Pos"
        parent <- xml2::xml_parent(tn[high[1]])
        hdr <- xml2::xml_add_child(parent, "text", "Selection Pressure")
        xml2::xml_set_attr(hdr, "x", "600"); xml2::xml_set_attr(hdr, "y", "0")
        xml2::xml_set_attr(hdr, "font-size", "14"); xml2::xml_set_attr(hdr, "font-weight", "bold")
        xml2::xml_set_attr(hdr, "font-family", "Liberation Sans, Arial, sans-serif"); xml2::xml_set_attr(hdr, "text-anchor", "middle")
      }
    }

    # center chromosome labels (unchanged from your code)
    chr_names <- karyotype$Chr
    lab_nodes <- tn[xml2::xml_text(tn) %in% chr_names]
    if (length(lab_nodes)) {

      char_width_em <- 0.56

      for (i in seq_along(lab_nodes)) {
        node <- lab_nodes[i]
        txt0 <- xml2::xml_text(node)
        nchar_txt <- nchar(txt0)

        fs <- suppressWarnings(as.numeric(xml2::xml_attr(node, "font-size")))
        if (is.na(fs)) fs <- 14
        old_anchor <- xml2::xml_attr(node, "text-anchor")
        if (is.na(old_anchor) || !nzchar(old_anchor)) old_anchor <- "start"

        xml2::xml_attr(node, "text-anchor") <- "middle"
        xml2::xml_attr(node, "dx") <- NULL

        half_px <- 0.5 * nchar_txt * fs * char_width_em
        dx <- switch(tolower(old_anchor),
                     "start"  =  +half_px,
                     "end"    =  -half_px,
                     "middle" =  0,
                     +half_px)
        dx <- dx - 4

        old_tr <- xml2::xml_attr(node, "transform")
        new_tr <- if (!is.na(old_tr) && nzchar(old_tr)) {
          sprintf("translate(%g,0) %s", dx, old_tr)
        } else {
          sprintf("translate(%g,0)", dx)
        }
        xml2::xml_attr(node, "transform") <- new_tr
      }
    }

    # padding + background + crop (unchanged)
    y_pad <- 80
    root <- xml2::xml_root(svg)

    vb <- xml2::xml_attr(root, "viewBox")
    if (is.na(vb) || !nzchar(vb)) {
      w <- suppressWarnings(as.numeric(sub("px$", "", xml2::xml_attr(root, "width"))))
      h <- suppressWarnings(as.numeric(sub("px$", "", xml2::xml_attr(root, "height"))))
      if (is.na(w) || is.na(h)) { w <- 1200; h <- 800 }
      xml2::xml_attr(root, "viewBox") <- sprintf("0 0 %g %g", w, h)
      vb <- xml2::xml_attr(root, "viewBox")
    }

    nums <- as.numeric(strsplit(vb, "[ ,]+")[[1]])
    if (length(nums) == 4) {
      nums[2] <- nums[2] - y_pad
      nums[4] <- nums[4] + y_pad
      xml2::xml_attr(root, "viewBox") <- paste(nums, collapse = " ")
    }

    old_h <- suppressWarnings(as.numeric(sub("px$", "", xml2::xml_attr(root, "height"))))
    if (!is.na(old_h)) xml2::xml_attr(root, "height") <- paste0(old_h + y_pad, "px")

    root <- xml2::xml_root(svg)
    vb <- xml2::xml_attr(root, "viewBox")
    nums <- as.numeric(strsplit(vb, "[ ,]+")[[1]])
    stopifnot(length(nums) == 4)
    minX <- nums[1]; minY <- nums[2]; vw <- nums[3]; vh <- nums[4]

    xml2::xml_find_all(root, ".//rect[@id='svg-bg-rect']") |> xml2::xml_remove()
    first_draw <- xml2::xml_find_first(root, "./*[not(self::defs)][1]")

    bg_markup <- sprintf(
      "<rect id='svg-bg-rect' x='%g' y='%g' width='%g' height='%g' fill='#ffffff' fill-opacity='1' stroke='none' pointer-events='none'/>",
      minX, minY, vw, vh
    )
    bg_node <- xml2::read_xml(bg_markup)

    if (!inherits(first_draw, "xml_missing")) {
      xml2::xml_add_sibling(first_draw, bg_node, .where = "before")
    } else {
      xml2::xml_add_child(root, bg_node)
    }

    svg <- crop_svg_by_bottom_margin(svg, cut_px = 350)

    xml2::write_xml(svg, "chromosome.svg")
    staged_svg <- .out(out_svg)
    file.copy("chromosome.svg", staged_svg, overwrite = TRUE)

    if (make_png) {
      RIdeogram::convertSVG("chromosome.svg", device = "png")
      if (file.exists("chromosome.png")) file.copy("chromosome.png", .out(out_png), overwrite = TRUE)
    }
    .record_counts(windows = nrow(win))

    if (verbose) message("[dndsR::dnds_ideogram] Wrote: ", out_svg, if (make_png) paste0(" and ", out_png) else "")
    out_svg
  }

  outs <- character(0)
  ideogram_settings <- list(window_size = window_size, max_dnds = max_dnds,
                            filter_expr = if (is.null(filter_expr)) NULL else paste(deparse(filter_expr), collapse = " "),
                            sides = sides, make_png = isTRUE(make_png), keep_intermediate = isTRUE(keep_intermediate),
                            restrict_gff_to_gene = restrict_gff_to_gene, chr_strip_leading_chr0 = chr_strip_leading_chr0,
                            chr_strip_leading = chr_strip_leading, chr_strip_trailing = chr_strip_trailing,
                            chr_case_insensitive = chr_case_insensitive, dS_dN = isTRUE(dS_dN), min_dS = min_dS, max_dS = max_dS,
                            min_dN = min_dN, max_dN = max_dN,
                            ideogram_args = if (length(ideogram_dots)) paste(deparse(ideogram_dots), collapse = " ") else NULL)

  if (!is.null(comparison_file)) {
    df <- .read_comparisons(comparison_file)
    df <- .drop_comparisons(df, .unique_pairs_skip(comparison_file, unique_pairs, "dnds_ideogram"))
    for (i in seq_len(nrow(df))) {
      comp <- df$comparison_name[i]
      comp_dir <- file.path(output_dir, comp)
      if (!dir.exists(comp_dir)) { if (verbose) message("Missing comparison dir: ", comp_dir); next }

      dnds_path <- .find_dnds_table(comp_dir, comp)
      if (is.na(dnds_path)) { if (verbose) message("Missing dN/dS table for ", comp); next }

      mode_name <- if (isTRUE(dS_dN)) "ideogram_dS_dN" else "ideogram"
      inter_path <- file.path(comp_dir, paste0(comp, if (isTRUE(dS_dN)) "_ideogram_dS_dN_input.tsv" else "_ideogram_input.tsv"))
      # The table must be the one dndsR wrote for this comparison's genomes and annotations.
      .check_record(dnds_path, .record_of_table(dnds_path, comp_dir, comp), rerun = "the earlier steps with this comparison file",
                    expect = .genome_expect(df, i))
      comp_base <- sub("\\.(tsv|txt)$", "", basename(inter_path))
      legacy <- c(basename(inter_path), sprintf("%s_%s_%s.%s", comp_base, rep(c("query", "subject"), each = 2), mode_name, c("svg", "png")))
      outs <- c(outs, .publish_scope(
        dir = comp_dir, record_file = file.path(comp_dir, paste0(comp, "_", mode_name, "_record.json")), step = "dnds_ideogram",
        inputs = .existing(c(table = dnds_path, query_gff = df$query_gff[i], subject_gff = df$subject_gff[i],
                             query_fasta = df$query_fasta[i], subject_fasta = df$subject_fasta[i])),
        settings = ideogram_settings, legacy = legacy, identify = .is_dndsr_ideogram_svg,
        expr = {
          req_cli("Indexing GFFs for %s", comp)
          q_map <- .gff_index(df$query_gff[i], restrict_gene = restrict_gff_to_gene)
          s_map <- .gff_index(df$subject_gff[i], restrict_gene = restrict_gff_to_gene)

          req_cli("Joining coords \u2192 intermediate: %s", basename(inter_path))
          D <- .read_id_table(dnds_path, sep = "\t", header = TRUE, stringsAsFactors = FALSE, quote = "", comment.char = "")

          # In either mode we need coords; numeric cols checked later in .one_side
          need0 <- c("query_id","subject_id")
          miss0 <- setdiff(need0, names(D))
          if (length(miss0)) die("[%s] table missing columns: %s", comp, paste(miss0, collapse = ", "))

          D <- .augment_with_coords(D, q_map, "query_id",   "q")
          D <- .augment_with_coords(D, s_map, "subject_id", "s")

          D$q_gff_seqname <- .normalize_chr(D$q_gff_seqname,
                                            strip_chr0 = chr_strip_leading_chr0,
                                            strip_lead = chr_strip_leading,
                                            strip_trail= chr_strip_trailing,
                                            ci = chr_case_insensitive)
          D$s_gff_seqname <- .normalize_chr(D$s_gff_seqname,
                                            strip_chr0 = chr_strip_leading_chr0,
                                            strip_lead = chr_strip_leading,
                                            strip_trail= chr_strip_trailing,
                                            ci = chr_case_insensitive)

          utils::write.table(D, .out(inter_path), sep = "\t", row.names = FALSE, quote = FALSE)

          made <- character(0)
          for (sd in sides) {
            fasta <- if (sd == "query") df$query_fasta[i] else df$subject_fasta[i]
            if (!file.exists(fasta)) { if (verbose) message("Missing FASTA (", sd, "): ", fasta); next }
            made <- c(made, .one_side(
              inter_path, sd, fasta,
              window_size, max_dnds, filter_expr,
              make_png, overwrite,
              chr_strip_leading_chr0, chr_strip_leading, chr_strip_trailing, chr_case_insensitive,
              ideogram_args = ideogram_dots,
              dS_dN = dS_dN,
              min_dS = min_dS, max_dS = max_dS,
              min_dN = min_dN, max_dN = max_dN
            ))
          }
          if (!keep_intermediate) .drop_output(inter_path)
          made
        }
      ))
    }
    if (verbose) message("All ideograms complete.")
    return(invisible(stats::na.omit(outs)))
  }

  if (is.null(dnds_annot_file)) die("Provide either comparison_file (batch) OR dnds_annot_file (single).")
  if (!file.exists(dnds_annot_file)) die("dnds_annot_file not found: %s", dnds_annot_file)

  single_dir <- dirname(.resolved_path(dnds_annot_file))
  single_base <- sub("\\.(tsv|txt)$", "", basename(dnds_annot_file))
  mode_name <- if (isTRUE(dS_dN)) "ideogram_dS_dN" else "ideogram"
  outs <- .publish_scope(
    dir = single_dir, record_file = file.path(single_dir, paste0(single_base, "_", mode_name, "_record.json")), step = "dnds_ideogram",
    inputs = .existing(c(table = dnds_annot_file, query_fasta = if (is.null(query_fasta)) NA_character_ else query_fasta,
                         subject_fasta = if (is.null(subject_fasta)) NA_character_ else subject_fasta)),
    settings = ideogram_settings, identify = .is_dndsr_ideogram_svg,
    legacy = sprintf("%s_%s_%s.%s", single_base, rep(c("query", "subject"), each = 2), mode_name, c("svg", "png")),
    expr = {
      made <- character(0)
      for (sd in sides) {
        if (sd == "query") {
          if (is.null(query_fasta) || !file.exists(query_fasta)) {
            die("Single mode: sides includes 'query' but query_fasta is missing or not found.")
          }
          made <- c(made, .one_side(
            merged_path = dnds_annot_file,
            side = "query",
            fasta = query_fasta,
            window_size = window_size,
            max_dnds = max_dnds,
            filter_expr = filter_expr,
            make_png = make_png,
            overwrite = overwrite,
            chr_strip_leading_chr0 = chr_strip_leading_chr0,
            chr_strip_leading = chr_strip_leading,
            chr_strip_trailing = chr_strip_trailing,
            chr_case_insensitive = chr_case_insensitive,
            ideogram_args = ideogram_dots,
            dS_dN = dS_dN,
            min_dS = min_dS, max_dS = max_dS,
            min_dN = min_dN, max_dN = max_dN
          ))
        } else if (sd == "subject") {
          if (is.null(subject_fasta) || !file.exists(subject_fasta)) {
            die("Single mode: sides includes 'subject' but subject_fasta is missing or not found.")
          }
          made <- c(made, .one_side(
            merged_path = dnds_annot_file,
            side = "subject",
            fasta = subject_fasta,
            window_size = window_size,
            max_dnds = max_dnds,
            filter_expr = filter_expr,
            make_png = make_png,
            overwrite = overwrite,
            chr_strip_leading_chr0 = chr_strip_leading_chr0,
            chr_strip_leading = chr_strip_leading,
            chr_strip_trailing = chr_strip_trailing,
            chr_case_insensitive = chr_case_insensitive,
            ideogram_args = ideogram_dots,
            dS_dN = dS_dN,
            min_dS = min_dS, max_dS = max_dS,
            min_dN = min_dN, max_dN = max_dN
          ))
        }
      }
      made
    }
  )

  if (verbose) message("Single-mode ideogram(s) complete.")
  return(invisible(stats::na.omit(outs)))
}

#' Summarize dN/dS in genome windows for an ideogram
#'
#' Each gene belongs to the window containing its start. Values are `log(dN/dS + 1)`
#' averaged across genes: all genes, those below 1 (`neg`), and those above 1 (`pos`).
#' A gene with dN/dS exactly 1 counts only in the overall average.
#'
#' @param dnds dN/dS for each gene.
#' @param chr Sequence name for each gene.
#' @param start Start coordinate for each gene.
#' @param window_size Window size in bases.
#' @return Data frame with one row per occupied window.
#' @keywords internal
.ideogram_windows <- function(dnds, chr, start, window_size) {
  ln <- log(dnds + 1)
  win <- stats::aggregate(
    list(total_raw_dNdS    = dnds,
         total_ln_dNdS     = ln,
         total_ln_neg_dNdS = ifelse(dnds >= 1, NA_real_, ln),
         total_ln_pos_dNdS = ifelse(dnds <= 1, NA_real_, ln),
         n_genes           = rep(1L, length(dnds)),
         neg_genes         = as.integer(dnds < 1),
         pos_genes         = as.integer(dnds > 1)),
    by = list(Chr = chr, Start = (start %/% window_size) * window_size),
    FUN = function(x) sum(x, na.rm = TRUE)
  )
  win$End <- win$Start + window_size
  win$avg_ln_dNdS     <- ifelse(win$n_genes   == 0, NA_real_, win$total_ln_dNdS     / pmax(win$n_genes, 1))
  win$avg_ln_neg_dNdS <- ifelse(win$neg_genes == 0, NA_real_, win$total_ln_neg_dNdS / pmax(win$neg_genes, 1))
  win$avg_ln_pos_dNdS <- ifelse(win$pos_genes == 0, NA_real_, win$total_ln_pos_dNdS / pmax(win$pos_genes, 1))
  win
}

#' Whether a file is an ideogram SVG made by dndsR (positive identification of an output made
#' before records existed: dndsR adds a background rectangle with this id)
#' @keywords internal
.is_dndsr_ideogram_svg <- function(path) {
  grepl("\\.svg$", path) && file.exists(path) &&
    any(grepl("id=[\"']svg-bg-rect[\"']", readLines(path, warn = FALSE)))
}
