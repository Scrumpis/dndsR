#' Choose one representative transcript per gene
#'
#' Prefers a transcript with a valid CDS, then the longest CDS, then the first transcript
#' name, so the choice does not depend on input order.
#'
#' @param tx Transcript names.
#' @param gene Gene identifier for each transcript.
#' @param length_nt CDS length in nucleotides for each transcript.
#' @param valid Whether each transcript's CDS is usable: length divisible by 3 and no
#'   in-frame stop.
#' @return Data frame with one row per gene: `gene`, `tx`, `length_nt`, `n_isoforms`,
#'   ordered by gene.
#' @keywords internal
.select_longest_isoform <- function(tx, gene, length_nt, valid = length_nt %% 3L == 0L) {
  stopifnot(length(tx) == length(gene), length(tx) == length(length_nt), !anyNA(gene))
  ord <- order(gene, !valid, -length_nt, tx)
  first <- ord[!duplicated(gene[ord])]
  data.frame(
    gene = gene[first],
    tx = tx[first],
    length_nt = length_nt[first],
    n_isoforms = as.integer(table(gene)[gene[first]]),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

#' Check coding sequences for frame and in-frame stop problems
#'
#' A terminal stop codon is allowed. Lengths that are not a multiple of 3 are reported
#' without looking for stops, because their reading frame is not defined.
#'
#' @param cds A `Biostrings::DNAStringSet` of CDS.
#' @param genetic_code NCBI genetic code identifier.
#' @return Data frame with `multiple_of_3` and `internal_stop` for each sequence.
#' @keywords internal
.cds_quality <- function(cds, genetic_code = 1L) {
  lens <- Biostrings::width(cds)
  in_frame <- lens %% 3L == 0L
  internal <- rep(NA, length(cds))
  if (any(in_frame)) {
    aa <- as.character(Biostrings::translate(
      cds[in_frame],
      genetic.code = Biostrings::getGeneticCode(as.character(genetic_code)),
      if.fuzzy.codon = "X"
    ))
    internal[in_frame] <- grepl("*", sub("\\*$", "", aa), fixed = TRUE)
  }
  data.frame(multiple_of_3 = in_frame, internal_stop = internal, row.names = NULL)
}

#' Identify the file contents and software behind a dN/dS result
#'
#' Hashes identify inputs because file dates are unreliable on purged filesystems.
#'
#' @param query_file,subject_file Paths to the sequence inputs.
#' @param args Named list of options given to `orthologr::dNdS()`.
#' @return A list suitable for writing as JSON.
#' @keywords internal
.dnds_provenance <- function(query_file, subject_file, args) {
  version_of <- function(pkg) {
    if (requireNamespace(pkg, quietly = TRUE)) as.character(utils::packageVersion(pkg)) else NA_character_
  }
  diamond <- tryCatch(
    system2("diamond", "version", stdout = TRUE, stderr = FALSE),
    error = function(e) NA_character_,
    warning = function(w) NA_character_
  )
  keep <- setdiff(names(args), c("query_file", "subject_file", "comp_cores", "quiet", "print_citation", "clean_folders"))
  list(
    dndsR = version_of("dndsR"),
    orthologr = version_of("orthologr"),
    biostrings = version_of("Biostrings"),
    r = paste(R.version$major, R.version$minor, sep = "."),
    diamond = if (length(diamond)) diamond[1] else NA_character_,
    query_md5 = unname(tools::md5sum(query_file)),
    subject_md5 = unname(tools::md5sum(subject_file)),
    parameters = args[keep]
  )
}

#' Explain why an existing dN/dS result might not match its current inputs
#'
#' @param prov_path Path to a provenance JSON file.
#' @param query_file,subject_file Current sequence inputs.
#' @return `NULL` if the recorded hashes match, otherwise a one-line reason.
#' @keywords internal
.provenance_mismatch <- function(prov_path, query_file, subject_file) {
  if (!file.exists(prov_path)) {
    return("it has no provenance record, so it was made by an older dndsR")
  }
  if (!file.exists(query_file) || !file.exists(subject_file)) {
    return("its sequence inputs are missing")
  }
  old <- jsonlite::read_json(prov_path, simplifyVector = TRUE)
  same <- identical(old$query_md5, unname(tools::md5sum(query_file))) &&
    identical(old$subject_md5, unname(tools::md5sum(subject_file)))
  if (same) NULL else "its sequence inputs have changed"
}

#' Assign genes of significant terms to all of their ancestors
#'
#' Used by the parent-child method: a parent is tested without the genes already explained
#' by a significant descendant, including through a non-significant intermediate term.
#'
#' @param order_terms Terms ordered from most specific to most general.
#' @param sig_terms Terms found significant.
#' @param term2rows List mapping each term to its gene rows.
#' @param parents_map List mapping each term to its parents.
#' @param nodes All terms that need an entry in the result.
#' @return List mapping each term to the rows claimed by its significant descendants.
#' @keywords internal
.propagate_claims <- function(order_terms, sig_terms, term2rows, parents_map, nodes) {
  claimed <- stats::setNames(rep(list(integer(0)), length(nodes)), nodes)
  for (t in order_terms) {
    passed_up <- claimed[[t]]
    if (t %in% sig_terms) passed_up <- union(passed_up, term2rows[[t]])
    for (p in parents_map[[t]]) claimed[[p]] <- union(claimed[[p]], passed_up)
  }
  claimed
}

#' Remove the type prefix from a GFF identifier
#'
#' RefSeq annotations use IDs such as `gene-AT1G01010` and `rna-NM_099983.2`. Bioconductor
#' drops these prefixes when it builds gene models, so `extract_cds()` names sequences
#' without them, and lookups in a GFF must do the same.
#'
#' @param x Identifiers.
#' @return Identifiers without a leading `gene-`, `rna-`, `transcript-`, `cds-`, or `exon-`.
#' @keywords internal
.normalize_gff_id <- function(x) {
  sub("^(gene|rna|transcript|cds|exon)-", "", x)
}

# Annotation looks every feature up by its ID without the type prefix, so features whose IDs normalize to one
# key are merged. Within one top-level gene that is harmless (RefSeq gene-X and rna-X, or an exon and a
# transcript of the same gene). Across genes (gene-A and A, or one gene's exon-T-2 and the gene T-2) each
# takes the other's coordinates and terms. Returns the names of the genes and features so affected; `ids` and
# `parents` are the raw ID and Parent values, one per GFF line. Public RefSeq genomes have such collisions
# among tRNA genes, which are never in a dN/dS table, and potato has some among coding genes, so only the
# affected genes being annotated are treated, and the run continues.
.gff_id_collisions <- function(ids, parents) {
  use <- !is.na(ids) & nzchar(ids)
  raw <- unique(ids[use])
  key <- .normalize_gff_id(raw)
  shared <- unique(key[duplicated(key)])
  if (!length(shared)) return(character(0))
  has_parent <- use & !is.na(parents) & nzchar(parents)
  # Hashed lookup: a large annotation has hundreds of thousands of features, and many shared keys.
  parent_of <- list2env(lapply(split(parents[has_parent], ids[has_parent]),
                               function(p) unique(unlist(strsplit(p, ",", fixed = TRUE)))), hash = TRUE)
  lineage <- function(id) {                       # the feature and all its ancestors
    seen <- id; queue <- id
    while (length(queue)) {
      up <- unlist(mget(queue, envir = parent_of, ifnotfound = list(NULL)), use.names = FALSE)
      queue <- setdiff(up, seen)
      seen <- c(seen, queue)
    }
    seen
  }
  has_own_parent <- function(x) vapply(x, exists, logical(1), envir = parent_of, inherits = FALSE)
  affected <- character(0)
  for (group in split(raw[key %in% shared], key[key %in% shared])) {
    lines <- lapply(group, lineage)
    roots <- lapply(lines, function(l) l[!has_own_parent(l)])
    joined <- seq_along(group) == 1L
    repeat {                                      # members are one gene's if their top-level features connect
      top <- unlist(roots[joined], use.names = FALSE)
      more <- joined | vapply(roots, function(r) any(r %in% top), logical(1))
      if (identical(more, joined)) break
      joined <- more
    }
    if (!all(joined)) affected <- c(affected, .normalize_gff_id(unlist(lines, use.names = FALSE)))
  }
  unique(affected)
}

# Returns the genes being annotated whose annotation cannot be trusted, with a warning naming them. Their
# coordinates and terms are left empty: an empty value is recognisable, another gene's value is not.
.unreliable_gff_ids <- function(affected, wanted, gff) {
  hit <- intersect(wanted, affected)
  if (length(hit)) {
    warning(length(hit), " gene(s) get no annotation from ", gff, ": IDs that differ only by a type prefix would ",
            "give them another gene's coordinates and terms (", paste(utils::head(sort(hit), 6), collapse = ", "),
            if (length(hit) > 6) ", ...", "). See docs/advisories/gene-id-integrity.md.", call. = FALSE)
  }
  hit
}

#' Stop or report when dN/dS gene IDs are not found in a GFF
#'
#' @param seqid Sequence name found for each gene; NA or empty where the gene was not found.
#' @param side Which genome this is, for the message.
#' @return `NULL`, invisibly.
#' @keywords internal
.check_id_match <- function(seqid, side) {
  missing <- is.na(seqid) | !nzchar(seqid)
  if (length(seqid) && all(missing)) {
    stop("None of the ", length(seqid), " ", side, " gene IDs were found in its GFF. ",
         "Check that this is the GFF used for extract_cds.", call. = FALSE)
  }
  if (any(missing)) {
    message("  - ", sum(missing), " of ", length(seqid), " ", side, " gene IDs were not found in its GFF; ",
            "their annotations are empty.")
  }
  invisible(NULL)
}

#' Give every transcript a usable, unique name
#'
#' Transcript names can be missing or repeated in real annotations. A missing or repeated
#' name becomes `<gene>.tx<id>`, and a transcript with no gene is treated as its own gene.
#'
#' @param id Internal transcript IDs.
#' @param name Transcript names; may contain `NA` or duplicates.
#' @param gene Gene IDs; may contain `NA`.
#' @return List with `tx` (unique names) and `gene` (no `NA`).
#' @keywords internal
.label_transcripts <- function(id, name, gene) {
  no_gene <- is.na(gene)
  fallback <- ifelse(no_gene, paste0("tx", id), paste0(gene, ".tx", id))
  bad <- is.na(name) | !nzchar(name) | duplicated(name)
  tx <- ifelse(bad, fallback, name)
  if (any(no_gene)) {
    message("  - ", sum(no_gene), " transcript(s) have no parent gene and were named by transcript ID")
  }
  gene[no_gene] <- tx[no_gene]
  list(tx = tx, gene = gene)
}

#' Read the feature lines of a GFF3 file
#'
#' Only a `#` at the start of a line begins a comment. Inside an attribute it is legal text,
#' which R's `comment.char` readers would treat as the end of the line. Lines after `##FASTA`
#' are sequence, not features. Files without tabs are split on whitespace, with anything after
#' the eighth field kept as the attributes.
#'
#' @param path GFF3 file, which may be compressed.
#' @return A data frame with `seqid`, `source`, `type`, `start`, `end`, `score`, `strand`,
#'   `phase`, and `attributes`. Empty, `.`, and `NA` fields are `NA`.
#' @keywords internal
.read_gff_features <- function(path) {
  lines <- sub("\r$", "", readLines(path, warn = FALSE))
  fasta <- which(startsWith(lines, "##FASTA"))
  if (length(fasta)) lines <- lines[seq_len(fasta[1L] - 1L)]
  lines <- lines[nzchar(trimws(lines)) & !startsWith(lines, "#")]
  if (!length(lines)) stop("GFF has no feature lines: ", path, call. = FALSE)
  untabbed <- !grepl("\t", lines)
  lines[untabbed] <- sub("^(\\S+)\\s+(\\S+)\\s+(\\S+)\\s+(\\S+)\\s+(\\S+)\\s+(\\S+)\\s+(\\S+)\\s+(\\S+)\\s+",
                         "\\1\t\\2\t\\3\t\\4\t\\5\t\\6\t\\7\t\\8\t", lines[untabbed], perl = TRUE)
  fields <- strsplit(lines, "\t", fixed = TRUE)
  if (!any(lengths(fields) >= 8L)) stop("GFF appears malformed or unreadable: ", path, call. = FALSE)
  column <- function(k) {
    v <- vapply(fields, `[`, character(1), k)
    v[v %in% c("", ".", "NA")] <- NA_character_
    v
  }
  columns <- lapply(seq_len(9L), column)
  names(columns) <- c("seqid", "source", "type", "start", "end", "score", "strand", "phase", "attributes")
  columns$start <- suppressWarnings(as.integer(columns$start))
  columns$end <- suppressWarnings(as.integer(columns$end))
  as.data.frame(columns, stringsAsFactors = FALSE)
}

#' Decode the percent-encoded characters GFF3 uses inside attribute values
#'
#' @param x Attribute text.
#' @return `x`, with reserved characters decoded. `%25` is decoded last, so that `%252C`
#'   becomes the literal text `%2C`.
#' @keywords internal
.decode_gff3 <- function(x) {
  if (!any(grepl("%", x, fixed = TRUE))) return(x)
  codes <- c("%09" = "\t", "%0A" = "\n", "%0D" = "\r", "%23" = "#", "%26" = "&", "%2C" = ",",
             "%3A" = ":", "%3B" = ";", "%3D" = "=", "%25" = "%")
  for (code in names(codes)) x <- gsub(code, codes[[code]], x, ignore.case = TRUE)
  x
}

#' Report how many dN/dS estimates fall where they are least reliable
#'
#' Thresholds come from simulations with known truth and from a comparison with OMA's orthologs, in
#' `docs/validation/estimators.md` and `docs/validation/orthology.md`. Below a dS of 0.02 the ratio
#' is noisy, and often undefined in short genes. Above a dS of 0.8 it is compressed, and genes with
#' a true ratio above 1 increasingly read below it. A dS over 3 times this table's median marks
#' pairs that are often not orthologs at all. Reports only: it changes no value and removes no gene.
#'
#' @param dS,dNdS Columns of a dN/dS table. Values that are not numbers count as undefined.
#' @return Named numeric vector: `pairs`, `undefined`, `low_ds`, `high_ds`, `median_ds`, and `outlier_ds`.
#' @keywords internal
.dnds_reliability <- function(dS, dNdS) {
  ds <- suppressWarnings(as.numeric(dS))
  ratio <- suppressWarnings(as.numeric(dNdS))
  known <- ds[is.finite(ds)]
  middle <- if (length(known)) stats::median(known) else NA_real_
  c(pairs = length(ds), undefined = sum(!is.finite(ratio)), low_ds = sum(known < 0.02), high_ds = sum(known > 0.8),
    median_ds = middle, outlier_ds = sum(known > 3 * middle), positive = sum(is.finite(ratio) & ratio > 1))
}

#' Write the reliability counts as a message
#'
#' @param counts Result of `.dnds_reliability()`.
#' @param label Comparison name for the message.
#' @return `counts`, invisibly.
#' @keywords internal
.report_dnds_reliability <- function(counts, label) {
  message(sprintf(
    paste0("[calculate_dnds] %s: %d pairs, median dS %.3f. dN/dS undefined in %d. dS < 0.02 (noisy ratio) in %d. ",
           "dS > 0.8 (ratios compressed; true ratios above 1 may read below 1) in %d. ",
           "dS over 3 times the median (often not orthologs) in %d. dN/dS > 1 in %d."),
    label, counts[["pairs"]], counts[["median_ds"]], counts[["undefined"]], counts[["low_ds"]], counts[["high_ds"]],
    counts[["outlier_ds"]], counts[["positive"]]))
  if (counts[["positive"]] < 30) {
    message("[calculate_dnds] ", label, ": few genes have dN/dS > 1, so enrichment tests on that threshold have little power. ",
            "See docs/interpretation.md.")
  }
  invisible(counts)
}
