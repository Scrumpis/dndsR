#' Choose one representative transcript per gene
#'
#' Prefers a transcript with a valid CDS, then the longest CDS, then the first transcript
#' name in byte order, so the choice depends neither on input order nor on the locale.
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
  # Byte (C-locale) order, so the choice among equal-length isoforms is the same on every machine.
  ord <- order(gene, !valid, -length_nt, tx, method = "radix")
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

# Annotation looks features up by ID without the type prefix. Features whose IDs then coincide may be merged
# only if they lie on one line of descent (RefSeq gene-X and its child rna-X). Any others (gene-A and A; one
# gene's exon-T-2 and another's rna-T-2, as in public potato RefSeq) keep their full IDs as separate features.
# Returns those IDs, and for each affected name the node of the one feature it means: the single candidate that is not an
# exon or CDS and has no other candidate above it, or NA when two different features fit the name.
# `ids`, `parents`, and `types` are the raw ID and Parent values and the type, one per GFF line.
.gff_lookup <- function(ids, parents, types) {
  use <- !is.na(ids) & nzchar(ids)
  raw <- unique(ids[use])
  key <- .normalize_gff_id(raw)
  shared <- unique(key[duplicated(key)])
  if (!length(shared)) return(list(separate = character(0), resolve = stats::setNames(character(0), character(0))))
  has_parent <- use & !is.na(parents) & nzchar(parents)
  # Hashed lookup: a large annotation has hundreds of thousands of features.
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
  type_of <- stats::setNames(as.character(types[use])[match(raw, ids[use])], raw)
  separate <- character(0)
  resolve <- character(0)
  for (group in split(raw[key %in% shared], key[key %in% shared])) {
    lines <- lapply(group, lineage)
    one_line <- all(vapply(seq_along(group), function(i) {
      all(vapply(seq_along(group), function(j) group[j] %in% lines[[i]] || group[i] %in% lines[[j]], logical(1)))
    }, logical(1)))
    if (one_line) next
    candidates <- which(!type_of[group] %in% c("exon", "CDS"))
    if (!length(candidates)) candidates <- seq_along(group)
    top <- candidates[vapply(candidates, function(i) !any(group[setdiff(candidates, i)] %in% lines[[i]]), logical(1))]
    separate <- c(separate, group)
    resolve[.normalize_gff_id(group[1])] <- if (length(top) == 1L) .gff_node(group[top], group) else NA_character_
  }
  list(separate = separate, resolve = resolve)
}

# The name a feature is filed under: its ID without the type prefix. A feature that must stay separate is filed
# under its full ID behind a control character, which no ID contains, so no other feature can share it.
.gff_node <- function(ids, separate) ifelse(ids %in% separate, paste0("\001", ids), .normalize_gff_id(ids))

# Warns about names that fit two different features; their annotation is left empty.
.warn_ambiguous <- function(names, gff) {
  if (length(names)) {
    warning(length(names), " gene(s) get no annotation from ", gff, ": two different features have IDs that differ ",
            "only by a type prefix (", paste(utils::head(sort(names), 6), collapse = ", "), if (length(names) > 6) ", ...",
            "). See docs/advisories/gene-id-integrity.md.", call. = FALSE)
  }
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

#' Index a FASTA afresh, privately
#'
#' A `.fai` beside a genome may describe an earlier version of the file (a contig edited,
#' added or reordered since), and extracting with it silently returns the wrong bases. So
#' the index is never trusted: the FASTA is linked into a new temporary folder and indexed
#' there, every time. The genome's own folder is not written to, so it may be read-only.
#' Where links cannot be made, the FASTA is copied instead.
#'
#' @param fasta Path to an uncompressed FASTA.
#' @return A list: `fasta` (the linked path to read through), `fai` (its index), and `dir`
#'   (the temporary folder, for the caller to remove with `unlink(dir, recursive = TRUE)`).
#' @keywords internal
.fresh_fasta_index <- function(fasta) {
  if (!file.exists(fasta)) stop("FASTA not found: ", fasta, call. = FALSE)
  dir <- tempfile("dndsr_fai_")
  dir.create(dir)
  # The folder is the caller's only on success; any error here removes it.
  done <- FALSE
  on.exit(if (!done) unlink(dir, recursive = TRUE), add = TRUE)
  link <- file.path(dir, basename(fasta))
  made <- suppressWarnings(file.symlink(normalizePath(fasta), link))
  if (!isTRUE(made) && !isTRUE(file.copy(fasta, link))) {
    stop("Could not prepare ", fasta, " for indexing in ", dirname(dir), ".", call. = FALSE)
  }
  Rsamtools::indexFa(link)
  fai <- paste0(link, ".fai")
  if (!file.exists(fai)) stop("Failed to index ", fasta, ".", call. = FALSE)
  done <- TRUE
  list(fasta = link, fai = fai, dir = dir)
}
