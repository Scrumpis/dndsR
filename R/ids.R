# Gene identifiers. orthologr guesses the type of each pair's result, so a name that looks like a number,
# date, or logical can be turned into another value, or turn other names into NA. calculate_dnds therefore
# gives every input sequence a temporary identifier that no parser can misread, and restores the original
# names in everything it writes. Temporary identifiers are numbered in the C-locale order of the original
# names, so that every sort by identifier, and therefore every tie broken by order, is unchanged.

# First word of each FASTA header: the identifier dndsR and DIAMOND use. Returns the file's lines, the
# header line numbers, and the names.
.fasta_headers <- function(path) {
  lines <- readLines(path, warn = FALSE)
  at <- which(startsWith(lines, ">"))
  list(lines = lines, at = at, names = sub("^>([^[:space:]]*).*$", "\\1", lines[at]))
}

# Writes a copy of a FASTA with temporary identifiers; sequence lines are copied unchanged. `prefix`
# keeps query and subject identifiers distinct. Returns the map: original names, named by temporary id.
.write_safe_fasta <- function(path, out, prefix) {
  f <- .fasta_headers(path)
  if (!length(f$at)) stop("No sequences found in ", path, call. = FALSE)
  if (any(!nzchar(f$names))) stop("A sequence has no name (a '>' followed by a space or nothing) in ", path, call. = FALSE)
  dup <- unique(f$names[duplicated(f$names)])
  if (length(dup)) {
    stop("Sequence names must be unique (the first word of each header). Repeated in ", path, ": ",
         paste(utils::head(dup, 5), collapse = ", "), if (length(dup) > 5) ", ...", call. = FALSE)
  }
  rank <- integer(length(f$names))
  rank[order(f$names, method = "radix")] <- seq_along(f$names)
  ids <- sprintf("%s%0*d", prefix, nchar(as.character(length(rank))), rank)
  f$lines[f$at] <- paste0(">", ids)
  writeLines(f$lines, out)
  stats::setNames(f$names, ids)
}

# Replaces temporary identifiers by the originals; NULL if any value is not a temporary identifier.
.original_ids <- function(x, map) {
  i <- match(as.character(x), names(map))
  if (anyNA(i)) return(NULL)
  unname(map[i])
}

# Restores identifiers in the result columns of a table; stops rather than writing an unknown one.
.restore_id_columns <- function(x, maps, comparison) {
  for (side in c("query", "subject")) {
    col <- paste0(side, "_id")
    v <- .original_ids(x[[col]], maps[[side]])
    if (is.null(v)) .stop_dnds_ids(comparison, paste("unexpected", col, "values from the ortholog step"))
    x[[col]] <- v
  }
  x
}

# Rewrites FASTA headers that are temporary identifiers back to the original names, in place.
.restore_fasta_ids <- function(paths, maps) {
  all <- c(maps$query, maps$subject)
  for (p in paths) {
    f <- .fasta_headers(p)
    i <- match(f$names, names(all))
    if (all(is.na(i))) next
    f$lines[f$at[!is.na(i)]] <- paste0(">", all[i[!is.na(i)]])
    writeLines(f$lines, p)
  }
  invisible(paths)
}

# Stops when extraction tasks with different inputs share an output file. `tasks` has cds_path, fasta, gff.
.stop_shared_outputs <- function(tasks) {
  full <- function(x) normalizePath(x, mustWork = FALSE)
  key <- paste(full(tasks$fasta), full(tasks$gff), sep = "\r")
  bad <- names(which(vapply(split(key, tasks$cds_path), function(k) length(unique(k)) > 1L, logical(1))))
  if (length(bad)) {
    stop("Different input files would write the same output file, so one would silently replace the other: ",
         paste(utils::head(bad, 3), collapse = ", "),
         ". Give the genome FASTA files different names (query and subject must not share a file name).", call. = FALSE)
  }
  invisible(TRUE)
}

# Reads a delimited table, keeping identifier columns as the exact text written: type guessing would turn
# "007" into 7, a column of T and F into logicals, and a gene named NA into a missing value. Other columns
# are converted as read.table would convert them.
.id_columns <- c("query_id", "subject_id", "gene_id", "gene")
.read_id_table <- function(file, ..., header = TRUE, sep = "\t", quote = "\"'", comment.char = "#") {
  args <- list(file = file, header = header, sep = sep, quote = quote, comment.char = comment.char, ...)
  args$colClasses <- "character"
  args$na.strings <- character()
  out <- do.call(utils::read.table, args)
  for (col in setdiff(seq_along(out), which(names(out) %in% .id_columns))) {
    out[[col]] <- utils::type.convert(out[[col]], as.is = TRUE, na.strings = "NA")
  }
  out
}
