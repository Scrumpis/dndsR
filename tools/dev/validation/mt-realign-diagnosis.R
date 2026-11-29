# Why do the multiple-testing corrections fail on realigned data? (docs/validation/lineage-multiple-testing.md)
# POST HOC and exploratory: written after the stage 2 and alignment-confirmation results were seen. No
# threshold is chosen or proposed from these numbers.
#   Rscript --vanilla mt-realign-diagnosis.R <aln-confirm root> <out prefix>
# Units C-M8 and C-M16 (mixtures, the same genes under each arm): A0 (phylo_prepare, MAFFT), A1 (PRANK
# codon), T (true alignment). Truth per branch: omega_mean > 1 in sim/gene_branch_truth.tsv.
# Outputs: <prefix>_null.tsv     p_raw among null branch tests: share below 0.05, 1e-2, 1e-3, 1e-5
#          <prefix>_bh.tsv       one BH over all tests (q 0.05): discoveries, false, and their alignment accuracy
#          <prefix>_disagree.tsv per gene, how well MAFFT-versus-PRANK disagreement (computable without
#                                truth) ranks genes with a false A0 discovery above other genes (AUC), with
#                                the existing dissimilar_windows flag beside it
a <- commandArgs(TRUE); root <- a[1]; prefix <- a[2]
read_fasta <- function(path) {
  l <- readLines(path); h <- grep("^>", l)
  s <- vapply(seq_along(h), function(i) paste(l[seq.int(h[i] + 1L, length.out = (if (i < length(h)) h[i + 1L] else length(l) + 1L) - h[i] - 1L)], collapse = ""), "")
  stats::setNames(toupper(s), sub("\\|.*$", "", sub("^>", "", l[h])))
}
codon_idx <- function(s) { tri <- substring(s, seq(1, nchar(s), 3), seq(3, nchar(s), 3)); res <- !grepl("^-+$", tri)
  idx <- rep(NA_integer_, length(tri)); idx[res] <- seq_len(sum(res)); idx }
pairs_of <- function(seqs) { m <- do.call(rbind, lapply(seqs, codon_idx)); m <- m[order(rownames(m)), , drop = FALSE]; out <- character(); tx <- rownames(m)
  for (i in seq_len(nrow(m) - 1L)) for (j in (i + 1L):nrow(m)) { k <- !is.na(m[i, ]) & !is.na(m[j, ]); if (any(k)) out <- c(out, paste(tx[i], tx[j], m[i, k], m[j, k])) }
  out }
auc <- function(score, label) { if (!any(label) || all(label)) return(NA_real_); r <- rank(score); n1 <- sum(label); n0 <- sum(!label)
  (sum(r[label]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
nul <- list(); bh <- list(); dis <- list()
for (u in c("C-M8", "C-M16")) {
  ud <- file.path(root, "units", u)
  gbt <- utils::read.delim(file.path(ud, "sim", "gene_branch_truth.tsv"), stringsAsFactors = FALSE)
  tk <- paste(gbt$gene, gbt$branch_id)[gbt$omega_mean > 1]
  dirs <- list()
  for (arm in c("A0", "A1", "T")) { d <- file.path(tempdir(), u, arm); dir.create(d, recursive = TRUE); utils::untar(file.path(ud, paste0(arm, ".tar.gz")), exdir = d); dirs[[arm]] <- file.path(d, arm) }
  genes <- sub("\\.fasta$", "", list.files(dirs$A0, pattern = "\\.fasta$"))
  m <- t(vapply(genes, function(g) {
    p <- lapply(c(A0 = "A0", A1 = "A1", T = "T"), function(arm) { f <- file.path(dirs[[arm]], paste0(g, ".fasta")); if (file.exists(f)) pairs_of(read_fasta(f)) else NULL })
    if (is.null(p$A1) || is.null(p$T)) return(c(disagree = NA, sp_A0 = NA, sp_A1 = NA))
    c(disagree = 1 - mean(p$A0 %in% p$A1), sp_A0 = mean(p$T %in% p$A0), sp_A1 = mean(p$T %in% p$A1))
  }, c(disagree = 0, sp_A0 = 0, sp_A1 = 0)))
  for (arm in c("A0", "A1", "T")) {
    run <- paste0("absrel_", arm)
    r <- utils::read.delim(file.path(ud, run, paste0(run, "_results.tsv")), stringsAsFactors = FALSE)
    b <- utils::read.delim(file.path(ud, run, paste0(run, "_branches.tsv")), stringsAsFactors = FALSE)
    b <- b[b$orthogroup %in% r$orthogroup[r$status == "tested"] & !is.na(b$p_raw), ]
    b$true <- vapply(seq_len(nrow(b)), function(i) any(paste(b$orthogroup[i], strsplit(b$species_tree_branches[i], "+", fixed = TRUE)[[1]]) %in% tk), TRUE)
    n <- b[!b$true, ]
    nul[[length(nul) + 1L]] <- data.frame(unit = u, arm = arm, null_tests = nrow(n), below_0.05 = mean(n$p_raw <= 0.05), below_0.01 = mean(n$p_raw <= 0.01),
                                          below_0.001 = mean(n$p_raw <= 0.001), below_1e5 = mean(n$p_raw <= 1e-5))
    d <- b[stats::p.adjust(b$p_raw, "BH") <= 0.05, ]; f <- d[!d$true, ]; tr <- d[d$true, ]
    sp <- function(x) if (arm == "T" || !nrow(x)) NA_real_ else stats::median(m[x$orthogroup, paste0("sp_", arm)], na.rm = TRUE)
    bh[[length(bh) + 1L]] <- data.frame(unit = u, arm = arm, discoveries = nrow(d), false = nrow(f), false_genes = length(unique(f$orthogroup)),
      false_terminal = sum(f$terminal), median_omega_max_false = stats::median(f$omega_max), median_omega_prop_false = stats::median(f$omega_max_prop),
      median_omega_max_true = stats::median(tr$omega_max), median_omega_prop_true = stats::median(tr$omega_max_prop),
      median_sp_genes_false = sp(f), median_sp_all_genes = if (arm == "T") NA_real_ else stats::median(m[, paste0("sp_", arm)], na.rm = TRUE),
      false_in_perfect_alignment = if (arm == "T" || !nrow(f)) NA_integer_ else sum(m[f$orthogroup, paste0("sp_", arm)] == 1, na.rm = TRUE))
    if (arm == "A0") {
      k <- !is.na(m[, "disagree"]); g <- genes[k]; lab <- g %in% f$orthogroup
      flag <- r$dissimilar_windows[match(g, r$orthogroup)]; flag <- !is.na(flag) & nzchar(as.character(flag)) & as.character(flag) != "0"
      dis[[length(dis) + 1L]] <- data.frame(unit = u, genes = length(g), genes_with_false = sum(lab), auc_disagreement = auc(m[k, "disagree"], lab),
        median_disagreement_false = stats::median(m[k, "disagree"][lab]), median_disagreement_other = stats::median(m[k, "disagree"][!lab]),
        share_genes_identical = mean(m[k, "disagree"] == 0), share_false_genes_identical = mean(m[k, "disagree"][lab] == 0),
        windows_flagged = sum(flag), windows_flagged_with_false = sum(flag & lab))
    }
  }
}
for (x in list(c("null", "nul"), c("bh", "bh"), c("disagree", "dis"))) { t <- do.call(rbind, get(x[2]))
  utils::write.table(t, paste0(prefix, "_", x[1], ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE); print(t, digits = 3, row.names = FALSE) }
