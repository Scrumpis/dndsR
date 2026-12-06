# Study L, investigation of the pilot's gate 3 exceedance (docs/dev/lineage-summary-study.md,
# "Investigation of the gate 3 exceedance", plan fixed 2026-11-23 before any full-study result was read).
# Exploratory: does not change the gate. On the full L-S0 unit (one omega per site, estimand 0.2 on every
# branch), with the pilot gate's exact computation (phylo-study-pilot-gates.R, gate 3): rows of
# branch_omega_branches.tsv in the species tree, not merged ("+"), not high_ds; pooled omega per branch
# = (sum NdN_free / sum N_free) / (sum SdS_free / sum S_free).
#   1. 25 disjoint random sets of 40 genes (seed 20261123): share of sets with any of the branches outside
#      +/-10% of 0.2.
#   2. All genes: pooled omega per branch with a gene bootstrap (1,000 resamples), relative bias, branch
#      length (simulated, sim/branch_truth.tsv), terminal or internal; t7 within +/-3%?
#   3. Any branch with |bias| > 5% at full size, or a trend of bias with branch length.
#   Rscript --vanilla phylo-study-L-gate3.R <study-L root> <out prefix>
a <- commandArgs(TRUE); root <- a[1]; prefix <- a[2]
set.seed(20261123)
d <- file.path(root, "units", "L-S0")
b <- utils::read.delim(file.path(d, "branch_omega", "branch_omega_branches.tsv"), stringsAsFactors = FALSE)
b <- b[b$in_species_tree & !grepl("+", b$species_tree_branches, fixed = TRUE) & !grepl("high_ds", b$flags), ]
po <- function(x) tapply(seq_len(nrow(x)), x$species_tree_branches, function(i) (sum(x$NdN_free[i]) / sum(x$N_free[i])) / (sum(x$SdS_free[i]) / sum(x$S_free[i])))
genes <- unique(b$orthogroup); cat("genes:", length(genes), " branches:", length(unique(b$species_tree_branches)), "\n")
# 1. disjoint 40-gene sets
perm <- sample(genes); nset <- min(25L, length(genes) %/% 40L)
sets <- lapply(seq_len(nset), function(k) perm[((k - 1) * 40 + 1):(k * 40)])
s1 <- do.call(rbind, lapply(seq_along(sets), function(k) { p <- po(b[b$orthogroup %in% sets[[k]], ]); data.frame(set = k, branch = names(p), omega = as.numeric(p)) }))
s1$outside <- abs(s1$omega / 0.2 - 1) > 0.10
anyout <- tapply(s1$outside, s1$set, any)
cat(sprintf("1. sets of 40 genes with any branch outside +/-10%%: %d of %d (%.0f%%)\n", sum(anyout), length(anyout), 100 * mean(anyout)))
cat("   per-branch share outside:\n"); print(round(tapply(s1$outside, s1$branch, mean), 2))
utils::write.table(s1, paste0(prefix, "_gate3_sets.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# 2. full-size estimates with gene bootstrap
full <- po(b)
# per-gene sums, so each bootstrap replicate is a weighted sum
agg <- stats::aggregate(cbind(NdN_free, N_free, SdS_free, S_free) ~ orthogroup + species_tree_branches, data = b, FUN = sum)
boot <- replicate(1000, { w <- table(factor(sample(genes, replace = TRUE), levels = genes)); x <- agg; k <- as.numeric(w[x$orthogroup])
  sapply(names(full), function(br) { i <- x$species_tree_branches == br; (sum(k[i] * x$NdN_free[i]) / sum(k[i] * x$N_free[i])) / (sum(k[i] * x$SdS_free[i]) / sum(k[i] * x$S_free[i])) }) })
tr <- utils::read.delim(file.path(d, "sim", "branch_truth.tsv"), stringsAsFactors = FALSE)
blen <- setNames(tr$length_codon, tr$branch_id)
res <- data.frame(branch = names(full), omega = as.numeric(full), lo = apply(boot, 1, stats::quantile, 0.025), hi = apply(boot, 1, stats::quantile, 0.975))
res$rel_bias <- res$omega / 0.2 - 1
res$terminal <- grepl("^t", res$branch)
res$length <- as.numeric(blen[res$branch])
ml <- tapply(b$t_m0, b$species_tree_branches, stats::median)
res$median_t_m0 <- as.numeric(ml[res$branch])
res$covers_0.2 <- res$lo <= 0.2 & res$hi >= 0.2
print(res, digits = 4)
utils::write.table(res, paste0(prefix, "_gate3_full.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
t7 <- res[res$branch == "t7", ]
cat(sprintf("2. t7 at full size: %.4f (%.1f%%), within +/-3%%: %s\n", t7$omega, 100 * t7$rel_bias, abs(t7$rel_bias) <= 0.03))
ct <- stats::cor.test(res$median_t_m0, res$rel_bias, method = "spearman", exact = FALSE)
cat(sprintf("3. branches with |bias| > 5%%: %d; Spearman(bias, median branch length) = %.2f, p = %.3f\n",
            sum(abs(res$rel_bias) > 0.05), ct$estimate, ct$p.value))
