# Fit weighted limma moderated t-statistics on each explicitly training-only partition.
suppressPackageStartupMessages(library(limma))
args <- commandArgs(trailingOnly = TRUE)
root <- args[1]
meta <- read.csv(file.path(root, "meta.csv"), colClasses = c(group = "character"))
parts <- read.csv(file.path(root, "parts.csv"), colClasses = c(part = "character"))
genes <- scan(file.path(root, "genes.txt"), what = "character", quiet = TRUE)
ks <- as.integer(strsplit(args[2], ",", fixed = TRUE)[[1]])
n <- nrow(meta)
p <- length(genes)
con <- file(file.path(root, "x.bin"), "rb")
x <- matrix(readBin(con, "double", n = n * p, size = 8, endian = "little"), nrow = n, ncol = p, byrow = TRUE)
close(con)

out <- list()
for (part in unique(parts$part)) {
  tr <- parts$row[parts$part == part] + 1L
  xx <- x[tr, , drop = FALSE]
  yy <- meta$label[tr]
  g <- meta$group[tr]
  stopifnot(length(unique(yy)) == 2L)

  # Inverse-visit participant weights normalized to mean 1 (consistent with glmnet & ridge).
  w <- as.numeric(1 / table(g)[g])
  w <- w / mean(w)

  design <- model.matrix(~ 1 + yy)
  # limma expects genes x samples; pass an explicit p x n_tr weight matrix so
  # sample weights are unambiguous even if n_tr == p in synthetic tests.
  w_mat <- matrix(w, nrow = p, ncol = length(w), byrow = TRUE)
  fit <- lmFit(t(xx), design = design, weights = w_mat)
  fit <- eBayes(fit)

  t_stat <- as.numeric(fit$t[, 2])
  logfc <- as.numeric(fit$coefficients[, 2])
  pval <- as.numeric(fit$p.value[, 2])
  score <- abs(t_stat)

  valid <- which(is.finite(score))
  if (length(valid) == 0L) next
  ord <- valid[order(-score[valid], genes[valid], method = "radix")]

  for (k in ks) {
    if (length(ord) < k) next
    ids <- ord[seq_len(k)]
    out[[length(out) + 1L]] <- data.frame(
      part = part,
      k = k,
      rank = seq_len(k),
      gene_index = ids - 1L,
      gene = genes[ids],
      score = score[ids],
      t_stat = t_stat[ids],
      logFC = logfc[ids],
      p_value = pval[ids]
    )
  }
}

empty <- data.frame(
  part = character(), k = integer(), rank = integer(), gene_index = integer(),
  gene = character(), score = numeric(), t_stat = numeric(), logFC = numeric(), p_value = numeric()
)
write.csv(if (length(out)) do.call(rbind, out) else empty, file.path(root, "panels.csv"), row.names = FALSE)

