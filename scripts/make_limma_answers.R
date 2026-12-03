# limma's and propeller's own answers for the app's moderated t (Compare Conditions' cell-share test,
# multiple samples step 5). Tests only: the app never runs R. Output: tests/fixtures/limma/*.csv.
#
# Needs R with limma and speckle (made 2026-11-30 with R 4.6.0, limma 4.0.0, speckle 1.14.0). From the
# project folder:  Rscript scripts/make_limma_answers.R
suppressPackageStartupMessages({library(limma); library(speckle)})
out <- "tests/fixtures/limma"
set.seed(2026)

# One case: logit shares y (samples x groups), design X; limma lmFit + eBayes on coefficient "condition".
case <- function(name, y, X) {
  write.csv(y, file.path(out, paste0(name, "_y.csv")))
  write.csv(X, file.path(out, paste0(name, "_design.csv")))
  fit <- lmFit(t(y), X)
  res <- NULL
  for (robust in c(FALSE, TRUE)) {
    eb <- eBayes(fit, robust = robust)
    j <- which(colnames(X) == "condition")
    res <- rbind(res, data.frame(group = colnames(y), robust = robust, coef = fit$coefficients[, j],
                                 t = eb$t[, j], p = eb$p.value[, j], df_total = eb$df.total,
                                 df_prior = eb$df.prior, var_prior = eb$s2.prior, var_post = eb$s2.post))
  }
  write.csv(res, file.path(out, paste0(name, "_limma.csv")), row.names = FALSE)
}
groups <- paste0("G", 1:10)
logit <- function(n, s) matrix(rnorm(n * length(groups), mean = rep(seq(-3, -0.5, length.out = 10), each = n), sd = s),
                               nrow = n, dimnames = list(paste0("s", 1:n), groups))

# A: 4 vs 4, unpaired.
y <- logit(8, 0.3); y[5:8, "G2"] <- y[5:8, "G2"] + 1
case("unpaired", y, cbind(intercept = 1, condition = rep(0:1, each = 4)))
# B: 3 donors, each in both conditions (paired).
y <- logit(6, 0.3); y[c(2, 4, 6), "G3"] <- y[c(2, 4, 6), "G3"] + 0.8
case("paired", y, cbind(intercept = 1, condition = rep(0:1, 3), "pair:d2" = c(0, 0, 1, 1, 0, 0), "pair:d3" = c(0, 0, 0, 0, 1, 1)))
# C: 8 samples with a batch (adjusted for).
y <- logit(8, 0.3); batch <- c(0, 0, 1, 1, 0, 1, 1, 0); y[batch == 1, ] <- y[batch == 1, ] + 0.5
case("batch", y, cbind(intercept = 1, condition = rep(0:1, 4), "cov:b2" = batch))
# D: one group with a much larger variance (the robust fit treats it as an outlier).
y <- logit(8, 0.25); y[, "G7"] <- y[, "G7"] + rnorm(8, sd = 2.5)
case("outlier", y, cbind(intercept = 1, condition = rep(0:1, each = 4)))

# E: propeller itself on cells (logit, robust = TRUE): 8 samples (4 ctrl, 4 stim), 6 clusters.
props <- c(0.30, 0.25, 0.20, 0.12, 0.08, 0.05)
cells <- do.call(rbind, lapply(1:8, function(s) {
  p <- props * exp(rnorm(6, sd = 0.25)); if (s > 4) p[2] <- p[2] * 1.8; p <- p / sum(p)
  data.frame(sample = paste0("s", s), group = ifelse(s > 4, "stim", "ctrl"),
             cluster = sample(paste0("c", 1:6), 400, replace = TRUE, prob = p))
}))
write.csv(cells, file.path(out, "propeller_cells.csv"), row.names = FALSE)
res <- suppressMessages(propeller(clusters = cells$cluster, sample = cells$sample, group = cells$group))
write.csv(data.frame(group = rownames(res), t = res$Tstatistic, p = res$P.Value, fdr = res$FDR),
          file.path(out, "propeller_result.csv"), row.names = FALSE)
cat("Done\n")
