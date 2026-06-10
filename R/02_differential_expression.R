# ============================================================================
# 02_differential_expression.R
# Donor-level pseudobulk of CD14 classical monocytes and Bayesian negative
# binomial differential expression for the prespecified gene panel.
#
# Input:  results/combined_full_clustered.rds
# Output: results/multistudy_full_pseudobulk.csv
#         results/multistudy_all_genes_results.csv
#         results/fit_full_TNFRSF1A.rds, results/fit_full_ADAM17.rds
#
# Model:  counts ~ offset(log(total_counts)) + group
#         negative binomial, normal(0,1) prior on group coefficient.
# Coefficients are natural log; multiply by 1.4427 for log2.
# ============================================================================

library(Seurat)
library(Matrix)
library(brms)
library(dplyr)

options(brms.backend = "cmdstanr")
OUT_DIR <- "results"

combined <- readRDS(file.path(OUT_DIR, "combined_full_clustered.rds"))

# CD14 classical monocyte clusters identified in 01_preprocessing.R
MONO_CLUSTER <- c("2", "14", "15", "18")
mono <- subset(combined, idents = MONO_CLUSTER)
cat("Classical monocytes:", ncol(mono), "cells\n")
print(table(mono$study, mono$group))

# ---- Prespecified gene panel ----
panel <- list(
  tnf_receptor_complex = c("TNFRSF1A", "TNFRSF1B", "ADAM17", "ADAM10", "RHBDF2"),
  metabolic            = c("HIF1A", "PFKFB3"),
  nfkb                 = c("RELA", "NFKB1", "IKBKE", "TNFAIP3"),
  negative_feedback    = c("NFKBIA", "NFKBIB", "SOCS1", "SOCS3", "TOLLIP"),
  proinflammatory      = c("IL6", "IL1B", "IL10", "CXCL8", "TNF", "CCL2"),
  tolerance            = c("IRAK3"),
  exploratory          = c("IL1R1", "CSF1R", "INPP5D")
)
all_genes <- unique(unlist(panel))
all_genes <- intersect(all_genes, rownames(mono))

# ---- Donor-level pseudobulk ----
counts_layer <- GetAssayData(mono, assay = "RNA", layer = "counts")
donor_vec    <- mono$donor_id
donors       <- unique(donor_vec)

pb_mat <- sapply(donors, function(d) {
  Matrix::rowSums(counts_layer[, donor_vec == d, drop = FALSE])
})
pb_mat <- as.matrix(pb_mat)

pb_meta <- data.frame(
  donor_id     = donors,
  group        = sapply(donors, function(d) unique(mono$group[mono$donor_id == d])),
  study        = sapply(donors, function(d) unique(mono$study[mono$donor_id == d])),
  n_cells      = sapply(donors, function(d) sum(donor_vec == d)),
  total_counts = colSums(pb_mat),
  stringsAsFactors = FALSE
)
pb_meta$group <- factor(pb_meta$group, levels = c("healthy", "T2D"))

pb_df <- pb_meta
for (g in all_genes) pb_df[[g]] <- pb_mat[g, pb_meta$donor_id]
write.csv(pb_df, file.path(OUT_DIR, "multistudy_full_pseudobulk.csv"),
          row.names = FALSE)

# ---- Bayesian negative binomial model ----
fit_one <- function(gene, data, seed = 42) {
  f <- bf(paste0(gene, " ~ offset(log(total_counts)) + group"))
  brm(formula = f, data = data, family = negbinomial(),
      prior = c(prior(normal(0, 1), class = "b"),
                prior(normal(5, 2), class = "Intercept"),
                prior(gamma(2, 0.5), class = "shape")),
      chains = 4, iter = 2000, warmup = 1000, seed = seed,
      silent = 2, refresh = 0)
}

extract_summary <- function(fit) {
  post <- as_draws_df(fit)
  data.frame(
    post_mean   = round(mean(post$b_groupT2D), 3),
    ci_lower    = round(quantile(post$b_groupT2D, 0.025), 3),
    ci_upper    = round(quantile(post$b_groupT2D, 0.975), 3),
    prob_lower  = round(mean(post$b_groupT2D < 0), 4),
    prob_higher = round(mean(post$b_groupT2D > 0), 4)
  )
}

results <- list()
for (gene in all_genes) {
  cat("Fitting", gene, "...\n")
  fit <- fit_one(gene, pb_df)
  # Save the two primary-gene fits for reuse
  if (gene %in% c("TNFRSF1A", "ADAM17"))
    saveRDS(fit, file.path(OUT_DIR, paste0("fit_full_", gene, ".rds")))
  s <- extract_summary(fit)
  s$gene <- gene
  results[[gene]] <- s
}

res_df <- bind_rows(results)[, c("gene", "post_mean", "ci_lower",
                                 "ci_upper", "prob_lower", "prob_higher")]
write.csv(res_df, file.path(OUT_DIR, "multistudy_all_genes_results.csv"),
          row.names = FALSE)
cat("\nSaved results/multistudy_all_genes_results.csv\n")
print(res_df)
