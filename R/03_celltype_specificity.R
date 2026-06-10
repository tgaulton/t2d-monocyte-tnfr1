# ============================================================================
# 03_celltype_specificity.R
# Test whether suppression of TNFRSF1A and ADAM17 is specific to monocytes by
# fitting the same Bayesian model to donor-level pseudobulk of each of the 10
# annotated cell types.
#
# Input:  results/combined_full_clustered.rds
# Output: results/celltype_specificity.csv
#         results/multistudy_all_celltypes_pseudobulk.csv
#
# NOTE: Reconstructed from the project record. The cluster-to-cell-type map
# matches that used in 05_figures.R. Verify the output reproduces
# celltype_specificity.csv before release.
# ============================================================================

library(Seurat)
library(Matrix)
library(brms)
library(dplyr)

options(brms.backend = "cmdstanr")
OUT_DIR <- "results"

combined <- readRDS(file.path(OUT_DIR, "combined_full_clustered.rds"))

# Cluster to cell type mapping (matches 05_figures.R)
cluster_to_ct <- c(
  "2" = "CD14_mono", "14" = "CD14_mono", "15" = "CD14_mono", "18" = "CD14_mono",
  "10" = "CD16_mono",
  "22" = "intermediate_mono", "31" = "intermediate_mono",
  "0" = "NK", "3" = "NK", "12" = "NK", "24" = "NK",
  "8" = "CD8_T",
  "1" = "CD4_T", "4" = "CD4_T", "5" = "CD4_T", "11" = "CD4_T",
  "7" = "B", "9" = "B", "26" = "B", "27" = "B",
  "16" = "DC", "25" = "DC",
  "17" = "platelet", "21" = "platelet", "32" = "platelet",
  "30" = "HSPC"
)

combined$cell_type <- cluster_to_ct[as.character(Idents(combined))]
combined <- subset(combined, cells = colnames(combined)[!is.na(combined$cell_type)])

target_genes <- c("TNFRSF1A", "ADAM17")
cell_types   <- unique(cluster_to_ct)

fit_one <- function(gene, data, seed = 42) {
  f <- bf(paste0(gene, " ~ offset(log(total_counts)) + group"))
  brm(formula = f, data = data, family = negbinomial(),
      prior = c(prior(normal(0, 1), class = "b"),
                prior(normal(5, 2), class = "Intercept"),
                prior(gamma(2, 0.5), class = "shape")),
      chains = 4, iter = 2000, warmup = 1000, seed = seed,
      silent = 2, refresh = 0)
}

counts_all <- GetAssayData(combined, assay = "RNA", layer = "counts")
all_pb  <- list()
results <- list()

for (ct in cell_types) {
  ct_cells <- colnames(combined)[combined$cell_type == ct]
  if (length(ct_cells) < 50) next
  cmat <- counts_all[, ct_cells, drop = FALSE]
  dvec <- combined$donor_id[match(ct_cells, colnames(combined))]
  dons <- unique(dvec)

  pb_mat <- sapply(dons, function(d) Matrix::rowSums(cmat[, dvec == d, drop = FALSE]))
  pb_mat <- as.matrix(pb_mat)

  meta <- data.frame(
    donor_id     = dons,
    group        = sapply(dons, function(d) unique(combined$group[combined$donor_id == d])),
    total_counts = colSums(pb_mat),
    cell_type    = ct,
    stringsAsFactors = FALSE
  )
  meta$group <- factor(meta$group, levels = c("healthy", "T2D"))

  for (g in target_genes) meta[[g]] <- pb_mat[g, meta$donor_id]
  all_pb[[ct]] <- meta

  for (gene in target_genes) {
    cat("Fitting", ct, gene, "(", nrow(meta), "donors )\n")
    fit  <- fit_one(gene, meta)
    post <- as_draws_df(fit)
    results[[paste0(ct, "_", gene)]] <- data.frame(
      cell_type  = ct, gene = gene, n_donors = nrow(meta),
      post_mean  = round(mean(post$b_groupT2D), 3),
      ci_lower   = round(quantile(post$b_groupT2D, 0.025), 3),
      ci_upper   = round(quantile(post$b_groupT2D, 0.975), 3),
      prob_lower = round(mean(post$b_groupT2D < 0), 4)
    )
  }
}

write.csv(bind_rows(all_pb),
          file.path(OUT_DIR, "multistudy_all_celltypes_pseudobulk.csv"),
          row.names = FALSE)
write.csv(bind_rows(results),
          file.path(OUT_DIR, "celltype_specificity.csv"),
          row.names = FALSE)
cat("\nSaved results/celltype_specificity.csv\n")
