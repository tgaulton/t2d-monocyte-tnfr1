# ============================================================================
# 01_preprocessing.R
# Load four study datasets, merge, QC, integrate with Harmony by study of
# origin, cluster, and identify CD14 classical monocytes.
#
# Input:  per-sample Seurat .rds objects in data/ with metadata columns
#         donor_id, group ("healthy" / "T2D"), study
# Output: results/combined_full_clustered.rds  (clustered, integrated object)
#
# Reproduces the integration and clustering described in the Methods.
# ============================================================================

library(Seurat)
library(Matrix)
library(harmony)
library(dplyr)

options(future.globals.maxSize = 8 * 1024^3)

SAMPLE_DIR <- "data"
OUT_DIR    <- "results"
dir.create(OUT_DIR, showWarnings = FALSE)

# ---- STEP 1: Load all per-sample Seurat objects ----
rds_files <- list.files(SAMPLE_DIR, pattern = "\\.rds$", full.names = TRUE)
cat("Samples:", length(rds_files), "\n")

cat("Loading all samples...\n")
sobj_list <- lapply(rds_files, function(f) {
  cat("  ", basename(f), "\n")
  readRDS(f)
})
names(sobj_list) <- gsub("\\.rds$", "", basename(rds_files))
cat("Total cells:", sum(sapply(sobj_list, ncol)), "\n")

# ---- STEP 2: Merge ----
cat("Merging...\n")
combined <- merge(x = sobj_list[[1]], y = sobj_list[-1],
                  project = "T2D_multistudy")
rm(sobj_list); gc()
combined <- JoinLayers(combined)
cat("Pre-QC:", ncol(combined), "cells\n")

# ---- STEP 3: QC filter ----
# Cells with 200-5000 detected genes and mitochondrial fraction below 15%.
combined <- subset(combined,
                   subset = nFeature_RNA > 200 &
                            nFeature_RNA < 5000 &
                            percent.mt  < 15)
cat("Post-QC:", ncol(combined), "cells\n")

# Drop cells from multiplexed pools without a matched individual donor label.
combined <- subset(combined,
                   cells = colnames(combined)[!is.na(combined$donor_id)])
cat("Post donor-ID filter:", ncol(combined), "cells\n")

cat("\nCells per study:\n");  print(table(combined$study))
cat("\nCells per group:\n");  print(table(combined$group))

# ---- STEP 4: Normalize, HVG, scale, PCA, Harmony ----
cat("\nRunning Harmony...\n")
combined <- NormalizeData(combined, verbose = FALSE)
combined <- FindVariableFeatures(combined, selection.method = "vst",
                                 nfeatures = 2000, verbose = FALSE)
combined <- ScaleData(combined, verbose = FALSE)
combined <- RunPCA(combined, npcs = 30, verbose = FALSE)
combined <- RunHarmony(combined, group.by.vars = "study",
                       reduction = "pca", reduction.save = "harmony",
                       verbose = FALSE)

# ---- STEP 5: Cluster and embed ----
cat("Clustering...\n")
combined <- FindNeighbors(combined, reduction = "harmony", dims = 1:20,
                          verbose = FALSE)
combined <- FindClusters(combined, resolution = 0.5, verbose = FALSE)
combined <- RunUMAP(combined, reduction = "harmony", dims = 1:20,
                    verbose = FALSE)
cat("Clusters:", length(unique(Idents(combined))), "\n")

# ---- STEP 6: Identify classical monocytes by canonical markers ----
markers <- c("CD14", "LYZ", "S100A9", "S100A8", "FCGR3A",
             "CD3D", "CD79A", "NKG7", "PPBP", "FCER1A")
markers_present <- intersect(markers, rownames(combined))
avg <- AverageExpression(combined, features = markers_present,
                         group.by = "seurat_clusters", layer = "data")$RNA
print(round(as.data.frame(avg), 2))

mono_genes <- intersect(c("CD14", "LYZ", "S100A9", "S100A8"), rownames(combined))
mono_score <- colMeans(avg[mono_genes, ])
cat("\nClassical monocyte score (high = classical monocyte cluster):\n")
print(sort(round(mono_score, 2), decreasing = TRUE))

# Save the clustered, integrated object used by all downstream scripts.
saveRDS(combined, file.path(OUT_DIR, "combined_full_clustered.rds"))
cat("\nSaved results/combined_full_clustered.rds\n")
cat("Set MONO_CLUSTER in 02_differential_expression.R from the scores above.\n")
