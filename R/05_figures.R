# ============================================================================
# 05_figures.R
# Build Figure 1 (forest plot + cell-type heatmap), Figure 2 (UMAPs + dot
# plots), and Supplementary Figure 1 (marker dot plot).
#
# Input:  results/combined_full_clustered.rds
#         results/multistudy_all_genes_results.csv   (from 02)
#         results/celltype_specificity.csv           (from 03)
# Output: results/figure1_multistudy.{png,pdf}
#         results/figure2_multistudy.{png,pdf}
#         results/supp_fig1_markers.{png,pdf}
# ============================================================================

library(Seurat)
library(Matrix)
library(ggplot2)
library(dplyr)
library(patchwork)

OUT_DIR <- "results"
combined <- readRDS(file.path(OUT_DIR, "combined_full_clustered.rds"))

# ---- UMAP coordinates with metadata ----
umap_coords <- data.frame(
  barcode  = colnames(combined),
  umap_1   = Embeddings(combined, "umap")[, 1],
  umap_2   = Embeddings(combined, "umap")[, 2],
  cluster  = as.character(Idents(combined)),
  donor_id = combined$donor_id,
  group    = combined$group,
  study    = combined$study
)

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
umap_coords$cell_type <- cluster_to_ct[umap_coords$cluster]
umap_coords <- umap_coords[!is.na(umap_coords$cell_type), ]
write.csv(umap_coords, file.path(OUT_DIR, "multistudy_umap_coords.csv"),
          row.names = FALSE)

# ---- All cell type pseudobulk (for Figure 2 dot plots) ----
ct_names <- unique(umap_coords$cell_type)
ct_pb_list <- list()
for (ct in ct_names) {
  ct_cells  <- umap_coords$barcode[umap_coords$cell_type == ct]
  ct_counts <- GetAssayData(combined, assay = "RNA", layer = "counts")[, ct_cells]
  ct_donors_vec <- combined$donor_id[match(ct_cells, colnames(combined))]
  for (d in unique(ct_donors_vec)) {
    d_cells  <- ct_cells[ct_donors_vec == d]
    d_counts <- ct_counts[, d_cells, drop = FALSE]
    ct_pb_list[[paste0(ct, "_", d)]] <- data.frame(
      donor_id = d,
      group = unique(combined$group[colnames(combined) %in% d_cells]),
      study = unique(combined$study[colnames(combined) %in% d_cells]),
      cell_type = ct, n_cells = length(d_cells), total_counts = sum(d_counts),
      TNFRSF1A = sum(d_counts["TNFRSF1A", ]), ADAM17 = sum(d_counts["ADAM17", ]),
      stringsAsFactors = FALSE
    )
  }
}
ct_pb_all <- bind_rows(ct_pb_list)
write.csv(ct_pb_all, file.path(OUT_DIR, "multistudy_all_celltypes_pseudobulk.csv"),
          row.names = FALSE)

ct_labels <- c(
  "CD14_mono" = "CD14 mono", "intermediate_mono" = "Intermediate mono",
  "CD16_mono" = "CD16 mono", "DC" = "DC", "B" = "B",
  "CD4_T" = "CD4 T", "CD8_T" = "CD8 T", "NK" = "NK",
  "HSPC" = "HSPC", "platelet" = "Platelet"
)
ct_order <- c("CD14_mono", "intermediate_mono", "CD16_mono", "DC", "B",
              "CD4_T", "CD8_T", "NK", "HSPC", "platelet")
ct_colors <- c(
  "CD14 mono" = "#D62728", "Intermediate mono" = "#FF7F0E",
  "CD16 mono" = "#FFBB78", "DC" = "#E377C2", "B" = "#9467BD",
  "CD4 T" = "#1F77B4", "CD8 T" = "#17BECF", "NK" = "#2CA02C",
  "HSPC" = "#8C564B", "Platelet" = "#7F7F7F"
)
group_colors <- c("healthy" = "#4C78A8", "T2D" = "#E45756")

# ============================================================================
# FIGURE 2: UMAP (cell type + study) + dot plots
# ============================================================================
umap_plot <- umap_coords
umap_plot$cell_type_label <- factor(ct_labels[umap_plot$cell_type],
                                    levels = ct_labels[ct_order])
set.seed(42)
umap_sub <- umap_plot[sample(nrow(umap_plot), min(100000, nrow(umap_plot))), ]

pA <- ggplot(umap_sub, aes(umap_1, umap_2, color = cell_type_label)) +
  geom_point(size = 0.1, alpha = 0.3) +
  scale_color_manual(values = ct_colors, name = "Cell type") +
  labs(x = "UMAP 1", y = "UMAP 2", title = "A") +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(), axis.text = element_blank(),
        axis.ticks = element_blank(),
        plot.title = element_text(face = "bold", size = 14))

pB <- ggplot(umap_sub, aes(umap_1, umap_2, color = study)) +
  geom_point(size = 0.1, alpha = 0.3) +
  scale_color_manual(values = c("Gu" = "#E64B35", "Lee" = "#4DBBD5",
                                "Zhao" = "#00A087", "Bhasin" = "#F39B7F"),
                     name = "Study") +
  labs(x = "UMAP 1", y = "UMAP 2", title = "B") +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(), axis.text = element_blank(),
        axis.ticks = element_blank(),
        plot.title = element_text(face = "bold", size = 14))

ct_pb_all$cell_type_label <- factor(ct_labels[ct_pb_all$cell_type],
                                    levels = ct_labels[ct_order])
ct_pb_all$TNFRSF1A_cpt <- ct_pb_all$TNFRSF1A / ct_pb_all$total_counts * 1000
ct_pb_all$ADAM17_cpt   <- ct_pb_all$ADAM17   / ct_pb_all$total_counts * 1000

make_dotplot <- function(gene_col, gene_label, title_letter) {
  ggplot(ct_pb_all, aes(cell_type_label, .data[[gene_col]],
                        fill = group, color = group)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.3,
                 position = position_dodge(0.8), width = 0.6, linewidth = 0.4) +
    geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
               size = 1.5, alpha = 0.8) +
    scale_fill_manual(values = group_colors, name = "Group",
                      labels = c("healthy" = "Control", "T2D" = "T2D")) +
    scale_color_manual(values = group_colors, name = "Group",
                       labels = c("healthy" = "Control", "T2D" = "T2D")) +
    labs(x = NULL, y = bquote(italic(.(gene_label))~"(counts per thousand)"),
         title = title_letter) +
    theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold", size = 14),
          legend.position = "top")
}

fig2 <- (pA | pB) / (make_dotplot("TNFRSF1A_cpt", "TNFRSF1A", "C") |
                     make_dotplot("ADAM17_cpt", "ADAM17", "D")) +
  plot_layout(heights = c(1, 0.8))
ggsave(file.path(OUT_DIR, "figure2_multistudy.png"), fig2,
       width = 14, height = 10, dpi = 300, bg = "white")
ggsave(file.path(OUT_DIR, "figure2_multistudy.pdf"), fig2,
       width = 14, height = 10, bg = "white")

# ============================================================================
# FIGURE 1: Forest plot + cell type heatmap
# ============================================================================
primary <- read.csv(file.path(OUT_DIR, "multistudy_all_genes_results.csv"))
ct_spec <- read.csv(file.path(OUT_DIR, "celltype_specificity.csv"))

LOG2 <- 1 / log(2)
for (df_name in c("primary", "ct_spec")) {
  df <- get(df_name)
  df$log2FC        <- round(df$post_mean * LOG2, 2)
  df$log2_ci_lower <- round(df$ci_lower  * LOG2, 2)
  df$log2_ci_upper <- round(df$ci_upper  * LOG2, 2)
  assign(df_name, df)
}
primary$prob_higher <- 1 - primary$prob_lower

# RHBDF2 is included in the TNF receptor axis category.
category_map <- c(
  TNFRSF1A = "TNF receptor axis", TNFRSF1B = "TNF receptor axis",
  ADAM17 = "TNF receptor axis", ADAM10 = "TNF receptor axis",
  RHBDF2 = "TNF receptor axis",
  HIF1A = "Metabolic reprogramming", PFKFB3 = "Metabolic reprogramming",
  RELA = "NF-kB signaling", NFKB1 = "NF-kB signaling",
  IKBKE = "NF-kB signaling", TNFAIP3 = "NF-kB signaling",
  NFKBIA = "Negative feedback", NFKBIB = "Negative feedback",
  SOCS3 = "Negative feedback", SOCS1 = "Negative feedback",
  TOLLIP = "Negative feedback",
  IL6 = "Inflammatory output", IL1B = "Inflammatory output",
  IL10 = "Inflammatory output", CXCL8 = "Inflammatory output",
  TNF = "Inflammatory output", CCL2 = "Inflammatory output",
  IRAK3 = "Tolerance marker",
  IL1R1 = "Receptor control", CSF1R = "Receptor control",
  INPP5D = "Other"
)
cat_order <- c("TNF receptor axis", "Metabolic reprogramming", "NF-kB signaling",
               "Negative feedback", "Inflammatory output", "Tolerance marker",
               "Receptor control", "Other")

fp <- primary
fp$category  <- factor(category_map[fp$gene], levels = cat_order)
fp <- fp[!is.na(fp$category), ]
fp$direction <- ifelse(fp$log2FC < 0, "Lower in T2D", "Higher in T2D")
fp$pp_label  <- ifelse(fp$prob_lower >= 0.95 | fp$prob_higher >= 0.95,
                       sprintf("%.2f", pmax(fp$prob_lower, fp$prob_higher)), "")
fp <- fp %>% arrange(category, desc(abs(log2FC))) %>%
  mutate(gene = factor(gene, levels = rev(unique(gene))))

panel_A <- ggplot(fp, aes(log2FC, gene, color = direction)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_errorbarh(aes(xmin = log2_ci_lower, xmax = log2_ci_upper),
                 height = 0.25, linewidth = 0.6) +
  geom_point(size = 3) +
  geom_text(aes(x = log2_ci_upper + 0.15, label = pp_label),
            hjust = 0, size = 2.8, color = "grey30") +
  facet_grid(category ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_color_manual(values = c("Lower in T2D" = "#2E5EAA",
                                "Higher in T2D" = "#B8323A")) +
  scale_x_continuous(limits = c(-3.5, 3.5), breaks = seq(-3, 3, 1)) +
  labs(x = expression(log[2]~"fold change (T2D vs control)"),
       y = NULL, title = "A") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "none", strip.placement = "outside",
        strip.background = element_rect(fill = "grey92", color = NA),
        strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold", size = 9),
        panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        axis.text.y = element_text(face = "italic"),
        plot.title = element_text(face = "bold", size = 14))

ct_plot <- ct_spec[ct_spec$gene %in% c("TNFRSF1A", "ADAM17"), ]
ct_type_order  <- c("CD14_mono", "CD16_mono", "intermediate_mono", "DC",
                    "B", "CD4_T", "CD8_T", "NK", "HSPC", "platelet")
ct_type_labels <- c("CD14_mono" = "CD14 mono", "CD16_mono" = "CD16 mono",
                    "intermediate_mono" = "Intermediate mono", "DC" = "DC",
                    "B" = "B", "CD4_T" = "CD4 T", "CD8_T" = "CD8 T",
                    "NK" = "NK", "HSPC" = "HSPC", "platelet" = "Platelet")
ct_plot$cell_type <- factor(ct_plot$cell_type, levels = ct_type_order,
                            labels = ct_type_labels[ct_type_order])
ct_plot$gene <- factor(ct_plot$gene, levels = c("TNFRSF1A", "ADAM17"))
ct_plot$log2FC_capped <- pmax(pmin(ct_plot$log2FC, 2), -2)
ct_plot$sig <- ifelse(pmax(ct_plot$prob_lower, 1 - ct_plot$prob_lower) >= 0.95, "*", "")

panel_B <- ggplot(ct_plot, aes(gene, cell_type, fill = log2FC_capped)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f", log2FC)), size = 3, color = "grey10") +
  geom_text(aes(label = sig, x = as.numeric(gene) + 0.35),
            size = 6, vjust = 0.7, color = "black", fontface = "bold") +
  scale_fill_gradient2(low = "#2E5EAA", mid = "white", high = "#B8323A",
                       midpoint = 0, limits = c(-2, 2),
                       name = expression(log[2]~"FC")) +
  scale_y_discrete(limits = rev) + scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, title = "B",
       caption = "* posterior probability >= 0.95") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(face = "italic", size = 10),
        axis.text.y = element_text(size = 9), panel.grid = element_blank(),
        plot.title = element_text(face = "bold", size = 14),
        plot.caption = element_text(hjust = 0, size = 8, color = "grey40"),
        legend.position = "right")

fig1 <- panel_A + panel_B + plot_layout(widths = c(1.5, 1))
ggsave(file.path(OUT_DIR, "figure1_multistudy.png"), fig1,
       width = 12, height = 7, dpi = 300, bg = "white")
ggsave(file.path(OUT_DIR, "figure1_multistudy.pdf"), fig1,
       width = 12, height = 7, bg = "white")

# ============================================================================
# SUPPLEMENTARY FIGURE 1: Marker dot plot
# ============================================================================
combined$cell_type_label <- factor(ct_labels[cluster_to_ct[as.character(Idents(combined))]],
                                   levels = ct_labels[ct_order])
combined_filt <- subset(combined,
                        cells = colnames(combined)[!is.na(combined$cell_type_label)])
markers_supp <- c("CD14", "S100A9", "LYZ", "FCGR3A", "CDKN1C",
                  "IL7R", "CD8B", "NKG7", "GNLY", "CD79A", "MS4A1",
                  "CD74", "FCER1A", "PPBP", "SPINK2")
markers_present <- intersect(markers_supp, rownames(combined_filt))

supp1 <- DotPlot(combined_filt, features = markers_present,
                 group.by = "cell_type_label") +
  RotatedAxis() + ggtitle("Canonical PBMC marker expression by cell type")
ggsave(file.path(OUT_DIR, "supp_fig1_markers.png"), supp1,
       width = 12, height = 5, dpi = 300, bg = "white")
ggsave(file.path(OUT_DIR, "supp_fig1_markers.pdf"), supp1,
       width = 12, height = 5, bg = "white")

cat("All figures saved to results/\n")
