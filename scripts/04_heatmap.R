# ============================================================
# Script 04: Heatmap of significant proteins
# ============================================================

library(tidyverse)
library(pheatmap)
library(RColorBrewer)

# Load data
npx_clean <- readRDS("data/processed/npx_clean.rds")

npx_clean <- npx_clean %>%
  filter(!is.na(Treatment), Treatment != "NA")

# Load DE results
ttest_results <- read.csv("outputs/tables/differential_expression_results.csv")

# Get significant proteins
sig_proteins <- ttest_results %>%
  filter(Adjusted_pval < 0.05) %>%
  pull(Assay)

cat("Significant proteins for heatmap:", length(sig_proteins), "\n")

# ------------------------------------------------------------
# 1. Prepare matrix for heatmap
# ------------------------------------------------------------
heatmap_data <- npx_clean %>%
  filter(Assay %in% sig_proteins) %>%
  group_by(SampleID, Assay) %>%
  summarise(NPX = mean(NPX, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = SampleID, values_from = NPX) %>%
  column_to_rownames("Assay") %>%
  as.matrix()


# Impute NAs with row means
heatmap_data <- apply(heatmap_data, 1, function(x) {
  x[is.na(x)] <- mean(x, na.rm = TRUE)
  return(x)
}) %>% t()

# Sample annotation
sample_meta <- npx_clean %>%
  select(SampleID, Treatment) %>%
  distinct() %>%
  filter(!is.na(Treatment), Treatment != "NA") %>%
  column_to_rownames("SampleID")

# Keep only samples present in matrix
sample_meta <- sample_meta[colnames(heatmap_data), , drop = FALSE]

# Annotation colours
ann_colours <- list(
  Treatment = c("Treated" = "#E84646", "Untreated" = "#2C7BB6")
)

# ------------------------------------------------------------
# 2. Plot heatmap
# ------------------------------------------------------------
png("outputs/figures/07_heatmap.png", width = 1200, height = 800, res = 150)

pheatmap(
  heatmap_data,
  annotation_col = sample_meta,
  annotation_colors = ann_colours,
  scale = "row",
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  clustering_method = "complete",
  color = colorRampPalette(rev(brewer.pal(9, "RdBu")))(100),
  show_colnames = FALSE,
  fontsize_row = 9,
  main = "Heatmap of Significant Proteins (Treated vs Untreated)"
)

dev.off()

cat("Heatmap saved.\n")