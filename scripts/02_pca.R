# ============================================================
# Script 02: PCA
# ============================================================

library(tidyverse)
library(ggplot2)
library(ggrepel)

# Load clean data
npx_clean <- readRDS("data/processed/npx_clean.rds")

# Remove samples with missing Treatment metadata
npx_clean <- npx_clean %>%
  filter(!is.na(Treatment), Treatment != "NA")

# Fix duplicate SampleID/Assay combinations
npx_clean <- npx_clean %>%
  group_by(SampleID, Assay) %>%
  summarise(NPX = mean(NPX, na.rm = TRUE),
            Treatment = first(Treatment),
            .groups = "drop")

# Reshape to wide format
npx_wide <- npx_clean %>%
  select(SampleID, Assay, NPX, Treatment) %>%
  pivot_wider(names_from = Assay, values_from = NPX)

# Extract metadata and matrix separately
meta <- npx_wide %>% select(SampleID, Treatment)
mat  <- npx_wide %>% select(-SampleID, -Treatment) %>% as.matrix()

# Handle any remaining NAs by imputing with column mean
mat <- apply(mat, 2, function(x) {
  x[is.na(x)] <- mean(x, na.rm = TRUE)
  return(x)
})

# Run PCA
pca_res <- prcomp(mat, scale. = TRUE, center = TRUE)

# Variance explained
var_explained <- round(summary(pca_res)$importance[2, 1:10] * 100, 1)

# Build PCA dataframe
pca_df <- as.data.frame(pca_res$x[, 1:5]) %>%
  mutate(SampleID = meta$SampleID,
         Treatment = meta$Treatment)

# Plot PC1 vs PC2
p3 <- ggplot(pca_df, aes(x = PC1, y = PC2, colour = Treatment)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(title = "PCA of Olink NPX Data",
       subtitle = paste0("PC1: ", var_explained[1], "%  |  PC2: ", var_explained[2], "%"),
       x = paste0("PC1 (", var_explained[1], "%)"),
       y = paste0("PC2 (", var_explained[2], "%)")) +
  scale_colour_manual(values = c("Treated" = "#E84646", "Untreated" = "#2C7BB6")) +
  theme_minimal() +
  theme(legend.position = "bottom")

ggsave("outputs/figures/03_pca.png", p3, width = 7, height = 6, dpi = 300)

# Scree plot
scree_df <- data.frame(
  PC = factor(paste0("PC", 1:10), levels = paste0("PC", 1:10)),
  Variance = var_explained
)

p4 <- ggplot(scree_df, aes(x = PC, y = Variance)) +
  geom_col(fill = "#2C7BB6") +
  geom_line(aes(group = 1), colour = "red", size = 0.8) +
  geom_point(colour = "red", size = 2) +
  labs(title = "Scree Plot",
       x = "Principal Component",
       y = "Variance Explained (%)") +
  theme_minimal()

ggsave("outputs/figures/04_scree.png", p4, width = 7, height = 5, dpi = 300)

saveRDS(pca_df, "data/processed/pca_results.rds")
cat("PCA complete. Figures saved.\n")

