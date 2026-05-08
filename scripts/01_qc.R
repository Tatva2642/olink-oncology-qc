# ============================================================
# Script 01: Quality Control
# Olink NPX Data - Treated vs Untreated
# ============================================================

library(OlinkAnalyze)
library(tidyverse)
library(ggplot2)

# ------------------------------------------------------------
# 1. Load data
# ------------------------------------------------------------
data(npx_data1)
npx <- npx_data1

# ------------------------------------------------------------
# 2. Remove samples that failed QC
# ------------------------------------------------------------
npx_qc <- npx %>%
  filter(QC_Warning == "Pass")

cat("Rows before QC filter:", nrow(npx), "\n")
cat("Rows after QC filter:", nrow(npx_qc), "\n")
cat("Rows removed:", nrow(npx) - nrow(npx_qc), "\n")

# ------------------------------------------------------------
# 3. Flag proteins with high missingness (>20% below LOD)
# ------------------------------------------------------------
missing_summary <- npx_qc %>%
  group_by(Assay) %>%
  summarise(missing_freq = mean(NPX < LOD, na.rm = TRUE)) %>%
  arrange(desc(missing_freq))

# Proteins to remove
high_missing <- missing_summary %>%
  filter(missing_freq > 0.20) %>%
  pull(Assay)

cat("Proteins removed due to >20% below LOD:", length(high_missing), "\n")

# Filter them out
npx_clean <- npx_qc %>%
  filter(!Assay %in% high_missing)

cat("Proteins remaining:", length(unique(npx_clean$Assay)), "\n")
cat("Samples remaining:", length(unique(npx_clean$SampleID)), "\n")

# ------------------------------------------------------------
# 4. Plot: missingness per protein
# ------------------------------------------------------------
p1 <- ggplot(missing_summary, aes(x = missing_freq)) +
  geom_histogram(bins = 30, fill = "#2C7BB6", color = "white") +
  geom_vline(xintercept = 0.20, color = "red", linetype = "dashed") +
  labs(title = "Protein Missingness Distribution",
       subtitle = "Red line = 20% threshold",
       x = "Proportion of samples below LOD",
       y = "Number of proteins") +
  theme_minimal()

ggsave("outputs/figures/01_missingness_distribution.png", p1, 
       width = 8, height = 5, dpi = 300)

# ------------------------------------------------------------
# 5. Plot: NPX distribution per sample (check for outliers)
# ------------------------------------------------------------
p2 <- npx_clean %>%
  ggplot(aes(x = SampleID, y = NPX, fill = Treatment)) +
  geom_boxplot(outlier.size = 0.5, outlier.alpha = 0.3) +
  labs(title = "NPX Distribution per Sample",
       subtitle = "Coloured by Treatment group",
       x = "Sample", y = "NPX") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

ggsave("outputs/figures/02_npx_per_sample.png", p2,
       width = 12, height = 5, dpi = 300)

# ------------------------------------------------------------
# 6. Save clean data
# ------------------------------------------------------------
saveRDS(npx_clean, "data/processed/npx_clean.rds")
cat("Clean data saved.\n")