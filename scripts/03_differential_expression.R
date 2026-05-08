# ============================================================
# Script 03: Differential Expression
# Treated vs Untreated using OlinkAnalyze
# ============================================================

library(OlinkAnalyze)
library(tidyverse)
library(ggplot2)
library(ggrepel)

# Load clean data
npx_clean <- readRDS("data/processed/npx_clean.rds")

# Remove NA treatment samples
npx_clean <- npx_clean %>%
  filter(!is.na(Treatment), Treatment != "NA")

# ------------------------------------------------------------
# 1. Run t-test across all proteins (Treated vs Untreated)
# ------------------------------------------------------------
ttest_results <- olink_ttest(
  df = npx_clean,
  variable = "Treatment",
  alternative = "two.sided"
)

# Preview results
head(ttest_results)
cat("Total proteins tested:", nrow(ttest_results), "\n")
cat("Significant proteins (Bonferroni p<0.05):", 
    sum(ttest_results$Adjusted_pval < 0.05, na.rm = TRUE), "\n")

# Save results
write.csv(ttest_results, "outputs/tables/differential_expression_results.csv", 
          row.names = FALSE)

# ------------------------------------------------------------
# 2. Volcano plot
# ------------------------------------------------------------

# Add significance labels
ttest_results <- ttest_results %>%
  mutate(
    Significant = Adjusted_pval < 0.05,
    Label = ifelse(Significant, Assay, NA)
  )

p5 <- ggplot(ttest_results, aes(x = estimate, y = -log10(Adjusted_pval),
                                colour = Significant)) +
  geom_point(alpha = 0.7, size = 2) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey50") +
  geom_text_repel(aes(label = Label), size = 3, max.overlaps = 20,
                  na.rm = TRUE) +
  scale_colour_manual(values = c("FALSE" = "grey60", "TRUE" = "#E84646")) +
  labs(title = "Volcano Plot: Treated vs Untreated",
       subtitle = "Red = significant after Bonferroni correction",
       x = "Estimated difference (NPX)",
       y = "-log10(Adjusted p-value)",
       colour = "Significant") +
  theme_minimal()

ggsave("outputs/figures/05_volcano.png", p5, width = 9, height = 7, dpi = 300)

# ------------------------------------------------------------
# 3. Top proteins barplot
# ------------------------------------------------------------
top_proteins <- ttest_results %>%
  filter(Significant) %>%
  arrange(Adjusted_pval) %>%
  slice_head(n = 20)

p6 <- ggplot(top_proteins, aes(x = reorder(Assay, -estimate), 
                               y = estimate,
                               fill = estimate > 0)) +
  geom_col() +
  scale_fill_manual(values = c("TRUE" = "#E84646", "FALSE" = "#2C7BB6"),
                    labels = c("TRUE" = "Higher in Treated", 
                               "FALSE" = "Higher in Untreated")) +
  labs(title = "Top Differentially Expressed Proteins",
       x = "Protein", y = "NPX Difference (Treated - Untreated)",
       fill = "") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave("outputs/figures/06_top_proteins.png", p6, width = 10, height = 6, dpi = 300)

cat("Differential expression complete. Figures saved.\n")