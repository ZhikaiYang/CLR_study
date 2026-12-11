#/project/coffea_pangenome/CLR/R_gene/

library(ggplot2)
library(dplyr)
library(readr)
library(stringr)

# -----------------------------
# Input files
# -----------------------------
direct_file <- "coffee_direct_anchor_KaKs.filtered.tsv"
all_file    <- "coffee_all_syntenic_KaKs.filtered.tsv"

direct <- read_tsv(direct_file, show_col_types = FALSE)

if (file.exists(all_file)) {
  all <- read_tsv(all_file, show_col_types = FALSE)
} else {
  all <- direct
}

# -----------------------------
# Clean numeric columns
# -----------------------------
clean_numeric <- function(df) {
  df %>%
    mutate(
      Ka = as.numeric(Ka),
      Ks = as.numeric(Ks),
      KaKs = as.numeric(`Ka/Ks`),
      FisherP = as.numeric(`P-Value(Fisher)`)
    )
}

direct <- clean_numeric(direct)
all <- clean_numeric(all)

# -----------------------------
# Nice pair labels
# -----------------------------
direct <- direct %>%
  mutate(
    pair_label = paste0(cat_gene, " - ", moka_gene),
    selection = case_when(
      KaKs < 1 ~ "Ka/Ks < 1",
      KaKs == 1 ~ "Ka/Ks = 1",
      KaKs > 1 ~ "Ka/Ks > 1",
      TRUE ~ "NA"
    )
  )

all <- all %>%
  mutate(
    pair_label = ifelse(
      !is.na(cat_gene) & !is.na(moka_gene),
      paste0(cat_gene, " - ", moka_gene),
      Sequence
    ),
    selection = case_when(
      KaKs < 1 ~ "Ka/Ks < 1",
      KaKs == 1 ~ "Ka/Ks = 1",
      KaKs > 1 ~ "Ka/Ks > 1",
      TRUE ~ "NA"
    )
  )

# -----------------------------
# Plot 1: Direct-anchor Ka/Ks bar plot
# -----------------------------
p1 <- ggplot(direct, aes(x = reorder(pair_label, KaKs), y = KaKs, fill = orthogroup)) +
  geom_col(width = 0.75, color = "black", linewidth = 0.2) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red", linewidth = 0.8) +
  coord_flip() +
  theme_bw(base_size = 12) +
  labs(
    title = "A. Ka/Ks of direct MCScanX anchor pairs",
    x = "Gene pair",
    y = "Ka/Ks",
    fill = "Orthogroup"
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    legend.position = "bottom"
  )

ggsave("direct_anchor_KaKs_barplot.pdf", p1, width = 9, height = 5)
ggsave("direct_anchor_KaKs_barplot.png", p1, width = 9, height = 5, dpi = 600)

# -----------------------------
# Plot 2: Ka vs Ks scatter
# -----------------------------
p2 <- ggplot(all, aes(x = Ks, y = Ka, color = evidence, shape = orthogroup)) +
  geom_point(size = 2.8, alpha = 0.85) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red") +
  theme_bw(base_size = 12) +
  labs(
    title = "Ka vs Ks for syntenic candidate pairs",
    x = "Ks",
    y = "Ka",
    color = "Synteny evidence",
    shape = "Orthogroup"
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    legend.position = "bottom"
  )

ggsave("all_syntenic_Ka_vs_Ks_scatter.pdf", p2, width = 14, height = 6)
ggsave("all_syntenic_Ka_vs_Ks_scatter.png", p2, width = 7, height = 6, dpi = 600)

# -----------------------------
# Plot 3: Ka/Ks distribution by evidence
# -----------------------------
p3 <- ggplot(all, aes(x = evidence, y = KaKs, fill = evidence)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.2, size = 1.8, alpha = 0.65) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red", linewidth = 0.8) +
  theme_bw(base_size = 12) +
  labs(
    title = "A. Distribution of Ka/Ks by synteny evidence",
    x = "Synteny evidence",
    y = "Ka/Ks",
    fill = "Evidence"
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    legend.position = "none"
  )

ggsave("all_syntenic_KaKs_by_evidence_boxplot.pdf", p3, width = 6, height = 5)
ggsave("all_syntenic_KaKs_by_evidence_boxplot.png", p3, width = 6, height = 5, dpi = 600)

# -----------------------------
# Plot 4: Ka/Ks by orthogroup
# -----------------------------
p4 <- ggplot(all, aes(x = orthogroup, y = KaKs, fill = orthogroup)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.2, size = 1.8, alpha = 0.65) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red", linewidth = 0.8) +
  coord_flip() +
  theme_bw(base_size = 12) +
  labs(
    title = "B. Ka/Ks by orthogroup",
    x = "Orthogroup",
    y = "Ka/Ks"
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    legend.position = "none"
  )

ggsave("all_syntenic_KaKs_by_orthogroup_boxplot.pdf", p4, width = 8, height = 5)
ggsave("all_syntenic_KaKs_by_orthogroup_boxplot.png", p4, width = 8, height = 5, dpi = 600)



library(ggpubr)
figure <- ggarrange(p3, p4, ncol = 2, nrow = 1)
figure

pdf("Figure_KaKs.pdf", width = 12, height= 5)
figure
dev.off()

# -----------------------------
# Summary table
# -----------------------------
summary <- all %>%
  group_by(orthogroup, evidence) %>%
  summarise(
    n_pairs = n(),
    mean_Ka = mean(Ka, na.rm = TRUE),
    median_Ka = median(Ka, na.rm = TRUE),
    mean_Ks = mean(Ks, na.rm = TRUE),
    median_Ks = median(Ks, na.rm = TRUE),
    mean_KaKs = mean(KaKs, na.rm = TRUE),
    median_KaKs = median(KaKs, na.rm = TRUE),
    n_KaKs_lt_1 = sum(KaKs < 1, na.rm = TRUE),
    n_KaKs_gt_1 = sum(KaKs > 1, na.rm = TRUE),
    .groups = "drop"
  )

write_tsv(summary, "coffee_KaKs_summary_by_orthogroup_and_evidence.tsv")
