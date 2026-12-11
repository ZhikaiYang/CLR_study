library(readr)
library(ggplot2)
library(dplyr)

df <- read_tsv("task2_RGA/results/Catimor2_Moka_RGA_type_counts.tsv")

p <- ggplot(df, aes(x = rga_type, y = count, fill = genome)) +
  geom_col(position = "dodge") +
  theme_bw(base_size = 14) +
  labs(
    title = "A",
    x = "RGA type",
    y = "Number of candidate R genes"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(
  "task2_RGA/results/Catimor2_Moka_RGA_type_counts.pdf",
  p,
  width = 8,
  height = 5
)

qtl_files <- c(
  "task2_RGA/results/Catimor2_RGA_type_counts_in_BSA_QTL.tsv",
  "task2_RGA/results/Moka_RGA_type_counts_in_BSA_QTL.tsv"
)

qtl_df <- bind_rows(lapply(qtl_files, read_tsv))

p2 <- ggplot(qtl_df, aes(x = rga_type, y = count, fill = genome)) +
  geom_col(position = "dodge") +
  theme_bw(base_size = 14) +
  labs(
    title = "B",
    x = "RGA type",
    y = "Number of candidate R genes in BSA QTL"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(
  "task2_RGA/results/Catimor2_Moka_RGA_type_counts_in_BSA_QTL.pdf",
  p2,
  width = 8,
  height = 5
)




library(ggpubr)
figure <- ggarrange(p, p2, ncol = 2, nrow = 1)
figure

pdf("Figure3_RGA_type_counts.pdf", width = 9, height= 5)
figure
dev.off()




####################


library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(stringr)

# Optional: if installed, use ggrepel for better labels
has_ggrepel <- requireNamespace("ggrepel", quietly = TRUE)

outdir <- "task2_RGA/results"
figdir <- file.path(outdir, "figures")
dir.create(figdir, showWarnings = FALSE, recursive = TRUE)

orth_file <- file.path(outdir, "Catimor2_Moka_RGA_orthogroup_comparison.tsv")
type_file <- file.path(outdir, "Catimor2_Moka_RGA_type_counts.tsv")
cat_qtl_type_file <- file.path(outdir, "Catimor2_RGA_type_counts_in_BSA_QTL.tsv")
moka_qtl_type_file <- file.path(outdir, "Moka_RGA_type_counts_in_BSA_QTL.tsv")

df <- read_tsv(orth_file, show_col_types = FALSE)

# Make sure numeric columns are numeric
num_cols <- c(
  "Catimor2_total_genes",
  "Moka_total_genes",
  "Catimor2_RGA_count",
  "Moka_RGA_count",
  "Catimor2_minus_Moka_RGA_count",
  "Catimor2_QTL_gene_count",
  "Moka_QTL_gene_count",
  "Catimor2_QTL_RGA_count",
  "Moka_QTL_RGA_count"
)

for (x in num_cols) {
  if (x %in% colnames(df)) {
    df[[x]] <- as.numeric(df[[x]])
  }
}

# Define copy-number category
df <- df %>%
  mutate(
    copy_number_category = case_when(
      Catimor2_RGA_count > 0 & Moka_RGA_count == 0 ~ "Catimor2-specific",
      Catimor2_RGA_count == 0 & Moka_RGA_count > 0 ~ "Moka-specific",
      Catimor2_RGA_count > Moka_RGA_count ~ "Catimor2-expanded",
      Moka_RGA_count > Catimor2_RGA_count ~ "Moka-expanded",
      Catimor2_RGA_count == Moka_RGA_count ~ "Similar copy number",
      TRUE ~ "Other"
    ),
    qtl_rga_category = case_when(
      Catimor2_QTL_RGA_count > 0 & Moka_QTL_RGA_count == 0 ~ "Catimor2 QTL RGA only",
      Catimor2_QTL_RGA_count == 0 & Moka_QTL_RGA_count > 0 ~ "Moka QTL RGA only",
      Catimor2_QTL_RGA_count > 0 & Moka_QTL_RGA_count > 0 ~ "Both have QTL RGA",
      Catimor2_QTL_RGA_count == 0 & Moka_QTL_RGA_count == 0 ~ "No QTL RGA",
      TRUE ~ "Other"
    ),
    candidate_label = ifelse(str_detect(Catimor2_genes, "Car07C0316") |
                               str_detect(Moka_genes, "Car07C0316"),
                             "Car07C0316 orthogroup", "")
  )

# Save categorized table
write_tsv(df, file.path(outdir, "Catimor2_Moka_RGA_orthogroup_categories.tsv"))

# Also write useful subset tables
write_tsv(
  df %>% filter(Catimor2_QTL_RGA_count > 0),
  file.path(outdir, "Catimor2_QTL_RGA_orthogroups.tsv")
)

write_tsv(
  df %>% filter(Moka_QTL_RGA_count > 0),
  file.path(outdir, "Moka_QTL_RGA_orthogroups.tsv")
)

write_tsv(
  df %>% filter(Catimor2_QTL_RGA_count > 0, Moka_QTL_RGA_count > 0),
  file.path(outdir, "Both_parent_QTL_RGA_orthogroups.tsv")
)

write_tsv(
  df %>% filter(Catimor2_QTL_RGA_count > 0, Moka_QTL_RGA_count == 0),
  file.path(outdir, "Catimor2_only_QTL_RGA_orthogroups.tsv")
)

write_tsv(
  df %>% filter(Catimor2_QTL_RGA_count == 0, Moka_QTL_RGA_count > 0),
  file.path(outdir, "Moka_only_QTL_RGA_orthogroups.tsv")
)

# ------------------------------------------------------------
# 1. Copy-number category bar plot
# ------------------------------------------------------------

copy_summary <- df %>%
  count(copy_number_category) %>%
  arrange(desc(n))

p1 <- ggplot(copy_summary,
             aes(x = reorder(copy_number_category, n), y = n,
                 fill = copy_number_category)) +
  geom_col(width = 0.75) +
  coord_flip() +
  theme_bw(base_size = 14) +
  labs(
    title = "A",
    x = NULL,
    y = "Number of orthogroups"
  ) +
  theme(legend.position = "none")

ggsave(
  file.path(figdir, "01_RGA_orthogroup_copy_number_categories.pdf"),
  p1,
  width = 8,
  height = 5
)

# ------------------------------------------------------------
# 2. QTL-RGA category bar plot
# ------------------------------------------------------------

qtl_summary <- df %>%
  count(qtl_rga_category) %>%
  arrange(desc(n))

p2 <- ggplot(qtl_summary,
             aes(x = reorder(qtl_rga_category, n), y = n,
                 fill = qtl_rga_category)) +
  geom_col(width = 0.75) +
  coord_flip() +
  theme_bw(base_size = 14) +
  labs(
    title = "B",
    x = NULL,
    y = "Number of orthogroups"
  ) +
  theme(legend.position = "none")

ggsave(
  file.path(figdir, "02_QTL_RGA_orthogroup_categories.pdf"),
  p2,
  width = 8,
  height = 5
)

# ------------------------------------------------------------
# 3. Scatter plot: Catimor2 vs Moka RGA counts per orthogroup
# ------------------------------------------------------------

p3 <- ggplot(df, aes(x = Catimor2_RGA_count,
                     y = Moka_RGA_count,
                     color = copy_number_category)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              color = "gray40") +
  geom_point(alpha = 0.75, size = 2) +
  theme_bw(base_size = 14) +
  labs(
    title = "RGA copy number per orthogroup",
    subtitle = "Dashed line indicates equal RGA count in Catimor2 and Moka",
    x = "Catimor2 RGA count",
    y = "Moka RGA count",
    color = "Category"
  )

# Label Car07C0316 orthogroup if present
candidate_df <- df %>% filter(candidate_label != "")

if (nrow(candidate_df) > 0) {
  if (has_ggrepel) {
    p3 <- p3 +
      ggrepel::geom_text_repel(
        data = candidate_df,
        aes(label = paste0(candidate_label, "\n", orthogroup)),
        size = 4,
        max.overlaps = 20
      )
  } else {
    p3 <- p3 +
      geom_text(
        data = candidate_df,
        aes(label = paste0(candidate_label, "\n", orthogroup)),
        vjust = -1,
        size = 4
      )
  }
}

ggsave(
  file.path(figdir, "03_Catimor2_vs_Moka_RGA_count_scatter.pdf"),
  p3,
  width = 7,
  height = 6
)

# ------------------------------------------------------------
# 4. Histogram of Catimor2 - Moka RGA count difference
# ------------------------------------------------------------

p4 <- ggplot(df, aes(x = Catimor2_minus_Moka_RGA_count)) +
  geom_histogram(binwidth = 1, color = "white", fill = "steelblue") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  theme_bw(base_size = 14) +
  labs(
    title = "C",
    x = "Catimor2 RGA count - Moka RGA count",
    y = "Number of orthogroups"
  )

ggsave(
  file.path(figdir, "04_RGA_copy_number_difference_histogram.pdf"),
  p4,
  width = 8,
  height = 5
)





library(ggpubr)
figure <- ggarrange(p1, p2, p4, ncol = 3, nrow = 1)
figure

pdf("Figure4_Orthogroup_copy_number.pdf", width = 13, height= 5)
figure
dev.off()

