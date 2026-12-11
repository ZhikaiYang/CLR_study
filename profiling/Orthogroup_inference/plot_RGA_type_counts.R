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
