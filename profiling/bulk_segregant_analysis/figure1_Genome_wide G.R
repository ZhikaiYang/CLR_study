#/project/coffea_pangenome/CLR/QTLseqr


library(tidyverse)
library(scales)
library(data.table)


df_filt_bwa_bcf_catimor = fread("df_filt_bwa_bcf_catimor.txt",header = T, data.table = F)
df_filt_minimap2_bcf_catimor = fread("df_filt_minimap2_bcf_catimor.txt",header = T, data.table = F)

df_filt_bwa_bcf_moka = fread("df_filt_bwa_bcf_moka.txt",header = T, data.table = F)
df_filt_minimap2_bcf_moka = fread("df_filt_minimap2_bcf_moka.txt",header = T, data.table = F)


# ============================================================
# 1. User settings
# ============================================================

gprime_threshold <- 5

# Optional: position of Car07C0316 in Catimor2 reference
# From your notes: Car07C0316 : Chr07C 6083695 - 6088771
car_gene_chr <- "Chr07C"
car_gene_start <- 6083695
car_gene_end   <- 6088771
car_gene_mid   <- mean(c(car_gene_start, car_gene_end))

# Set TRUE if you want to mark Car07C0316 position.
# This coordinate is exact for Catimor2 reference but only approximate
# for Moka-reference panels unless lifted over.
show_car_gene <- TRUE

# Chromosome order
chr_order <- c(
  sprintf("Chr%02dC", 1:11),
  sprintf("Chr%02dE", 1:11)
)

# Optional gap between chromosomes in bp for cumulative plotting
chr_gap <- 1e6


# ============================================================
# 2. Helper function to prepare each BSA dataframe
# ============================================================

prepare_bsa_df <- function(df, analysis_name, reference_name) {
  df %>%
    mutate(
      analysis = analysis_name,
      reference = reference_name,
      CHROM = as.character(CHROM),
      POS = as.numeric(POS),
      Gprime = as.numeric(Gprime)
    ) %>%
    filter(
      CHROM %in% chr_order,
      !is.na(POS),
      !is.na(Gprime)
    ) %>%
    select(analysis, reference, CHROM, POS, Gprime)
}


# ============================================================
# 3. Combine the four BSA outputs
# ============================================================

bsa_all <- bind_rows(
  prepare_bsa_df(
    df_filt_bwa_bcf_catimor,
    analysis_name = "BWA + BCFtools, Catimor2 reference",
    reference_name = "Catimor2"
  ),
  prepare_bsa_df(
    df_filt_minimap2_bcf_catimor,
    analysis_name = "minimap2 + BCFtools, Catimor2 reference",
    reference_name = "Catimor2"
  ),
  prepare_bsa_df(
    df_filt_bwa_bcf_moka,
    analysis_name = "BWA + BCFtools, Moka reference",
    reference_name = "Moka"
  ),
  prepare_bsa_df(
    df_filt_minimap2_bcf_moka,
    analysis_name = "minimap2 + BCFtools, Moka reference",
    reference_name = "Moka"
  )
)

# Make analysis order explicit
analysis_order <- c(
  "BWA + BCFtools, Catimor2 reference",
  "minimap2 + BCFtools, Catimor2 reference",
  "BWA + BCFtools, Moka reference",
  "minimap2 + BCFtools, Moka reference"
)

bsa_all <- bsa_all %>%
  mutate(
    CHROM = factor(CHROM, levels = chr_order),
    analysis = factor(analysis, levels = analysis_order)
  )


# ============================================================
# 4. Calculate chromosome offsets for cumulative genome position
# ============================================================
# Because Catimor2 and Moka coordinates are not exactly identical,
# we use the maximum observed POS per chromosome across all four
# dataframes as an approximate chromosome length for plotting.

chr_info <- bsa_all %>%
  group_by(CHROM) %>%
  summarise(chr_len = max(POS, na.rm = TRUE), .groups = "drop") %>%
  complete(
    CHROM = factor(chr_order, levels = chr_order),
    fill = list(chr_len = 0)
  ) %>%
  arrange(CHROM) %>%
  mutate(
    chr_len_gap = chr_len + chr_gap,
    chr_start = lag(cumsum(chr_len_gap), default = 0),
    chr_end = chr_start + chr_len,
    chr_center = chr_start + chr_len / 2
  )

# Add cumulative position
bsa_plot_df <- bsa_all %>%
  left_join(chr_info %>% select(CHROM, chr_start), by = "CHROM") %>%
  mutate(
    genome_pos = POS + chr_start,
    above_threshold = Gprime >= gprime_threshold
  )

# ============================================================
# 5. Optional: thin data if the figure is too large
# ============================================================

use_binned_data <- TRUE
bin_size <- 100000  # 100 kb

if (use_binned_data) {
  bsa_plot_df2 <- bsa_plot_df %>%
    mutate(
      bin = floor(POS / bin_size) * bin_size
    ) %>%
    group_by(analysis, reference, CHROM, bin) %>%
    summarise(
      POS = first(bin) + bin_size / 2,
      Gprime = max(Gprime, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    left_join(chr_info %>% select(CHROM, chr_start), by = "CHROM") %>%
    mutate(
      genome_pos = POS + chr_start,
      above_threshold = Gprime >= gprime_threshold
    )
} else {
  bsa_plot_df2 <- bsa_plot_df
}
# ============================================================
# 6. Prepare background chromosome rectangles
# ============================================================

chr_background <- chr_info %>%
  mutate(
    is_chr07c = CHROM == "Chr07C",
    shade_group = as.numeric(CHROM) %% 2
  )

# Chr07C region for highlighting
chr07c_rect <- chr_background %>%
  filter(CHROM == "Chr07C")

# Optional Car07C0316 midpoint cumulative coordinate
car_gene_df <- tibble(
  CHROM = factor(car_gene_chr, levels = chr_order),
  POS = car_gene_mid
) %>%
  left_join(chr_info %>% select(CHROM, chr_start), by = "CHROM") %>%
  mutate(
    genome_pos = POS + chr_start
  )


# ============================================================
# 7. Determine y-axis range
# ============================================================

y_max <- ceiling(max(bsa_plot_df2$Gprime, na.rm = TRUE))
y_max <- max(y_max, gprime_threshold + 1)


# ============================================================
# 8. Make the figure
# ============================================================

p_gprime <- ggplot() +
  
  # Alternating chromosome background
  geom_rect(
    data = chr_background,
    aes(
      xmin = chr_start,
      xmax = chr_end,
      ymin = -Inf,
      ymax = Inf,
      fill = factor(shade_group)
    ),
    alpha = 0.08,
    inherit.aes = FALSE
  ) +
  
  # Highlight Chr07C background
  geom_rect(
    data = chr07c_rect,
    aes(
      xmin = chr_start,
      xmax = chr_end,
      ymin = -Inf,
      ymax = Inf
    ),
    fill = "gold",
    alpha = 0.18,
    inherit.aes = FALSE
  ) +
  
  # Gprime profile
  geom_line(
    data = bsa_plot_df2,
    aes(
      x = genome_pos,
      y = Gprime,
      group = interaction(analysis, CHROM)
    ),
    color = "black",
    linewidth = 0.25
  ) +
  
  # Points above threshold
  geom_point(
    data = bsa_plot_df2 %>% filter(Gprime >= gprime_threshold),
    aes(
      x = genome_pos,
      y = Gprime
    ),
    color = "firebrick",
    size = 0.35,
    alpha = 0.8
  ) +
  
  # Red threshold line
  geom_hline(
    yintercept = gprime_threshold,
    color = "red",
    linewidth = 0.4,
    linetype = "dashed"
  ) +
  
  # Optional Car07C0316 position
  {
    if (show_car_gene) {
      geom_vline(
        data = car_gene_df,
        aes(xintercept = genome_pos),
        color = "blue",
        linewidth = 0.35,
        linetype = "dotted"
      )
    }
  } +
  
  # Four stacked panels
  facet_grid(
    rows = vars(analysis),
    scales = "fixed"
  ) +
  
  scale_x_continuous(
    breaks = chr_info$chr_center,
    labels = as.character(chr_info$CHROM),
    expand = expansion(mult = c(0.002, 0.002))
  ) +
  
  scale_y_continuous(
    limits = c(0, y_max),
    expand = expansion(mult = c(0, 0.05))
  ) +
  
  scale_fill_manual(
    values = c("0" = "white", "1" = "grey70"),
    guide = "none"
  ) +
  
  labs(
    title = "Genome-wide G\u2032 profiles from four BSA analyses",
    subtitle = paste0(
      "Red dashed line indicates G\u2032 = ", gprime_threshold,
      "; yellow shading highlights Chr07C",
      ifelse(show_car_gene, "; blue dotted line marks Car07C0316 midpoint", "")
    ),
    x = "Chromosome",
    y = "G\u2032"
  ) +
  
  theme_bw(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(size = 9),
    strip.text.y = element_text(angle = 0, face = "bold", size = 8),
    axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1, size = 7),
    axis.text.y = element_text(size = 7),
    axis.title = element_text(size = 10),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    panel.grid.minor.y = element_blank(),
    legend.position = "none"
  )

p_gprime

ggsave(
  filename = "Figure1_BSA_Gprime_four_analyses.pdf",
  plot = p_gprime,
  width = 11,
  height = 7.5,
  units = "in"
)

ggsave(
  filename = "Figure1_BSA_Gprime_four_analyses.png",
  plot = p_gprime,
  width = 11,
  height = 7.5,
  units = "in",
  dpi = 600
)