#/project/coffea_pangenome/CLR/

library(data.table)

genes_in_qtl_bwa_bcf_catimor = fread("./Catimor.5175/genes_in_qtl_des_bwa_bcf_catimor.txt", header = T, quote = "")
#high_confidence_candidates_bwa_bcf_catimor = fread("./Catimor.5175/high_confidence_candidates_des_bwa_bcf_catimor.txt", header = T)

genes_in_qtl_minimap2_bcf_catimor = fread("./Catimor.5175/genes_in_qtl_des_minimap2_bcf_catimor.txt", header = T, quote = "")
#high_confidence_candidates_minimap2_bcf_catimor = fread("./Catimor.5175/high_confidence_candidates_des_minimap2_bcf_catimor.txt", header = T)

catimor_gene = unique(c(genes_in_qtl_bwa_bcf_catimor$gene_id, genes_in_qtl_minimap2_bcf_catimor$gene_id))
core_gene_catimor = intersect(genes_in_qtl_bwa_bcf_catimor$gene_id, genes_in_qtl_minimap2_bcf_catimor$gene_id)


genes_in_qtl_bwa_bcf_moka = fread("./Moka/genes_in_qtl_des_bwa_bcf_moka.txt", header = T)
#high_confidence_candidates_bwa_bcf_moka = fread("./Moka/high_confidence_candidates_des_bwa_bcf_moka.txt", header = T)

genes_in_qtl_minimap2_bcf_moka = fread("./Moka/genes_in_qtl_des_minimap2_bcf_moka.txt", header = T)
#high_confidence_candidates_minimap2_bcf_moka = fread("./Moka/high_confidence_candidates_des_minimap2_bcf_moka.txt", header = T)

moka_gene = unique(c(genes_in_qtl_bwa_bcf_moka$gene_id, genes_in_qtl_minimap2_bcf_moka$gene_id))
core_gene_moka = intersect(genes_in_qtl_bwa_bcf_moka$gene_id, genes_in_qtl_minimap2_bcf_moka$gene_id)



####

# Make sure dplyr is loaded
library(dplyr)

# --- Step 1: Define the Prioritization Function ---

# This function takes one of your 'genes_in_qtl' data frames as input.
# It calculates the Arabidopsis hit counts *only from the data within that frame*.
# Then, it adds this count as a new column and sorts the data.
prioritize_candidates <- function(genes_in_qtl_df) {
  
  # Calculate the repeat count for each Arabidopsis locus.
  locus_counts <- genes_in_qtl_df %>%
    # --- THIS IS THE CRITICAL FIX ---
    # First, filter out rows where the 'locus' is an empty string or NA.
    filter(!is.na(locus) & locus != "") %>%
    
    # Now, proceed with the original logic on the cleaned data.
    distinct(gene_id, locus) %>%
    count(locus, name = "arabidopsis_hit_count")
  
  # Join the repeat count back to the original data frame for this analysis.
  # Genes with no hit (locus == "") will get an NA in the new column.
  df_with_counts <- left_join(genes_in_qtl_df, locus_counts, by = "locus") %>%
    # Replace the NA values in the count column with 0 for cleaner sorting.
    mutate(arabidopsis_hit_count = ifelse(is.na(arabidopsis_hit_count), 0, arabidopsis_hit_count))
  
  # Create the final sorted list of high-confidence candidates.
  final_prioritized_list <- df_with_counts %>%
    arrange(
      # 1. Sort by the highest impact level first.
      desc(maxGprime),
      
      # 2. Sort by the Arabidopsis hit count (descending).
      highest_impact,
      
      # 3. As a tie-breaker, sort by QTL significance (descending).
      desc(arabidopsis_hit_count)
    ) %>%
    
    # Keep only the unique coffee genes to get a clean, non-redundant list.
    distinct(gene_id, .keep_all = TRUE)
  
  # Return the final, prioritized data frame.
  return(final_prioritized_list)
}


# --- Step 2: Apply the Function to Each of Your Four Data Frames ---

# Let's assume your four data frames are already loaded as:
# - genes_in_qtl_bwa_bcf_catimor
# - genes_in_qtl_minimap2_bcf_catimor
# - genes_in_qtl_bwa_bcf_moka
# - genes_in_qtl_minimap2_bcf_moka

# Before running, let's ensure the 'highest_impact' column is an ordered factor
# This is crucial for the sorting to work correctly.
impact_order <- c("HIGH", "MODERATE", "LOW", "MODIFIER")

genes_in_qtl_bwa_bcf_catimor$highest_impact <- factor(genes_in_qtl_bwa_bcf_catimor$highest_impact, levels = impact_order, ordered = TRUE)
genes_in_qtl_minimap2_bcf_catimor$highest_impact <- factor(genes_in_qtl_minimap2_bcf_catimor$highest_impact, levels = impact_order, ordered = TRUE)
genes_in_qtl_bwa_bcf_moka$highest_impact <- factor(genes_in_qtl_bwa_bcf_moka$highest_impact, levels = impact_order, ordered = TRUE)
genes_in_qtl_minimap2_bcf_moka$highest_impact <- factor(genes_in_qtl_minimap2_bcf_moka$highest_impact, levels = impact_order, ordered = TRUE)


# Now, create a separate prioritized list for each analysis
genes_in_qtl_bwa_bcf_catimor <- prioritize_candidates(genes_in_qtl_bwa_bcf_catimor)
genes_in_qtl_minimap2_bcf_catimor <- prioritize_candidates(genes_in_qtl_minimap2_bcf_catimor)
genes_in_qtl_bwa_bcf_moka <- prioritize_candidates(genes_in_qtl_bwa_bcf_moka)
genes_in_qtl_minimap2_bcf_moka <- prioritize_candidates(genes_in_qtl_minimap2_bcf_moka)

# Make sure you have the necessary packages installed and loaded
# install.packages("dplyr")
# install.packages("ggplot2")
library(dplyr)
library(ggplot2)

# Combine the 'arabidopsis_hit_count' from each data frame into one.
# We'll also add a new column to identify which pipeline each count came from.
combined_hit_counts <- bind_rows(
  list(
    "BWA + Catimor"      = genes_in_qtl_bwa_bcf_catimor,
    "Minimap2 + Catimor" = genes_in_qtl_minimap2_bcf_catimor,
    "BWA + Moka"         = genes_in_qtl_bwa_bcf_moka,
    "Minimap2 + Moka"    = genes_in_qtl_minimap2_bcf_moka
  ),
  .id = "pipeline"  # This creates a new column named 'pipeline' from the list names
) %>%
  # We only need the pipeline and the hit count for this plot
  select(pipeline, arabidopsis_hit_count)

# View the first few rows of your new combined data frame
head(combined_hit_counts)

ggplot(combined_hit_counts, aes(x = arabidopsis_hit_count)) +
  # Create the histogram bars.
  # Experiment with the `binwidth` to get the best look for your data!
  geom_histogram(binwidth = 1, fill = "#0073C2FF", color = "white") +
  
  # This is the key step: create a separate plot for each pipeline
  facet_wrap(~ pipeline, scales = "free_y") +
  
  # Add titles and labels for clarity
  labs(
    title = "Distribution of Arabidopsis Homolog Counts in Candidate Genes",
    subtitle = "Comparison across four analysis pipelines",
    x = "Number of Coffee Genes per Arabidopsis Homolog (Hit Count)",
    y = "Frequency"
  ) +
  
  # Use a clean theme
  theme_light() +
  theme(plot.title = element_text(hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5))




##
ggplot(combined_hit_counts, aes(x = arabidopsis_hit_count, fill = pipeline, color = pipeline)) +
  # Create the density plots. `alpha` makes them semi-transparent.
  geom_density(alpha = 0.5) +
  
  # Add titles and labels
  labs(
    title = "Distribution of Arabidopsis Homolog Counts in Candidate Genes",
    subtitle = "Comparison across four analysis pipelines",
    x = "Number of Coffee Genes per Arabidopsis Homolog (Hit Count)",
    y = "Density",
    fill = "Pipeline",
    color = "Pipeline"
  ) +
  
  # Use a clean theme and position the legend
  theme_minimal() +
  theme(
    legend.position = "bottom",
    plot.title = element_text(hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5)
  )



####
#if predicted as R gene

r_genes_catimor <- fread("Catimor.5175/predicted_r_genes_catimor.csv", header = F)
r_genes_catimor = r_genes_catimor$V1

###############################################################################################
#draw r genes dis on genome
library(ggplot2)
library(dplyr)


# --- Step 2: Extract chromosome names and count the genes ---

# Convert the vector into a data frame for easier handling
gene_df <- data.frame(gene_id = r_genes_catimor)

# Extract the chromosome part (e.g., "01C" from "Car01C1525") and count
# The substr() function extracts a part of a string. Here, from character 4 to 6.
gene_counts <- gene_df %>%
  mutate(Chromosome = paste0("Chr", substr(gene_id, 4, 6))) %>%
  count(Chromosome, name = "GeneCount")

# View the resulting counts
print(gene_counts)

gene_counts = gene_counts[1:22,]

# --- Step 3: Prepare for plotting by ordering the chromosomes correctly ---

# By default, R will sort alphabetically (e.g., Chr01C, Chr10C, Chr02C), which is wrong.
# We need to create an ordered factor to ensure the plot is in the correct genomic order.

# Define the correct order of your chromosomes
correct_chr_order <- c(
  "Chr01C", "Chr01E", "Chr02C", "Chr02E", "Chr03C", "Chr03E",
  "Chr04C", "Chr04E", "Chr05C", "Chr05E", "Chr06C", "Chr06E",
  "Chr07C", "Chr07E", "Chr08C", "Chr08E", "Chr09C", "Chr09E",
  "Chr10C", "Chr10E", "Chr11C", "Chr11E"
)

# Apply this custom order to the 'Chromosome' column in our counts data frame
gene_counts$Chromosome <- factor(gene_counts$Chromosome, 
                                 levels = correct_chr_order, 
                                 ordered = TRUE)


# --- Step 4: Create the final, publication-quality bar chart ---

ggplot(gene_counts, aes(x = Chromosome, y = GeneCount)) +
  # Create the bars. geom_col() is used when you have both x and y values.
  geom_col(fill = "steelblue", width = 0.7) +
  
  # Add the count as a text label on top of each bar for clarity
  geom_text(aes(label = GeneCount), vjust = -0.5, color = "black", size = 3.5) +
  
  # Add titles and clear axis labels
  labs(
    title = "Number of R-Genes per Chromosome in Catimor",
    x = "Chromosome",
    y = "Number of Genes"
  ) +
  
  # Use a clean theme and adjust text elements
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    # Rotate the x-axis labels if they overlap
    axis.text.x = element_text(angle = 45, hjust = 1)
  )
###################################################################

r_genes_moka <- fread("Moka/predicted_r_genes_moka.csv", header = F)
r_genes_moka = r_genes_moka$V1


############################################

library(ggplot2)
library(tidyr)
library(dplyr)

# Data from the two plots
df <- data.frame(
  Chromosome = c(
    "Chr01C","Chr01E","Chr02C","Chr02E","Chr03C","Chr03E",
    "Chr04C","Chr04E","Chr05C","Chr05E","Chr06C","Chr06E",
    "Chr07C","Chr07E","Chr08C","Chr08E","Chr09C","Chr09E",
    "Chr10C","Chr10E","Chr11C","Chr11E"
  ),
  Catimor2 = c(
    60, 59, 29, 36, 102, 105,
    20, 26, 41, 46, 24, 17,
    50, 53, 90, 74, 11, 9,
    13, 9, 48, 64
  ),
  Moka = c(
    62, 57, 28, 38, 88, 85,
    31, 34, 51, 63, 27, 20,
    49, 51, 63, 75, 8, 8,
    24, 19, 82, 104
  )
)

# Convert to long format
df_long <- df %>%
  pivot_longer(
    cols = c(Catimor2, Moka),
    names_to = "Variety",
    values_to = "Number_of_Genes"
  )

# Combined grouped bar plot
p_rga_chr_distribution = ggplot(df_long, aes(x = Chromosome, y = Number_of_Genes, fill = Variety)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(
    aes(label = Number_of_Genes),
    position = position_dodge(width = 0.8),
    vjust = -0.3,
    size = 3
  ) +
  scale_fill_manual(values = c("Catimor2" = "steelblue", "Moka" = "orange")) +
  labs(
    title = "Number of R-Genes per Chromosome in Catimor2 and Moka",
    x = "Chromosome",
    y = "Number of Genes",
    fill = "Genotype"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )


pdf("Figure_RGA_chromosome_distribution.pdf", width = 9, height= 5)
p_rga_chr_distribution
dev.off()



###########################################

##check if R genes on CHr7c all on QTL regions

gene_df_catimor <- data.frame(gene_id = r_genes_catimor)
gene_df_catimor$Chromosome = paste0("Chr", substr(gene_df_catimor$gene_id, 4, 6))

qtl_gene_catimor = data.frame(gene_id = core_gene_catimor)
qtl_gene_catimor$Chromosome = paste0("Chr", substr(qtl_gene_catimor$gene_id, 4, 6))

R_gene_in_QTL_Chr07C = unique(intersect(gene_df_catimor$gene_id[which(gene_df_catimor$Chromosome == "Chr07C")], qtl_gene_catimor$gene_id[which(qtl_gene_catimor$Chromosome == "Chr07C")]))
length(which(gene_df_catimor$Chromosome == "Chr07C")) # num of R genes on Chr07C: 50 
length(which(qtl_gene_catimor$Chromosome == "Chr07C")) # num of genes in QTL of Chr07C : 847




###



gene_df_moka <- data.frame(gene_id = r_genes_moka)
gene_df_moka$Chromosome = paste0("Chr", substr(gene_df_moka$gene_id, 4, 6))

qtl_gene_moka = data.frame(gene_id = core_gene_moka)
qtl_gene_moka$Chromosome = paste0("Chr", substr(qtl_gene_moka$gene_id, 4, 6))

R_gene_in_QTL_Chr07C_moka = unique(intersect(gene_df_moka$gene_id[which(gene_df_moka$Chromosome == "Chr07C")], qtl_gene_moka$gene_id[which(qtl_gene_moka$Chromosome == "Chr07C")]))
length(which(gene_df_moka$Chromosome == "Chr07C")) # num of R genes on Chr07C: 49 
length(which(qtl_gene_moka$Chromosome == "Chr07C")) # num of genes in QTL of Chr07C : 690

###########################################






genes_in_qtl_bwa_bcf_catimor$r_gene = (genes_in_qtl_bwa_bcf_catimor$gene_id %in% r_genes_catimor)
genes_in_qtl_minimap2_bcf_catimor$r_gene = (genes_in_qtl_minimap2_bcf_catimor$gene_id %in% r_genes_catimor)
sum(genes_in_qtl_bwa_bcf_catimor$r_gene) #98/997
sum(genes_in_qtl_minimap2_bcf_catimor$r_gene) #102/997

genes_in_qtl_bwa_bcf_moka$r_gene = (genes_in_qtl_bwa_bcf_moka$gene_id %in% r_genes_moka)
genes_in_qtl_minimap2_bcf_moka$r_gene = (genes_in_qtl_minimap2_bcf_moka$gene_id %in% r_genes_moka)
sum(genes_in_qtl_bwa_bcf_moka$r_gene) #31/1068
sum(genes_in_qtl_minimap2_bcf_moka$r_gene) #30/1068

####
ID_DE_Introgress = fread("QTLseqr/ID_DE_Introgress.txt",header = T)

genes_in_qtl_bwa_bcf_catimor$DE = (genes_in_qtl_bwa_bcf_catimor$gene_id %in% ID_DE_Introgress$Query_ID[which((ID_DE_Introgress$DE == TRUE)&(ID_DE_Introgress$ref == "catimor"))])
genes_in_qtl_minimap2_bcf_catimor$DE = (genes_in_qtl_minimap2_bcf_catimor$gene_id %in% ID_DE_Introgress$Query_ID[which((ID_DE_Introgress$DE == TRUE)&(ID_DE_Introgress$ref == "catimor"))])
sum(genes_in_qtl_bwa_bcf_catimor$DE) #215
sum(genes_in_qtl_minimap2_bcf_catimor$DE) #237

genes_in_qtl_bwa_bcf_moka$DE = (genes_in_qtl_bwa_bcf_moka$gene_id %in% ID_DE_Introgress$Query_ID[which((ID_DE_Introgress$DE == TRUE)&(ID_DE_Introgress$ref == "moka"))])
genes_in_qtl_minimap2_bcf_moka$DE = (genes_in_qtl_minimap2_bcf_moka$gene_id %in% ID_DE_Introgress$Query_ID[which((ID_DE_Introgress$DE == TRUE)&(ID_DE_Introgress$ref == "moka"))])
sum(genes_in_qtl_bwa_bcf_moka$DE) #85
sum(genes_in_qtl_minimap2_bcf_moka$DE) #67

genes_in_qtl_bwa_bcf_catimor$Introgressed = (genes_in_qtl_bwa_bcf_catimor$gene_id %in% ID_DE_Introgress$Query_ID[which((ID_DE_Introgress$Introgressed == TRUE)&(ID_DE_Introgress$ref == "catimor"))])
genes_in_qtl_minimap2_bcf_catimor$Introgressed = (genes_in_qtl_minimap2_bcf_catimor$gene_id %in% ID_DE_Introgress$Query_ID[which((ID_DE_Introgress$Introgressed == TRUE)&(ID_DE_Introgress$ref == "catimor"))])
sum(genes_in_qtl_bwa_bcf_catimor$Introgressed) #39
sum(genes_in_qtl_minimap2_bcf_catimor$Introgressed) #50

genes_in_qtl_bwa_bcf_moka$Introgressed = (genes_in_qtl_bwa_bcf_moka$gene_id %in% ID_DE_Introgress$Query_ID[which((ID_DE_Introgress$Introgressed == TRUE)&(ID_DE_Introgress$ref == "moka"))])
genes_in_qtl_minimap2_bcf_moka$Introgressed = (genes_in_qtl_minimap2_bcf_moka$gene_id %in% ID_DE_Introgress$Query_ID[which((ID_DE_Introgress$Introgressed == TRUE)&(ID_DE_Introgress$ref == "moka"))])
sum(genes_in_qtl_bwa_bcf_moka$Introgressed) #18
sum(genes_in_qtl_minimap2_bcf_moka$Introgressed) #15


####

moka_gene = unique(c(genes_in_qtl_bwa_bcf_moka$gene_id, genes_in_qtl_minimap2_bcf_moka$gene_id))
core_gene_moka = intersect(genes_in_qtl_bwa_bcf_moka$gene_id, genes_in_qtl_minimap2_bcf_moka$gene_id)

fwrite(as.data.frame(core_gene_moka), "Moka_BSA_QTL_gene_ids.txt",  sep = "\t", quote = F, row.names = F, col.names = F)
fwrite(as.data.frame(core_gene_catimor), "Catimor2_BSA_QTL_gene_ids.txt",  sep = "\t", quote = F, row.names = F, col.names = F)


best_syntenic_hit = fread("Catimor.5175/best_syntenic_hits_corrected.tsv", header = T)



best_syntenic_hit = best_syntenic_hit[which(best_syntenic_hit$q_gene %in% catimor_gene),]
length(unique(best_syntenic_hit$q_gene))
length(unique(best_syntenic_hit$s_gene))
moka_gene_matched = moka_gene[which(moka_gene %in% unique(best_syntenic_hit$s_gene))]

best_syntenic_hit_matched = best_syntenic_hit[which(best_syntenic_hit$s_gene %in% moka_gene_matched),]
length(unique(best_syntenic_hit_matched$q_gene))
length(unique(best_syntenic_hit_matched$s_gene))
genes_in_qtl = merge(best_syntenic_hit_matched, genes_in_qtl_bwa_bcf_catimor, by.x = "q_gene", by.y = "gene_id", all.x = T)
length(which(genes_in_qtl$r_gene == TRUE))#30
fwrite(genes_in_qtl, "core_genes_in_qtl.txt",  sep = "\t", quote = F, row.names = F, col.names = T)

genes_in_qtl = genes_in_qtl[,-c(2:4,6:8)]

genes_in_qtl <- genes_in_qtl %>%
  arrange(
    # Priority 1: Sort by highest_impact. Because it's an ordered factor,
    # R will automatically sort it from HIGH down to MODIFIER.
    desc(maxGprime),
    
    # Priority 2: For genes with the same impact, sort by maxGprime descending.
    highest_impact,
    
    # Priority 3: For genes with the same impact and G' value, sort by
    # the arabidopsis_hit_count descending.
    desc(arabidopsis_hit_count)
  )



gene_of_notice = fread("gene_of_notice.txt",header = F)$V1
genes_in_qtl_notice = genes_in_qtl[which(genes_in_qtl$s_gene %in% unique(genes_in_qtl$s_gene[which(genes_in_qtl$q_gene %in% gene_of_notice)])),]


catimor_only_gene = catimor_gene[-which(catimor_gene %in% best_syntenic_hit$q_gene)]
genes_in_qtl_bwa_bcf_catimor_only = genes_in_qtl_bwa_bcf_catimor[which(genes_in_qtl_bwa_bcf_catimor$gene_id %in% catimor_only_gene),]
genes_in_qtl_minimap2_bcf_catimor_only = genes_in_qtl_minimap2_bcf_catimor[which(genes_in_qtl_minimap2_bcf_catimor$gene_id %in% catimor_only_gene),]
fwrite(genes_in_qtl_bwa_bcf_catimor_only, "genes_in_qtl_bwa_bcf_catimor_only.txt",  sep = "\t", quote = F, row.names = F, col.names = T)
fwrite(genes_in_qtl_minimap2_bcf_catimor_only, "genes_in_qtl_minimap2_bcf_catimor_only.txt",  sep = "\t", quote = F, row.names = F, col.names = T)

######################################

# Make sure the dplyr package is installed and loaded.
# install.packages("dplyr")
library(dplyr)
library(tidyr)
# Let's assume your four data frames are already loaded and prioritized:
# - genes_in_qtl_bwa_bcf_catimor
# - genes_in_qtl_minimap2_bcf_catimor
# - genes_in_qtl_bwa_bcf_moka
# - genes_in_qtl_minimap2_bcf_moka

# And that you have your Arabidopsis annotation table, let's call it 'at_gene_description'
# with columns 'Locus', 'Description', and 'Other Name(Type)'


# --- Step 1: Create a summary table for each analysis ---
# We need to get a unique list of loci and their hit counts from each dataframe.

# Summary for bwa_catimor
summary_bwa_catimor <- genes_in_qtl_bwa_bcf_catimor %>%
  filter(!is.na(locus) & locus != "") %>%
  distinct(locus, arabidopsis_hit_count) %>%
  rename(count_bwa_catimor = arabidopsis_hit_count)

# Summary for minimap2_catimor
summary_minimap2_catimor <- genes_in_qtl_minimap2_bcf_catimor %>%
  filter(!is.na(locus) & locus != "") %>%
  distinct(locus, arabidopsis_hit_count) %>%
  rename(count_minimap2_catimor = arabidopsis_hit_count)

# Summary for bwa_moka
summary_bwa_moka <- genes_in_qtl_bwa_bcf_moka %>%
  filter(!is.na(locus) & locus != "") %>%
  distinct(locus, arabidopsis_hit_count) %>%
  rename(count_bwa_moka = arabidopsis_hit_count)

# Summary for minimap2_moka
summary_minimap2_moka <- genes_in_qtl_minimap2_bcf_moka %>%
  filter(!is.na(locus) & locus != "") %>%
  distinct(locus, arabidopsis_hit_count) %>%
  rename(count_minimap2_moka = arabidopsis_hit_count)


# --- Step 2: Get a master list of all unique Arabidopsis loci ---
all_loci <- Reduce(union, list(
  summary_bwa_catimor$locus,
  summary_minimap2_catimor$locus,
  summary_bwa_moka$locus,
  summary_minimap2_moka$locus
))

# Create a base data frame from this master list
arabidopsis_summary_df <- data.frame(locus = all_loci)
at_gene_description1 <- fread("Catimor.5175/gene_results_bwa_bcf_catimor.tsv", header = TRUE, quote = "")
at_gene_description2 <- fread("Catimor.5175/gene_results_minimap2_bcf_catimor.tsv", header = TRUE, quote = "")
at_gene_description3 <- fread("Moka/gene_results_bwa_bcf_moka_2026-04-21.tsv", header = TRUE, quote = "")
at_gene_description4 <- fread("Moka/gene_results_minimap2_bcf_moka_2026-04-21.tsv", header = TRUE, quote = "")
at_gene_description = rbind(at_gene_description1, at_gene_description2,at_gene_description3, at_gene_description4)
at_gene_description = at_gene_description[!duplicated(at_gene_description),]
# --- Step 3: Join all the information together ---

# First, join the gene descriptions from your TAIR annotation file.
# Make sure the column name matches (e.g., 'Locus' or 'locus').
# We'll assume the column in at_gene_description is named 'Locus'.
at_annotations <- at_gene_description %>%
  select(Locus, `Gene Type`, Description, `Other Name(Type)`, Keywords) %>%
  rename(locus = Locus)

arabidopsis_summary_df <- left_join(arabidopsis_summary_df, at_annotations, by = "locus")

# Now, join the counts from each of the four analyses
arabidopsis_summary_df <- arabidopsis_summary_df %>%
  left_join(summary_bwa_catimor, by = "locus") %>%
  left_join(summary_minimap2_catimor, by = "locus") %>%
  left_join(summary_bwa_moka, by = "locus") %>%
  left_join(summary_minimap2_moka, by = "locus")


# --- Step 4: Clean up the final data frame ---

# Replace NA values with 0 in the count columns
arabidopsis_summary_df <- arabidopsis_summary_df %>%
  mutate(
    across(starts_with("count_"), ~replace_na(., 0))
  )

# Optional: Create a total hit count column and sort by it
arabidopsis_summary_df <- arabidopsis_summary_df %>%
  mutate(
    total_hit_count = count_bwa_catimor + count_minimap2_catimor + count_bwa_moka + count_minimap2_moka
  ) %>%
  arrange(desc(total_hit_count))


# --- Step 5: View your final summary table ---
head(arabidopsis_summary_df)

fwrite(arabidopsis_summary_df, "arabidopsis_summary_df.txt",  sep = "\t", quote = F, row.names = F, col.names = T)


