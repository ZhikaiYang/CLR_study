#/project/coffea_pangenome/CLR/Catimor.5175/

# --- 1. Load your gene lists into R ---

library(data.table)
bsa_genes = fread("bsa_region_overlapping_genes_bwa_bcf_catimor.txt", header = F)

pattern1 <- "^ID=(.*?);.*$"

# The replacement "\\1" refers to the first captured group (the part in parentheses).
bsa_genes$gene_id <- gsub(pattern1, "\\1", bsa_genes$V12)

bsa_genes = bsa_genes$gene_id


r_genes <- fread("predicted_r_genes_catimor.csv", header = F)
r_genes = r_genes$V1

# --- 2. Define the numbers for the test ---
# The "universe" of all genes in the genome
N <- 66027

# The number of genes in your significant set (your "handful")
m <- length(bsa_genes) # This should be 6469

# The total number of R-genes in the genome
n <- length(r_genes)

# The number of genes in the overlap (your successful draws)
# This is the most important calculation!
q <- length(intersect(bsa_genes, r_genes))

# --- 3. Print the numbers to double-check ---
print(paste("Total genes in BSA regions (m):", m))
print(paste("Total R-genes in genome (n):", n))
print(paste("R-genes found in BSA regions (q):", q))

# Let's calculate the 4 values for our 2x2 table
# Top-left: In BSA region AND is an R-gene
val11 <- q

# Top-right: In BSA region AND is NOT an R-gene
val12 <- m - q

# Bottom-left: NOT in BSA region AND is an R-gene
val21 <- n - q

# Bottom-right: NOT in BSA region AND is NOT an R-gene
val22 <- N - m - n + q

# Create the matrix object
contingency_matrix <- matrix(c(val11, val21, val12, val22), nrow = 2)

# Add names for clarity
colnames(contingency_matrix) <- c("Is_R_Gene", "Not_R_Gene")
rownames(contingency_matrix) <- c("In_BSA_Region", "Not_In_BSA_Region")

# Print the matrix to verify it looks correct
print(contingency_matrix)

# Perform the one-sided Fisher's Exact Test for enrichment
# The 'alternative = "greater"' hypothesis is that there is an over-representation (enrichment).
test_result <- fisher.test(contingency_matrix, alternative = "greater")

# Print the full result
print(test_result)










#################################################################################

bsa_genes = fread("bsa_region_overlapping_genes_minimap2_bcf_catimor.txt", header = F)

pattern1 <- "^ID=(.*?);.*$"

# The replacement "\\1" refers to the first captured group (the part in parentheses).
bsa_genes$gene_id <- gsub(pattern1, "\\1", bsa_genes$V12)

bsa_genes = bsa_genes$gene_id


r_genes <- fread("predicted_r_genes_catimor.csv", header = F)
r_genes = r_genes$V1

# --- 2. Define the numbers for the test ---
# The "universe" of all genes in the genome
N <- 66027

# The number of genes in your significant set (your "handful")
m <- length(bsa_genes) # This should be 6469

# The total number of R-genes in the genome
n <- length(r_genes)

# The number of genes in the overlap (your successful draws)
# This is the most important calculation!
q <- length(intersect(bsa_genes, r_genes))

# --- 3. Print the numbers to double-check ---
print(paste("Total genes in BSA regions (m):", m))
print(paste("Total R-genes in genome (n):", n))
print(paste("R-genes found in BSA regions (q):", q))

# Let's calculate the 4 values for our 2x2 table
# Top-left: In BSA region AND is an R-gene
val11 <- q

# Top-right: In BSA region AND is NOT an R-gene
val12 <- m - q

# Bottom-left: NOT in BSA region AND is an R-gene
val21 <- n - q

# Bottom-right: NOT in BSA region AND is NOT an R-gene
val22 <- N - m - n + q

# Create the matrix object
contingency_matrix <- matrix(c(val11, val21, val12, val22), nrow = 2)

# Add names for clarity
colnames(contingency_matrix) <- c("Is_R_Gene", "Not_R_Gene")
rownames(contingency_matrix) <- c("In_BSA_Region", "Not_In_BSA_Region")

# Print the matrix to verify it looks correct
print(contingency_matrix)

# Perform the one-sided Fisher's Exact Test for enrichment
# The 'alternative = "greater"' hypothesis is that there is an over-representation (enrichment).
test_result <- fisher.test(contingency_matrix, alternative = "greater")

# Print the full result
print(test_result)








##################


#/project/coffea_pangenome/CLR/Mokka/


bsa_genes = fread("bsa_region_overlapping_genes_bwa_bcf_moka.txt", header = F)

pattern1 <- "^ID=(.*?);.*$"

# The replacement "\\1" refers to the first captured group (the part in parentheses).
bsa_genes$gene_id <- gsub(pattern1, "\\1", bsa_genes$V12)

bsa_genes = bsa_genes$gene_id


r_genes <- fread("predicted_r_genes_moka.csv", header = F)
r_genes = r_genes$V1

# --- 2. Define the numbers for the test ---
# The "universe" of all genes in the genome
N <- 66345

# The number of genes in your significant set (your "handful")
m <- length(bsa_genes) # This should be 6469

# The total number of R-genes in the genome
n <- length(r_genes)

# The number of genes in the overlap (your successful draws)
# This is the most important calculation!
q <- length(intersect(bsa_genes, r_genes))

# --- 3. Print the numbers to double-check ---
print(paste("Total genes in BSA regions (m):", m))
print(paste("Total R-genes in genome (n):", n))
print(paste("R-genes found in BSA regions (q):", q))

# Let's calculate the 4 values for our 2x2 table
# Top-left: In BSA region AND is an R-gene
val11 <- q

# Top-right: In BSA region AND is NOT an R-gene
val12 <- m - q

# Bottom-left: NOT in BSA region AND is an R-gene
val21 <- n - q

# Bottom-right: NOT in BSA region AND is NOT an R-gene
val22 <- N - m - n + q

# Create the matrix object
contingency_matrix <- matrix(c(val11, val21, val12, val22), nrow = 2)

# Add names for clarity
colnames(contingency_matrix) <- c("Is_R_Gene", "Not_R_Gene")
rownames(contingency_matrix) <- c("In_BSA_Region", "Not_In_BSA_Region")

# Print the matrix to verify it looks correct
print(contingency_matrix)

# Perform the one-sided Fisher's Exact Test for enrichment
# The 'alternative = "greater"' hypothesis is that there is an over-representation (enrichment).
test_result <- fisher.test(contingency_matrix, alternative = "greater")

# Print the full result
print(test_result)










#################################################################################

bsa_genes = fread("bsa_region_overlapping_genes_minimap2_bcf_moka.txt", header = F)

pattern1 <- "^ID=(.*?);.*$"

# The replacement "\\1" refers to the first captured group (the part in parentheses).
bsa_genes$gene_id <- gsub(pattern1, "\\1", bsa_genes$V12)

bsa_genes = bsa_genes$gene_id


r_genes <- fread("predicted_r_genes_moka.csv", header = F)
r_genes = r_genes$V1

# --- 2. Define the numbers for the test ---
# The "universe" of all genes in the genome
N <- 66345

# The number of genes in your significant set (your "handful")
m <- length(bsa_genes) # This should be 6469

# The total number of R-genes in the genome
n <- length(r_genes)

# The number of genes in the overlap (your successful draws)
# This is the most important calculation!
q <- length(intersect(bsa_genes, r_genes))

# --- 3. Print the numbers to double-check ---
print(paste("Total genes in BSA regions (m):", m))
print(paste("Total R-genes in genome (n):", n))
print(paste("R-genes found in BSA regions (q):", q))

# Let's calculate the 4 values for our 2x2 table
# Top-left: In BSA region AND is an R-gene
val11 <- q

# Top-right: In BSA region AND is NOT an R-gene
val12 <- m - q

# Bottom-left: NOT in BSA region AND is an R-gene
val21 <- n - q

# Bottom-right: NOT in BSA region AND is NOT an R-gene
val22 <- N - m - n + q

# Create the matrix object
contingency_matrix <- matrix(c(val11, val21, val12, val22), nrow = 2)

# Add names for clarity
colnames(contingency_matrix) <- c("Is_R_Gene", "Not_R_Gene")
rownames(contingency_matrix) <- c("In_BSA_Region", "Not_In_BSA_Region")

# Print the matrix to verify it looks correct
print(contingency_matrix)

# Perform the one-sided Fisher's Exact Test for enrichment
# The 'alternative = "greater"' hypothesis is that there is an over-representation (enrichment).
test_result <- fisher.test(contingency_matrix, alternative = "greater")

# Print the full result
print(test_result)











