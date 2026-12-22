[![License: GPL v3](https://img.shields.io/badge/License-GPL%20v3-blue.svg)](http://www.gnu.org/licenses/gpl-3.0)

# Coffee leaf rust resistance R-gene analysis

This repository contains code used for the coffee leaf rust resistance R-gene analysis in Catimor2 and Moka.

The main analyses include:

- bulked segregant analysis, BSA;
- parental genome comparison using SyRI;
- variant-effect annotation using SnpEff;
- candidate gene prioritization;
- PCR marker discovery and primer design;
- RGA enrichment analysis;
- orthogroup inference;
- synteny and Ka/Ks analysis.

Most analysis scripts are in the `profiling/` folder.

---

## Data

### Supplementary data

The repository includes a supplementary data folder:

```text
data/supplementary/
```
## Supplementary table descriptions

### Supplementary Table Sx. Common QTL regions in Catimor2-reference BSA analyses

File:

```text
common_QTL_regions_bwa_vs_minimap2_catimor.csv
```

This table reports overlapping BSA QTL intervals detected by the two Catimor2-reference analyses: `bwa_bcf_catimor` and `minimap2_bcf_catimor`. Each row represents one pairwise overlap between a QTL interval from the BWA+BCFtools Catimor2 analysis and a QTL interval from the minimap2+BCFtools Catimor2 analysis. This table was used to identify Catimor2-reference QTL regions that were robust to mapping strategy.

The major shared Chr07C interval in the Catimor2-reference analyses spans:

```text
Chr07C:125,308-25,493,069
```

This interval showed strong support in both BSA pipelines, with maximum G' values of 22.77 and 22.31.

#### Column descriptions

| Column | Description |
|---|---|
| `CHROM` | Chromosome or scaffold containing the overlapping QTL interval. |
| `overlap_start` | Start coordinate of the shared interval between the two QTLs. |
| `overlap_end` | End coordinate of the shared interval between the two QTLs. |
| `overlap_length` | Length of the shared interval in base pairs. |
| `method1` | Name of the first BSA method, usually `bwa_bcf_catimor`. |
| `qtl1` | QTL number from method1. |
| `qtl1_id` | Unique QTL ID from method1. |
| `qtl1_start` | Start coordinate of the method1 QTL interval. |
| `qtl1_end` | End coordinate of the method1 QTL interval. |
| `qtl1_length` | Length of the method1 QTL interval. |
| `qtl1_nSNPs` | Number of SNPs in the method1 QTL interval. |
| `qtl1_maxGprime` | Maximum G' value in the method1 QTL interval. |
| `qtl1_posMaxGprime` | Position of the maximum G' value in the method1 QTL interval. |
| `qtl1_peakDeltaSNP` | Peak delta SNP-index value in the method1 QTL interval. |
| `qtl1_posPeakDeltaSNP` | Position of the peak delta SNP-index value in the method1 QTL interval. |
| `method2` | Name of the second BSA method, usually `minimap2_bcf_catimor`. |
| `qtl2` | QTL number from method2. |
| `qtl2_id` | Unique QTL ID from method2. |
| `qtl2_start` | Start coordinate of the method2 QTL interval. |
| `qtl2_end` | End coordinate of the method2 QTL interval. |
| `qtl2_length` | Length of the method2 QTL interval. |
| `qtl2_nSNPs` | Number of SNPs in the method2 QTL interval. |
| `qtl2_maxGprime` | Maximum G' value in the method2 QTL interval. |
| `qtl2_posMaxGprime` | Position of the maximum G' value in the method2 QTL interval. |
| `qtl2_peakDeltaSNP` | Peak delta SNP-index value in the method2 QTL interval. |
| `qtl2_posPeakDeltaSNP` | Position of the peak delta SNP-index value in the method2 QTL interval. |
| `overlap_fraction_qtl1` | Fraction of the method1 QTL interval covered by the shared interval. |
| `overlap_fraction_qtl2` | Fraction of the method2 QTL interval covered by the shared interval. |
| `peakGprime_distance` | Distance between the two maximum G' positions. |
| `peakDeltaSNP_distance` | Distance between the two peak delta SNP-index positions. |
| `qtl1_Gprime_peak_in_overlap` | Whether the method1 maximum G' position falls inside the shared interval. |
| `qtl2_Gprime_peak_in_overlap` | Whether the method2 maximum G' position falls inside the shared interval. |
| `both_Gprime_peaks_in_overlap` | Whether both methods have their maximum G' positions inside the shared interval. |
| `max_Gprime_across_methods` | Higher of the two maximum G' values from the overlapping QTLs. |
| `mean_maxGprime_two_methods` | Mean of the two maximum G' values from the overlapping QTLs. |

---

### Supplementary Table Sy. Common QTL regions in Moka-reference BSA analyses

File:

```text
common_QTL_regions_bwa_vs_minimap2_moka.csv
```

This table reports overlapping BSA QTL intervals detected by the two Moka-reference analyses: `bwa_bcf_moka` and `minimap2_bcf_moka`. Each row represents one pairwise overlap between a QTL interval from the BWA+BCFtools Moka analysis and a QTL interval from the minimap2+BCFtools Moka analysis. Because both analyses use the Moka coordinate system, these intervals can be directly intersected. This table was used to identify Moka-reference QTL regions that were robust to mapping strategy.

For Chr07C, three major shared intervals were identified:

| Chromosome | Shared interval | Length | Mean maximum G' |
|---|---:|---:|---:|
| Chr07C | 31,165-2,171,534 | 2,140,370 bp | 16.88 |
| Chr07C | 2,703,408-10,800,737 | 8,097,330 bp | 18.24 |
| Chr07C | 15,657,428-23,476,110 | 7,818,683 bp | 22.70 |

The column meanings are the same as those described for `common_QTL_regions_bwa_vs_minimap2_catimor.csv`, except that method1 and method2 refer to the Moka-reference BSA analyses.

---

### Supplementary Table Sz. Core genes in QTL intervals supported across Catimor2 and Moka references

File:

```text
core_genes_in_qtl.txt
```

This table reports cross-reference gene pairs connecting candidate genes in Catimor2-reference QTL intervals to homologous or best-hit genes in Moka-reference QTL intervals. Because Catimor2 and Moka genome coordinates are not directly comparable, genes within QTL intervals were compared using sequence similarity rather than direct coordinate overlap. The table contains 647 gene pairs.

In this table:

```text
q_gene = Catimor2 query gene ID
s_gene = corresponding Moka subject or hit gene ID
```

This coordinate-independent comparison was used to identify genes supported by both reference-based BSA analyses, including R genes, genes with high-impact variants, differentially expressed genes, and genes with Arabidopsis disease-resistance-related annotations.

#### Column descriptions

| Column | Description |
|---|---|
| `q_gene` | Query gene ID from Catimor2. |
| `q_chrom` | Chromosome of the Catimor2 query gene. |
| `q_start` | Start coordinate of the Catimor2 query gene. |
| `q_end` | End coordinate of the Catimor2 query gene. |
| `s_gene` | Subject or hit gene ID from Moka. |
| `s_chrom` | Chromosome of the Moka subject gene. |
| `s_start` | Start coordinate of the Moka subject gene. |
| `s_end` | End coordinate of the Moka subject gene. |
| `pident` | Percent sequence identity between the Catimor2 query gene and Moka subject gene from BLAST. |
| `evalue.x` | BLAST E-value for the Catimor2-Moka gene comparison. |
| `bitscore.x` | BLAST bit score for the Catimor2-Moka gene comparison. |
| `chr` | Chromosome of the Catimor2 gene used for merged annotation. |
| `start...3` | Catimor2 gene start coordinate from the merged annotation table. |
| `end...4` | Catimor2 gene end coordinate from the merged annotation table. |
| `highest_impact` | Highest predicted variant impact for the gene based on SnpEff annotation. |
| `variant_details` | Summary of predicted variant types and counts for the gene. |
| `locus` | Arabidopsis locus hit, if available. |
| `at_gene_id` | Arabidopsis gene model ID, if available. |
| `pidnet` | Percent identity to the Arabidopsis homolog. This column name appears to be a misspelling of `pident`. |
| `evalue.y` | E-value for the Arabidopsis homolog hit. |
| `bitscore.y` | Bit score for the Arabidopsis homolog hit. |
| `Description` | Functional description of the Arabidopsis homolog. |
| `Other Name(Type)` | Alternative names or gene family information for the Arabidopsis homolog. |
| `Keywords` | Functional keywords or Gene Ontology-related terms from the Arabidopsis annotation. |
| `CHROM` | Chromosome of the BSA QTL containing the Catimor2 query gene. |
| `qtl` | QTL ID containing the Catimor2 query gene. |
| `start...17` | Start coordinate of the QTL interval. |
| `end...18` | End coordinate of the QTL interval. |
| `length` | Length of the QTL interval. |
| `nSNPs` | Number of SNPs in the QTL interval. |
| `avgSNPs_Mb` | Average SNP density per Mb in the QTL interval. |
| `peakDeltaSNP` | Peak delta SNP-index value in the QTL interval. |
| `posPeakDeltaSNP` | Position of the peak delta SNP-index value. |
| `avgDeltaSNP` | Average delta SNP-index value in the QTL interval. |
| `maxGprime` | Maximum G' value in the QTL interval. |
| `posMaxGprime` | Position of the maximum G' value. |
| `meanGprime` | Mean G' value across the QTL interval. |
| `sdGprime` | Standard deviation of G' values in the QTL interval. |
| `AUCaT` | Area under curve above threshold or related QTL summary statistic from QTLseqr output. |
| `meanPval` | Mean P-value across the QTL interval. |
| `meanQval` | Mean Q-value across the QTL interval. |
| `arabidopsis_hit_count` | Number of Arabidopsis homolog hits or related annotation hits. |
| `r_gene` | Whether the Catimor2 gene is annotated as an R gene/RGA. |
| `DE` | Whether the gene showed differential expression evidence. |
| `Introgressed` | Whether the gene was annotated as introgressed or located in an introgressed region. |

#### Important note

Catimor2 and Moka coordinates are not directly interchangeable. Therefore, `core_genes_in_qtl.txt` should be interpreted as a sequence-similarity-based cross-reference of QTL genes, not as a direct coordinate-level intersection between assemblies.

One key example is:

```text
q_gene = Car07C0316
s_gene = Car07C0246
```

`Car07C0316` is located in the Catimor2 Chr07C QTL interval, is annotated as an R gene, is differentially expressed, has high-impact variants including two frameshift variants, and has an Arabidopsis homolog annotated as a disease resistance protein of the CC-NBS-LRR class.

### Input data

Large input files, such as genome assemblies, annotation files, sequencing data, BAM files, and VCF files, are not included in this repository, but can be found in the directory listed in code on Ceres Clusters.

The analyses generally require files such as:

Please update file paths in each script before running.

---

## Analysis scripts

All main analysis scripts are organized in:

```text
profiling/
```

The folders in `profiling/` correspond to the Materials and methods sections of the paper.

---

### 1. Bulked segregant analysis

Directory:

```text
profiling/bulked_segregant_analysis/
```

Scripts:

```text
qtlseqr_exact.R
figure1_Genome_wide G.R
```

Description:

- `qtlseqr_exact.R` is the code to run BSA using QTLseqr.
- `figure1_Genome_wide G.R` is the code to generate Figure 1 Genome-wide BSA profiles identify a major coffee leaf rust resistance-associated locus on Chr07C.


---

### 2. Parental genome comparison and variant annotation

Directory:

```text
profiling/Parental_genome_comparison_and_variant_annotation/
```

This directory contains two subfolders:

```text
syri/
SnpEff/
```

---

#### 2.1 SyRI

Directory:

```text
profiling/Parental_genome_comparison_and_variant_annotation/syri/
```

Files:

```text
syri.sh
genomes.txt
markers.bed
tracks.txt
```

Description:

- `syri.sh` is the code to run SyRI.
- The SyRI analysis is based on the input/configuration files:
  - `genomes.txt`
  - `markers.bed`
  - `tracks.txt`

Purpose:

- Compare parental genomes between Catimor2 and Moka.
- Identify synteny and rearrangements.
- Support candidate gene prioritization, especially around `Car07C0316`.

---

#### 2.2 SnpEff

Directory:

```text
profiling/Parental_genome_comparison_and_variant_annotation/SnpEff/
```

Script:

```text
snpeff.sh
```

Description:

- `snpeff.sh` is used to annotate variant effects using SnpEff.

Purpose:

- Identify predicted variant effects.
- Summarize high-impact and moderate-impact variants.
- Support candidate gene prioritization.

Related supplementary file:

```text
data/supplementary/gene_impact_summary_catimor2_moka.txt
```

---

### 3. Candidate gene prioritization

Directory:

```text
profiling/candidate_gene_prioritization/
```

Script:

```text
gene_summary.R
```

Description:

- `gene_summary.R` is used to prioritize candidate genes using multiple criteria.
- It is also used to create Figure 2 Distribution of predicted RGA genes across chromosomes in Catimor2 and Moka.


---

### 4. PCR marker validation

Directory:

```text
profiling/PCR_marker_validation/
```

Scripts:

```text
coffee_gene_variant_analysis.sh
primer_design.sh
```

Description:

- `coffee_gene_variant_analysis.sh` is used to identify variants suitable for marker design.
- `primer_design.sh` is used to design primers for suitable variants.

Purpose:

- Identify variants near candidate gene regions.
- Design primers for PCR marker validation.
- Support validation of the Chr07C candidate region.

---

### 5. RGA enrichment analysis

Directory:

```text
profiling/RGA_enrichment_analysis/
```

Script:

```text
enrichment.R
```

Description:

- `enrichment.R` is the R code for RGA enrichment analysis.

Purpose:

- Test whether predicted R genes are enriched in BSA-significant regions.
- Compare R genes and non-R genes inside and outside BSA regions.
- Perform enrichment tests for the different BSA analysis methods.

---

### 6. Orthogroup inference

Directory:

```text
profiling/Orthogroup_inference/
```

Scripts:

```text
R_gene.sh
plot_RGA_type_counts.R
```

Description:

- `R_gene.sh` is the code for orthogroup inference.
- `plot_RGA_type_counts.R` is the code to generate Figure 3. RGA type counts in Catimor2 and Moka and Figure 4 Orthogroup-level comparison of RGA copy number between Catimor2 and Moka.

Purpose:

- Compare RGAugury-predicted R genes between Catimor2 and Moka.
- Summarize RGA type counts.
- Compare RGA copy number at the orthogroup level.
- Analyze the orthogroup containing the candidate gene `Car07C0316`.

---

### 7. Synteny and Ka/Ks analysis

Directory:

```text
profiling/Synteny_and_KaKs_analysis/
```

Scripts:

```text
ortholog_gene_visualization.sh
plot_kaks_results.R
```

Description:

- `ortholog_gene_visualization.sh` is used to:
  - run all-vs-all protein similarity searches using DIAMOND;
  - infer syntenic blocks between Catimor2 and Moka using MCScanX;
  - calculate Ka and Ks.
- `plot_kaks_results.R` is used to create Figure 5. Synteny-guided Ka/Ks analysis of selected RGA homologs.


Purpose:

- Identify syntenic gene pairs between Catimor2 and Moka.
- Classify candidate homolog pairs.
- Calculate and visualize Ka/Ks values for selected RGA homologs.

---

## Main figures

The scripts in this repository generate or support the following manuscript figures:

```text
Figure 1. Genome-wide BSA profiles identify a major coffee leaf rust resistance-associated locus on Chr07C.

Figure 2. Distribution of predicted RGA genes across chromosomes in Catimor2 and Moka.

Figure 3. RGA type counts in Catimor2 and Moka.

Figure 4. Orthogroup-level comparison of RGA copy number between Catimor2 and Moka.

Figure 5. Synteny-guided Ka/Ks analysis of selected RGA homologs.
```

---

## Suggested workflow

Recommended order to review or rerun the analyses:

```text
1. Bulked segregant analysis
2. Parental genome comparison and variant annotation
3. Candidate gene prioritization
4. PCR marker validation
5. RGA enrichment analysis
6. Orthogroup inference
7. Synteny and Ka/Ks analysis
```

Before running scripts, check and update:

```text
input file paths
output file paths
genome version
annotation version
gene ID format
chromosome names
software environment
```

---

## Project guideline

This repository is organized by analysis module.

The purpose of this organization is to make it clear which scripts generate which results, figures, and tables.

Large files such as genome assemblies, BAM files, VCF files, and intermediate alignment files should generally not be committed to the repository unless necessary.

---

## License

This is an ongoing research project. It was intended for internal lab usage. It has not been extensively tested. Use at your own risk.

It is free and open source software, licensed under [GPLv3](LICENSE).
