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

Current supplementary file:

```text
data/supplementary/gene_impact_summary_catimor2_moka.txt
```

This file is used as a supplementary table in the paper.

### Input data

Large input files, such as genome assemblies, annotation files, sequencing data, BAM files, and VCF files, are not necessarily included in this repository.

The analyses generally require files such as:

```text
Catimor2 genome FASTA
Catimor2 GFF3 annotation
Catimor2 CDS FASTA
Catimor2 protein FASTA

Moka genome FASTA
Moka GFF3 annotation
Moka CDS FASTA
Moka protein FASTA

bulk sequencing data or BAM files
variant files
RGAugury output files
OrthoFinder output files
MCScanX output files
```

Please update file paths in each script before running.

---

## Analysis scripts

All main analysis scripts are organized in:

```text
profiling/
```

The folders in `profiling/` correspond to the analysis sections of the paper.

---

### 1. Bulked segregant analysis

Directory:

```text
profiling/Bulked segregant analysis/
```

Scripts:

```text
qtlseqr_exact.R
figure1_Genome_wide G.R
```

Description:

- `qtlseqr_exact.R` is the code to run BSA using QTLseqr.
- `figure1_Genome_wide G.R` is the code to generate Figure 1.

Output:

```text
Figure 1. Genome-wide BSA profiles identify a major coffee leaf rust resistance-associated locus on Chr07C.
```

---

### 2. Parental genome comparison and variant annotation

Directory:

```text
profiling/Parental genome comparison and variant annotation/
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
profiling/Parental genome comparison and variant annotation/syri/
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
profiling/Parental genome comparison and variant annotation/SnpEff/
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
profiling/candidate gene prioritization/
```

Script:

```text
gene_summary.R
```

Description:

- `gene_summary.R` is used to prioritize candidate genes using multiple criteria.
- It is also used to create Figure 2.

Output:

```text
Figure 2. Distribution of predicted RGA genes across chromosomes in Catimor2 and Moka.
```

Candidate gene of interest:

```text
Car07C0316
```

---

### 4. PCR marker validation

Directory:

```text
profiling/PCR marker validation/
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
profiling/RGA enrichment analysis/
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
profiling/Orthogroup inference/
```

Scripts:

```text
R_gene.sh
plot_RGA_type_counts.R
```

Description:

- `R_gene.sh` is the code for orthogroup inference.
- `plot_RGA_type_counts.R` is the code to generate Figure 3 and Figure 4.

Outputs:

```text
Figure 3. RGA type counts in Catimor2 and Moka.
Figure 4. Orthogroup-level comparison of RGA copy number between Catimor2 and Moka.
```

Purpose:

- Compare RGAugury-predicted R genes between Catimor2 and Moka.
- Summarize RGA type counts.
- Compare RGA copy number at the orthogroup level.
- Analyze the orthogroup containing the candidate gene `Car07C0316`.

---

### 7. Synteny and Ka/Ks analysis

Directory:

```text
profiling/Synteny and KaKs analysis/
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
- `plot_kaks_results.R` is used to create Figure 5.

Output:

```text
Figure 5. Synteny-guided Ka/Ks analysis of selected RGA homologs.
```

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

Each folder under `profiling/` corresponds to one major analysis section of the paper.

The purpose of this organization is to make it clear which scripts generate which results, figures, and tables.

Large files such as genome assemblies, BAM files, VCF files, and intermediate alignment files should generally not be committed to the repository unless necessary.

---

## License

This is an ongoing research project. It was intended for internal lab usage. It has not been extensively tested. Use at your own risk.

It is free and open source software, licensed under [GPLv3](LICENSE).
