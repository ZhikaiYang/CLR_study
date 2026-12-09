#!/bin/bash

# job standard output will go to the file slurm-%j.out (where %j is the job ID)

#SBATCH --time=48:00:00   # walltime limit (HH:MM:SS)
#SBATCH --nodes=8   # number of nodes
#SBATCH --ntasks-per-node=96   # 48 processor core(s) per node X 2 threads per core
#SBATCH --mem-per-cpu 5GB
#SBATCH --partition=ceres    # undefined node(s)
#SBATCH --job-name="variant annotation"
#SBATCH --account=coffea_pangenome

cd /project/coffea_pangenome/CLR/SNPEFF

module load snpeff

#Build Your Custom Database
java -jar ${SNPEFF} build -c my_snpeff.config -gff3 -v Catimor2_v1 -noCheckCds -noCheckProtein


awk -F'\t' 'BEGIN{OFS="\t"} /^##/{print} !/^##/ && $5 !~ /</ {print}' /project/coffea_pangenome/CLR/Comparative_analysis/syri_zky/Catimor2_Moka.chrsyri.vcf > Catimor2_Moka.filtered.vcf

# Run the Annotation
java -jar ${SNPEFF} ann -c my_snpeff.config -v Catimor2_v1 Catimor2_Moka.filtered.vcf > Catimor2_Moka.ann.vcf



grep -e "^#" -e "stop_gained" Catimor2_Moka.ann.vcf > Catimor2_Moka_stop_gained.ann.vcf
grep -e "^#" -e "frameshift_variant" Catimor2_Moka.ann.vcf > Catimor2_Moka_frameshift_variant.ann.vcf
grep -e "^#" -e "missense_variant" Catimor2_Moka.ann.vcf > Catimor2_Moka_missense_variant.ann.vcf
grep -e "^#" -e "splice_acceptor_variant" Catimor2_Moka.ann.vcf > Catimor2_Moka_splice_acceptor_variant.ann.vcf
grep -e "^#" -e "splice_donor_variant" Catimor2_Moka.ann.vcf > Catimor2_Moka_splice_donor_variant.ann.vcf

grep -e "^#" -e "feature_ablation" Catimor2_Moka.ann.vcf > Catimor2_Moka_feature_ablation_variant.ann.vcf



# This command will get all header lines OR lines containing LOW or MODIFIER impact variants
grep -e "^#" -e "LOW" -e "MODIFIER" Catimor2_Moka.ann.vcf > Catimor2_Moka_low_impact.ann.vcf


awk -F'\t' '
    BEGIN { OFS="\t" }
    /^##/ { print; next }
    {
        if ($1 == "Chr07C" && $2 >= 3282782 && $2 <= 4408158) {
            if ($8 ~ /stop_gained|frameshift_variant|missense_variant|splice_acceptor_variant|splice_donor_variant/) {
                print
            }
        }
    }
' Catimor2_Moka.ann.vcf > high_impact_variants_in_repeat_region.vcf



# Count stop_gained variants
grep -v "^#" Catimor2_Moka_stop_gained.ann.vcf | wc -l

# Count frameshift variants
grep -v "^#" Catimor2_Moka_frameshift_variant.ann.vcf | wc -l

# Count missense variants
grep -v "^#" Catimor2_Moka_missense_variant.ann.vcf | wc -l

# Count stop_gained variants
grep -v "^#" Catimor2_Moka_splice_acceptor_variant.ann.vcf | wc -l

# Count frameshift variants
grep -v "^#" Catimor2_Moka_splice_donor_variant.ann.vcf | wc -l

# Count missense variants
grep -v "^#" Catimor2_Moka.ann.vcf | wc -l




awk -F'[|;]' '
    /^(##|#)/ {next}
    /HIGH|MODERATE/ {
        for(i=1; i<=NF; i++) {
            if ($i ~ /^ANN=/) {
                gene_name = $(i+3);
                variant_type = $(i+1);
                impact = $(i+2);
                if (gene_name != "") {
                    counts[gene_name"\t"impact"\t"variant_type]++;
                }
            }
        }
    }
    END {
        # NOTE: The header is now printed in the BEGIN block
        # In the END block, we just print the data
        for (key in counts) {
            print key "\t" counts[key];
        }
    }
' Catimor2_Moka.ann.vcf | 
(
    # Print the header line first
    echo -e "Gene_ID\tImpact\tVariant_Type\tCount";
    
    # Now, sort the rest of the input (which is just the data from awk)
    sort -k1,1 -k2,2r
) > gene_impact_summary_catimor2_moka.txt


