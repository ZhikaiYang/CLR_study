#!/bin/bash

#SBATCH --time=48:00:00   
#SBATCH --nodes=1  
#SBATCH --ntasks-per-node=10
#SBATCH --mem=80Gb
#SBATCH --partition=short  

#/project/coffea_pangenome/CLR/Comparative_analysis/syri_zky/

module load miniconda 
module load minimap2
module load samtools
#module load python_3
module load java


refgenome=Catimor2  
qrygenome=Moka

rfile=/project/coffea_pangenome/CLR/01Genome/Timor2.5175.genome.fa
qfile=/project/coffea_pangenome/CLR/01Genome/Moka.genome.fa


# Using minimap2 for generating alignment. Any other whole genome alignment tool can also be used.
#minimap2 -t 10 -ax asm5 -H -f 100 --rmq=no --secondary=no --eqx ${rfile} ${qfile} | samtools view -@ 10 -bS - | samtools sort -@ 10 -o ${refgenome}_${qrygenome}.bam

source activate syri

#syri --nc 10 -c ${refgenome}_${qrygenome}.bam -r ${rfile} -q ${qfile} -k -F B --prefix ${refgenome}_${qrygenome}

#fixchr -c ${refgenome}_${qrygenome}.bam -r ${rfile} -q ${qfile} -F B --prefix ${refgenome}_${qrygenome} --contig_size 100000

# Re-run minimap2
#minimap2 -t 4 -ax asm5 -H -f 100 --rmq=no --secondary=no --eqx ${refgenome}_${qrygenome}fixchr.ref.filtered.fa ${refgenome}_${qrygenome}fixchr.qry.filtered.fa | samtools view -@ 4 -bS - | samtools sort -@ 4 -o ${refgenome}_${qrygenome}.reorient.bam

#syri --nc 4 -c ${refgenome}_${qrygenome}.reorient.bam -r ${refgenome}_${qrygenome}fixchr.ref.filtered.fa -q ${refgenome}_${qrygenome}fixchr.qry.filtered.fa -k -F B --prefix ${refgenome}_${qrygenome}

awk '/^>/ { p = ($0 ~ /^>Chr/); } p' ${rfile} > ${refgenome}.genome.chr.fa
awk '/^>/ { p = ($0 ~ /^>Chr/); } p' ${qfile} > ${qrygenome}.genome.chr.fa

# Using minimap2 for generating alignment. Any other whole genome alignment tool can also be used.
minimap2 -t 4 -ax asm5 -H -f 100 --rmq=no --secondary=no --eqx ${refgenome}.genome.chr.fa ${qrygenome}.genome.chr.fa | samtools view -@ 10 -bS - | samtools sort -@ 10 -o ${refgenome}_${qrygenome}.chr.bam

fixchr -c ${refgenome}_${qrygenome}.chr.bam -r ${refgenome}.genome.chr.fa -q ${qrygenome}.genome.chr.fa -F B --prefix ${refgenome}_${qrygenome}.chr --contig_size 100000

# Re-run minimap2
minimap2 -t 4 -ax asm5 -H -f 100 --rmq=no --secondary=no --eqx ${refgenome}_${qrygenome}.chrfixchr.ref.filtered.fa ${refgenome}_${qrygenome}.chrfixchr.qry.filtered.fa | samtools view -@ 4 -bS - | samtools sort -@ 4 -o ${refgenome}_${qrygenome}.chr.reorient.bam

syri --nc 4 -c ${refgenome}_${qrygenome}.chr.reorient.bam -r ${refgenome}_${qrygenome}.chrfixchr.ref.filtered.fa -q ${refgenome}_${qrygenome}.chrfixchr.qry.filtered.fa -k -F B --prefix ${refgenome}_${qrygenome}.chr

#prep input
awk -F'\t' '!/^##/ && $3 ~ /^SNP/ {OFS="\t"; print $1, $2-1, $2, $4, $5}' ${refgenome}_${qrygenome}.chrsyri.vcf > ${refgenome}_${qrygenome}.chr_syri_snps.bed

grep "^Chr" ${rfile}.fai | cut -f1,2 > ${refgenome}.chrlen
grep "^Chr" ${qfile}.fai | cut -f1,2 > ${qrygenome}.chrlen

awk -F'\t' 'BEGIN{OFS="\t"} $3 == "gene" { id=$9; sub(/;.*/, "", id); sub(/^ID=/, "", id); print $1, $4-1, $5, id }' /project/coffea_pangenome/CLR/Catimor.5175/Timor2.gene.gff > Catimor2_genes.bed
awk -F'\t' 'BEGIN{OFS="\t"} $3 == "gene" { id=$9; sub(/;.*/, "", id); sub(/^ID=/, "", id); print $1, $4-1, $5, id }' /project/coffea_pangenome/CLR/Mokka/Moka.gene.gff > Moka_genes.bed


# This command checks if any structural variants overlap your region
awk '$1 == "Chr07C" && $2 < 4408158 && $3 > 3282782' Catimor2_Moka.chrsyri.out > region_of_repeats_of_protein_serine_threonine_kinases.txt

awk '$1 == "Chr07C" && $2 < 21698727 && $3 > 20936671' Catimor2_Moka.chrsyri.out > region_of_most_sig_peak_bwa_bcf_catimor.txt

awk '$1 == "Chr07C" && $2 < 21862476 && $3 > 21862149' Catimor2_Moka.chrsyri.out > region_of_Leucine_rich_repeat_receptor_like_protein_kinase_family_protein.txt

awk '$1 == "Chr07C" && $2 < 6088771 && $3 > 6083695' Catimor2_Moka.chrsyri.out > Car07C0316_Catimor2_Moka_chrsyri.txt

# whole_genome
plotsr --sr Catimor2_Moka.chrsyri.out  --genomes genomes.txt --tracks tracks.txt -S 0.5 -o whole_genome_Car07C0316_marked -W 7 -H 25 -f 8 --cfg base.cfg --markers markers.bed

##ft	=   File type (fa:fasta/cl:chromosome_length, default = fa. cl files are fasters)
##lc	=	line colour
##lw	=	line width
#file	name	tags
#RedBourbon.chrlen	RedBourbon	ft:cl;lw:1.5
#Catimor2.chrlen	Catimor2	ft:cl;lw:1.5
#Moka.chrlen	Moka	ft:cl;lw:1.5
#Typica.chrlen	Typica	ft:cl;lw:1.5

#Chr07C	20936671	21698727	Catimor2	mt:v;mc:red;ms:3;mz:2;tt:most_sig;tp:0.02;ts:8;tf:Cantarell;tc:black

# Chr07
plotsr --sr Catimor2_Moka.chrsyri.out  --genomes genomes.txt --tracks tracks.txt -S 0.5 -o Chr07 -W 7 -H 10 -f 8 --cfg base.cfg --chr Chr07C --chr Chr07E --markers markers.bed
# zoomin_region_of_repeats_of_protein_serine_threonine_kinases
plotsr --sr Catimor2_Moka.chrsyri.out  --genomes genomes.txt --tracks tracks.txt -S 0.5 -o zoomin_region_of_repeats_of_protein_serine_threonine_kinases -W 7 -H 10 -f 8 --cfg base.cfg --reg Catimor2:Chr07C:3000000-4500000 --markers markers.bed

# zoomin_Car07C0316
plotsr --sr Catimor2_Moka.chrsyri.out  --genomes genomes.txt --tracks tracks.txt -S 0.5 -o zoomin_Car07C0316 -W 7 -H 10 -f 8 --cfg base.cfg --reg Catimor2:Chr07C:6083695-6088771 --markers markers.bed


# ITX
# R7
plotsr --itx --sr Catimor2_Moka.chrsyri.out  --genomes genomes.txt --tracks tracks.txt -S 0.7 -o whole_genome_inter -W 7 -H 25 -f 8 --cfg base.cfg --markers markers.bed
# R8
plotsr --itx --sr Catimor2_Moka.chrsyri.out  --genomes genomes.txt -S 0.7 -o whole_genome_inter -W 25 -H 10 -f 8 --cfg base.cfg --markers markers.bed
# R9
plotsr --itx --sr Catimor2_Moka.chrsyri.out  --genomes genomes.txt --tracks tracks.txt -S 0.7 -o R9 -W 7 -H 10 -f 8 --cfg base.cfg --chr Chr1 --chr Chr3 --chr Chr4 --markers markers.bed
# R10
plotsr --itx --sr Catimor2_Moka.chrsyri.out  --genomes genomes.txt --tracks tracks.txt -S 0.7 -o R10 -W 7 -H 10 -f 8 --cfg base.cfg -v --markers markers.bed --chr Chr1 --chr Chr3 --chr Chr4
