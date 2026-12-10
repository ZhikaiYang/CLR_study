# /project/coffea_pangenome/CLR/Catimor.5175
module load bedtools


REF_FA="Timor2.5175.genome.fa"
GFF="Timor2.gene.gff"
VCF="Timor2_Moka.syri.vcf.gz"


 




cat > Car07C0316.gene.bed <<EOF
Chr07C	6083695	6088771	Car07C0316
EOF

grep "Car07C0316" Timor2.gene.gff | head -50

awk 'BEGIN{OFS="\t"} 
$1=="Chr07C" && $3=="exon" && $0 ~ /Car07C0316/ {
    print $1, $4-1, $5, "Car07C0316_exon"
}' Timor2.gene.gff | sort -k1,1 -k2,2n > Car07C0316.exons.raw.bed

cat > Car07C0316.exons.bed <<EOF
Chr07C	6083695	6083781	Car07C0316_exon4
Chr07C	6084613	6088174	Car07C0316_exon3
Chr07C	6088282	6088355	Car07C0316_exon2
Chr07C	6088705	6088771	Car07C0316_exon1
EOF


sort -k1,1 -k2,2n Car07C0316.exons.bed > Car07C0316.exons.sorted.bed

bedtools merge \
    -i Car07C0316.exons.sorted.bed \
    > Car07C0316.exons.merged.bed

bedtools subtract \
    -a Car07C0316.gene.bed \
    -b Car07C0316.exons.merged.bed \
    > Car07C0316.introns.bed



bedtools slop \
    -i Car07C0316.gene.bed \
    -g Timor2.genome \
    -b 10000 \
    > Car07C0316.plusminus10kb.bed

bedtools slop \
    -i Car07C0316.gene.bed \
    -g Timor2.genome \
    -b 50000 \
    > Car07C0316.plusminus50kb.bed

bedtools slop \
    -i Car07C0316.gene.bed \
    -g Timor2.genome \
    -b 100000 \
    > Car07C0316.plusminus100kb.bed

bedtools slop \
    -i Car07C0316.gene.bed \
    -g Timor2.genome \
    -b 500000 \
    > Car07C0316.plusminus500kb.bed


cat > Chr07C_5p01Mb_to_6p09Mb.bed <<EOF
Chr07C	5009999	6090000	linked_interval_5p01Mb_to_6p09Mb
EOF

cat > Chr07C_marker_to_Car07C0316_exact.bed <<EOF
Chr07C	5014676	6088771	marker_5014677_to_Car07C0316
EOF


#/project/coffea_pangenome/CLR/Comparative_analysis/syri_zky

module load htslib
module load bcftools

bgzip -c Catimor2_Moka.chrsyri.vcf > Catimor2_Moka.chrsyri.vcf.gz
tabix -p vcf Catimor2_Moka.chrsyri.vcf.gz

#/project/coffea_pangenome/CLR/Catimor.5175

bcftools view \
    -R Car07C0316.gene.bed \
    /project/coffea_pangenome/CLR/Comparative_analysis/syri_zky/Catimor2_Moka.chrsyri.vcf.gz \
    -Ov \
    -o Car07C0316.all_variants.vcf


bcftools query \
    -f '%CHROM\t%POS\t%REF\t%ALT\n' \
    Car07C0316.all_variants.vcf \
    > Car07C0316.all_variants.tsv


bcftools view \
    -R Car07C0316.exons.merged.bed \
    /project/coffea_pangenome/CLR/Comparative_analysis/syri_zky/Catimor2_Moka.chrsyri.vcf.gz \
    -Ov \
    -o Car07C0316.exon_variants.vcf


bcftools query \
    -f '%CHROM\t%POS\t%REF\t%ALT\n' \
    Car07C0316.exon_variants.vcf \
    > Car07C0316.exon_variants.tsv


bcftools view \
    -R Car07C0316.introns.bed \
    /project/coffea_pangenome/CLR/Comparative_analysis/syri_zky/Catimor2_Moka.chrsyri.vcf.gz \
    -Ov \
    -o Car07C0316.intron_variants.vcf

bcftools query \
    -f '%CHROM\t%POS\t%REF\t%ALT\n' \
    Car07C0316.intron_variants.vcf \
    > Car07C0316.intron_variants.tsv


bcftools view \
    -R Car07C0316.plusminus10kb.bed \
    /project/coffea_pangenome/CLR/Comparative_analysis/syri_zky/Catimor2_Moka.chrsyri.vcf.gz \
    -Ov \
    -o Car07C0316.plusminus10kb.variants.vcf


bcftools query \
    -f '%CHROM\t%POS\t%REF\t%ALT\n' \
    Car07C0316.plusminus10kb.variants.vcf \
    > Car07C0316.plusminus10kb.variants.tsv


bcftools view \
    -R Car07C0316.plusminus50kb.bed \
    /project/coffea_pangenome/CLR/Comparative_analysis/syri_zky/Catimor2_Moka.chrsyri.vcf.gz \
    -Ov \
    -o Car07C0316.plusminus50kb.variants.vcf


bcftools query \
    -f '%CHROM\t%POS\t%REF\t%ALT\n' \
    Car07C0316.plusminus50kb.variants.vcf \
    > Car07C0316.plusminus50kb.variants.tsv


bcftools view \
    -R Car07C0316.plusminus100kb.bed \
    /project/coffea_pangenome/CLR/Comparative_analysis/syri_zky/Catimor2_Moka.chrsyri.vcf.gz \
    -Ov \
    -o Car07C0316.plusminus100kb.variants.vcf

bcftools query \
    -f '%CHROM\t%POS\t%REF\t%ALT\n' \
    Car07C0316.plusminus100kb.variants.vcf \
    > Car07C0316.plusminus100kb.variants.tsv

bcftools view \
    -R Car07C0316.plusminus500kb.bed \
    /project/coffea_pangenome/CLR/Comparative_analysis/syri_zky/Catimor2_Moka.chrsyri.vcf.gz \
    -Ov \
    -o Car07C0316.plusminus500kb.variants.vcf

bcftools query \
    -f '%CHROM\t%POS\t%REF\t%ALT\n' \
    Car07C0316.plusminus500kb.variants.vcf \
    > Car07C0316.plusminus500kb.variants.tsv


bcftools view \
    -R Chr07C_5p01Mb_to_6p09Mb.bed \
    /project/coffea_pangenome/CLR/Comparative_analysis/syri_zky/Catimor2_Moka.chrsyri.vcf.gz \
    -Ov \
    -o Chr07C_5p01Mb_to_6p09Mb.variants.vcf


bcftools query \
    -f '%CHROM\t%POS\t%REF\t%ALT\n' \
    Chr07C_5p01Mb_to_6p09Mb.variants.vcf \
    > Chr07C_5p01Mb_to_6p09Mb.variants.tsv


awk 'BEGIN{
    OFS="\t";
    gene_mid=6086234;
    print "CHR","POS","REF","ALT","REF_LEN","ALT_LEN","SIZE_DIFF","DIST_TO_Car07C0316_MID"
}
{
    ref_len=length($3);
    alt_len=length($4);
    diff=alt_len-ref_len;
    absdiff=(diff<0 ? -diff : diff);
    dist=$2-gene_mid;
    absdist=(dist<0 ? -dist : dist);
    print $1,$2,$3,$4,ref_len,alt_len,absdiff,absdist
}' Car07C0316.plusminus100kb.variants.tsv \
> Car07C0316.plusminus100kb.variants.with_size_distance.tsv

awk 'BEGIN{OFS="\t"} 
NR==1 || ($7 >= 30 && $7 <= 500)' \
Car07C0316.plusminus100kb.variants.with_size_distance.tsv \
| sort -k8,8n \
> Car07C0316.plusminus100kb.indel_30to500bp.sorted_by_distance.tsv



awk 'BEGIN{
    OFS="\t";
    gene_mid=6086234;
    print "CHR","POS","REF","ALT","REF_LEN","ALT_LEN","SIZE_DIFF","DIST_TO_Car07C0316_MID"
}
{
    ref_len=length($3);
    alt_len=length($4);
    diff=alt_len-ref_len;
    absdiff=(diff<0 ? -diff : diff);
    dist=$2-gene_mid;
    absdist=(dist<0 ? -dist : dist);
    print $1,$2,$3,$4,ref_len,alt_len,absdiff,absdist
}' Car07C0316.plusminus500kb.variants.tsv \
> Car07C0316.plusminus500kb.variants.with_size_distance.tsv

awk 'BEGIN{OFS="\t"} 
NR==1 || ($7 >= 30 && $7 <= 500)' \
Car07C0316.plusminus500kb.variants.with_size_distance.tsv \
| sort -k8,8n \
> Car07C0316.plusminus500kb.indel_30to500bp.sorted_by_distance.tsv




bedtools subtract \
    -a Car07C0316.plusminus100kb.bed \
    -b Car07C0316.gene.bed \
    > Car07C0316.plusminus100kb.outside_Car07C0316.bed

bcftools view \
    -R Car07C0316.plusminus100kb.outside_Car07C0316.bed \
    /project/coffea_pangenome/CLR/Comparative_analysis/syri_zky/Catimor2_Moka.chrsyri.vcf.gz \
    -Ov \
    -o Car07C0316.plusminus100kb.outside_Car07C0316.variants.vcf

bcftools query \
    -f '%CHROM\t%POS\t%REF\t%ALT\n' \
    Car07C0316.plusminus100kb.outside_Car07C0316.variants.vcf \
    > Car07C0316.plusminus100kb.outside_Car07C0316.variants.tsv


awk 'BEGIN{OFS="\t"} 
$3=="gene" {
    print $1, $4-1, $5, $9
}' Timor2.gene.gff \
| sort -k1,1 -k2,2n \
> Timor2.all_genes.bed

bedtools subtract \
    -a Car07C0316.plusminus100kb.bed \
    -b Timor2.all_genes.bed \
    > Car07C0316.plusminus100kb.true_intergenic.bed


bcftools view \
    -R Car07C0316.plusminus100kb.true_intergenic.bed \
    /project/coffea_pangenome/CLR/Comparative_analysis/syri_zky/Catimor2_Moka.chrsyri.vcf.gz \
    -Ov \
    -o Car07C0316.plusminus100kb.true_intergenic.variants.vcf


bcftools query \
    -f '%CHROM\t%POS\t%REF\t%ALT\n' \
    Car07C0316.plusminus100kb.true_intergenic.variants.vcf \
    > Car07C0316.plusminus100kb.true_intergenic.variants.tsv



awk 'BEGIN{
    OFS="\t";
    gene_mid=6086234;
    print "CHR","POS","REF","ALT","REF_LEN","ALT_LEN","SIZE_DIFF","DIST_TO_Car07C0316_MID"
}
{
    ref_len=length($3);
    alt_len=length($4);
    diff=alt_len-ref_len;
    absdiff=(diff<0 ? -diff : diff);
    dist=$2-gene_mid;
    absdist=(dist<0 ? -dist : dist);
    print $1,$2,$3,$4,ref_len,alt_len,absdiff,absdist
}' Car07C0316.plusminus100kb.true_intergenic.variants.tsv \
> Car07C0316.plusminus100kb.true_intergenic.variants.with_size_distance.tsv

awk 'BEGIN{OFS="\t"} 
NR==1 || ($7 >= 30 && $7 <= 500)' \
Car07C0316.plusminus100kb.true_intergenic.variants.with_size_distance.tsv \
| sort -k8,8n \
> Car07C0316.plusminus100kb.true_intergenic.variants.indel_30to500bp.sorted_by_distance.tsv



bedtools subtract \
    -a Car07C0316.plusminus500kb.bed \
    -b Timor2.all_genes.bed \
    > Car07C0316.plusminus500kb.true_intergenic.bed


bcftools view \
    -R Car07C0316.plusminus500kb.true_intergenic.bed \
    /project/coffea_pangenome/CLR/Comparative_analysis/syri_zky/Catimor2_Moka.chrsyri.vcf.gz \
    -Ov \
    -o Car07C0316.plusminus500kb.true_intergenic.variants.vcf


bcftools query \
    -f '%CHROM\t%POS\t%REF\t%ALT\n' \
    Car07C0316.plusminus500kb.true_intergenic.variants.vcf \
    > Car07C0316.plusminus500kb.true_intergenic.variants.tsv



awk 'BEGIN{
    OFS="\t";
    gene_mid=6086234;
    print "CHR","POS","REF","ALT","REF_LEN","ALT_LEN","SIZE_DIFF","DIST_TO_Car07C0316_MID"
}
{
    ref_len=length($3);
    alt_len=length($4);
    diff=alt_len-ref_len;
    absdiff=(diff<0 ? -diff : diff);
    dist=$2-gene_mid;
    absdist=(dist<0 ? -dist : dist);
    print $1,$2,$3,$4,ref_len,alt_len,absdiff,absdist
}' Car07C0316.plusminus500kb.true_intergenic.variants.tsv \
> Car07C0316.plusminus500kb.true_intergenic.variants.with_size_distance.tsv

awk 'BEGIN{OFS="\t"} 
NR==1 || ($7 >= 30 && $7 <= 500)' \
Car07C0316.plusminus500kb.true_intergenic.variants.with_size_distance.tsv \
| sort -k8,8n \
> Car07C0316.plusminus500kb.true_intergenic.variants.indel_30to500bp.sorted_by_distance.tsv









cat > Car07C0316_35bp_variant_plusminus300bp.bed <<EOF
Chr07C	6084734	6085335	Car07C0316_35bp_variant_plusminus300bp
EOF

bedtools getfasta \
    -fi Timor2.5175.genome.fa \
    -bed Car07C0316_35bp_variant_plusminus300bp.bed \
    -name \
    -fo Car07C0316_35bp_variant_plusminus300bp.Timor2.fa


cat > Car07C0316_35bp_NCBI_primers.fa <<'EOF'
>Pair1_F
ACCAATTTCTCAAGGCGGGA
>Pair1_R
GCTGCTCAATCTTGAAGTGCT
>Pair2_F
GAAAATGCAGTCCAGTTGCGA
>Pair2_R
TGTTTGGTTTTCACGGATGTGG
>Pair3_F
AAATGCAGTCCAGTTGCGAA
>Pair3_R
TTGGTTTTCACGGATGTGGA
>Pair4_F
AAAATGCAGTCCAGTTGCGA
>Pair4_R
GTTTGGTTTTCACGGATGTGGA
>Pair5_F
GGGACCTTTTCCAGCTCCTT
>Pair5_R
GCTGCTCAATCTTGAAGTGCTTA
>Pair6_F
AGAAAATGCAGTCCAGTTGCG
>Pair6_R
TGGTTTTCACGGATGTGGAT
>Pair7_F
ATGCAGTCCAGTTGCGAAAT
>Pair7_R
TTTGGTTTTCACGGATGTGGA
>Pair8_F
AAAATGCAGTCCAGTTGCGAA
>Pair8_R
GTTTGGTTTTCACGGATGTGG
>Pair9_F
GAAAATGCAGTCCAGTTGCG
>Pair9_R
TTGGTTTTCACGGATGTGGAT
>Pair10_F
AAGGGACCTTTTCCAGCTCC
>Pair10_R
ACATATAATGGTCAGCCATGGAGT
EOF


cat > Car07C0316_candidate_indels.tsv <<'EOF'
ID	CHR	POS	REF	ALT	REF_LEN	ALT_LEN	SIZE_DIFF	DIST_TO_Car07C0316_MID
M1_6085017	Chr07C	6085017	GAACTCCCCTTCTTTCATTATCCATTCTTCCCCAAC	G	36	1	35	1217
M2_6139130	Chr07C	6139130	T	TTCAATCTGTCATATTAATTAGTATTTTGCTTTAACTGGCCTTCCTTCCCCTTTTTAATTGACCTC	1	66	65	52896
M3_5762479	Chr07C	5762479	A	ACCTTCAGTCATGACGTGCCCGCGTGGTGATGTGCAGGACGCTCACGATCAGGAAATTCTGAAACTTCTGGGAGCTCT	1	78	77	323755
M4_5719481	Chr07C	5719481	TAAAATAATTTTTCTAGTTTAAGTTAGTTTATGTGACATTAGTAGTGTATCTTGGATGTGGGACCCGCTAGTGCGGTTAGTGCGATAAAATTTTGACCCCTAGTTGAAGTTTGTGTTAAGGGATATTATTTTAGAATGTGCTAAGAGATTATTAGAGGTTAACTAGATATATTAACCATTGGGAGAAAGAAGATAAGCTTGAGACATCTAAGGTGCCACGTGTCGCGAATCCATTGGAAGTTGGACTTGACCAACTCTTATTTAACTTTACCAAAATCAAAATTGACCCAAATCTTCTTCATTCTTGCCCTCTCTTGGCCGAATTTCTTGGAGAGC	T	336	1	335	366753
M5_6479612	Chr07C	6479612	A	AATTACGCTTACTACTCTAAACAAAGCTTGTACCAGTTTGC	1	41	40	393378
M6_6509104	Chr07C	6509104	TTGGTTTAAGCTTGGAAGGAAGACGATTTGGTGGCTTTGTGGGTTGATTTCATCTTGTTTGGTGGATCAAAAGAGGTAAATATACTAGATTACCATTCTTTTTTTTTCTTATGTTTAACATAAGTTGATCTTGTGGGGTTAAAGACTAGATCTTGTGGTGAATCCTAGAAGTTTCCCAAGC	T	181	1	180	422870
M7_5649066	Chr07C	5649066	GAAATTTTTACTAATTAAATATATTAGTATAAATATATTAGT	G	42	1	41	437168
EOF


FLANK=300
BUFFER=8

awk -v flank="$FLANK" -v buffer="$BUFFER" 'BEGIN{
    FS=OFS="\t";
    print "ID","CHR","POS","REF_LEN","ALT_LEN","SIZE_DIFF",
          "TEMPLATE_1BASED_START","TEMPLATE_1BASED_END",
          "BED_START_0BASED","BED_END",
          "TEMPLATE_LENGTH",
          "VARIANT_FROM_NCBI","VARIANT_TO_NCBI",
          "TARGET_FROM","TARGET_TO",
          "EXCLUDED_FROM","EXCLUDED_TO",
          "FORWARD_FROM","FORWARD_TO",
          "REVERSE_FROM","REVERSE_TO",
          "PRIMER3_TARGET_START_LENGTH",
          "PRIMER3_EXCLUDED_START_LENGTH",
          "MOKA_MINUS_CATIMOR_EXPECTED_BP"
}
NR==1{next}
{
    id=$1;
    chr=$2;
    pos=$3;
    ref_len=$6;
    alt_len=$7;
    size_diff=$8;

    # 1-based template region:
    # from POS - flank to POS + REF_LEN - 1 + flank
    template_start=pos-flank;
    if(template_start < 1){template_start=1}

    template_end=pos+ref_len-1+flank;

    # BED coordinates
    bed_start=template_start-1;
    bed_end=template_end;

    template_len=template_end-template_start+1;

    # Variant position inside submitted NCBI template, 1-based
    variant_from=pos-template_start+1;
    variant_to=variant_from+ref_len-1;

    # Excluded region around variant
    excluded_from=variant_from-buffer;
    if(excluded_from < 1){excluded_from=1}

    excluded_to=variant_to+buffer;
    if(excluded_to > template_len){excluded_to=template_len}

    # Primer allowed ranges
    forward_from=1;
    forward_to=excluded_from-1;
    if(forward_to < 1){forward_to=1}

    reverse_from=excluded_to+1;
    if(reverse_from > template_len){reverse_from=template_len}

    reverse_to=template_len;

    # Primer3-style 0-based target and excluded region
    primer3_target_start=variant_from-1;
    primer3_target_length=ref_len;

    primer3_excluded_start=excluded_from-1;
    primer3_excluded_length=excluded_to-excluded_from+1;

    moka_minus_catimor=alt_len-ref_len;

    print id,chr,pos,ref_len,alt_len,size_diff,
          template_start,template_end,
          bed_start,bed_end,
          template_len,
          variant_from,variant_to,
          variant_from,variant_to,
          excluded_from,excluded_to,
          forward_from,forward_to,
          reverse_from,reverse_to,
          primer3_target_start "," primer3_target_length,
          primer3_excluded_start "," primer3_excluded_length,
          moka_minus_catimor
}' Car07C0316_candidate_indels.tsv \
> Car07C0316_candidate_indels.NCBI_ranges.tsv


awk 'BEGIN{FS=OFS="\t"} NR==1{next}
{
    id=$1;
    chr=$2;
    bed_start=$9;
    bed_end=$10;
    print chr,bed_start,bed_end,id
}' Car07C0316_candidate_indels.NCBI_ranges.tsv \
> Car07C0316_candidate_indels.flank300.bed



bedtools getfasta \
    -fi Timor2.5175.genome.fa \
    -bed Car07C0316_candidate_indels.flank300.bed \
    -name \
    -fo Car07C0316_candidate_indels.flank300.fa

mkdir -p NCBI_templates

awk '
/^>/{
    if(out){close(out)}
    header=$0
    name=substr($0,2)
    sub(/::.*/,"",name)
    out="NCBI_templates/" name ".flank300.fa"
}
{
    print > out
}' Car07C0316_candidate_indels.flank300.fa


cat > M2_6139130_NCBI_primers.fa <<'EOF'
>M2_Pair1_F
TCCTCCCCACATTTGTCAGTG
>M2_Pair1_R
AGAGGGAGAAAATCCTCCAAGT
>M2_Pair2_F
CCTCCCCACATTTGTCAGTGT
>M2_Pair2_R
GAGGGAGAAAATCCTCCAAGTG
>M2_Pair3_F
CCTCCTCCCCACATTTGTCAG
>M2_Pair3_R
AGGGAGAAAATCCTCCAAGTGAA
>M2_Pair4_F
CTCCTCCCCACATTTGTCAGT
>M2_Pair4_R
GGGAGAAAATCCTCCAAGTGA
>M2_Pair5_F
TCCTCCCCACATTTGTCAGT
>M2_Pair5_R
AGGGAGAAAATCCTCCAAGTG
>M2_Pair6_F
CCTCCCCACATTTGTCAGTG
>M2_Pair6_R
AGAGAGGGAGAAAATCCTCCAA
>M2_Pair7_F
CTCCCCACATTTGTCAGTGT
>M2_Pair7_R
GAGGGAGAAAATCCTCCAAGTGAA
>M2_Pair8_F
TCCCCCTCCTCCCCACATTT
>M2_Pair8_R
GAGAGGGAGAAAATCCTCCAAGTG
>M2_Pair9_F
CTCCCCACATTTGTCAGTGTT
>M2_Pair9_R
TAGAGAGGGAGAAAATCCTCCAA
>M2_Pair10_F
CCCTCCTCCCCACATTTGTCA
>M2_Pair10_R
TAGAGAGGGAGAAAATCCTCCAAGT
EOF

cat > M2_6139130_NCBI_primer_pairs.txt <<'EOF'
M2_Pair1	TCCTCCCCACATTTGTCAGTG	AGAGGGAGAAAATCCTCCAAGT
M2_Pair2	CCTCCCCACATTTGTCAGTGT	GAGGGAGAAAATCCTCCAAGTG
M2_Pair3	CCTCCTCCCCACATTTGTCAG	AGGGAGAAAATCCTCCAAGTGAA
M2_Pair4	CTCCTCCCCACATTTGTCAGT	GGGAGAAAATCCTCCAAGTGA
M2_Pair5	TCCTCCCCACATTTGTCAGT	AGGGAGAAAATCCTCCAAGTG
M2_Pair6	CCTCCCCACATTTGTCAGTG	AGAGAGGGAGAAAATCCTCCAA
M2_Pair7	CTCCCCACATTTGTCAGTGT	GAGGGAGAAAATCCTCCAAGTGAA
M2_Pair8	TCCCCCTCCTCCCCACATTT	GAGAGGGAGAAAATCCTCCAAGTG
M2_Pair9	CTCCCCACATTTGTCAGTGTT	TAGAGAGGGAGAAAATCCTCCAA
M2_Pair10	CCCTCCTCCCCACATTTGTCA	TAGAGAGGGAGAAAATCCTCCAAGT
EOF


cat > M3_5762479_NCBI_primers.fa <<'EOF'
>M3_Pair1_F
GTGGAGGTGATGCACTTGGA
>M3_Pair1_R
TCATGAGCGTCCTGCACATC
>M3_Pair2_F
AAGGGGTTCCAACTGAACGG
>M3_Pair2_R
TGATCATGAGCGTCCTGCAC
>M3_Pair3_F
CTGAACGGGTGGAGGTGATG
>M3_Pair3_R
CCTGATCATGAGCGTCCTGC
>M3_Pair4_F
GGTCATCGTCTCAAGCCGTA
>M3_Pair4_R
TGAGCGTCCTGCACATCAC
>M3_Pair5_F
ACTGAACGGGTGGAGGTGAT
>M3_Pair5_R
ATCATGAGCGTCCTGCACA
>M3_Pair6_F
GGAGGCAACCCAATTGTTCA
>M3_Pair6_R
AGGTCAAGAGAGCTCCCAGAA
>M3_Pair7_F
GGGTGGAGGTGATGCACTTG
>M3_Pair7_R
TTTCCTGATCATGAGCGTCCT
>M3_Pair8_F
GTGATGCACTTGGAGGACCC
>M3_Pair8_R
TCCTGCACATCACCACGC
>M3_Pair9_F
AACTGAACGGGTGGAGGTGA
>M3_Pair9_R
CATGAGCGTCCTGCACATC
>M3_Pair10_F
ACTTGGAGGACCCTACTTGC
>M3_Pair10_R
GAGCGTCCTGCACATCACC
EOF



cat > M4_primers.fa <<'EOF'
>M4_Pair1_F
CCTAGGGGTGAAATCGAGCC
>M4_Pair1_R
AGAAAAGAAGCAACTTGGCACT
>M4_Pair2_F
CGAGCTCGAATGCTGTGAGA
>M4_Pair2_R
AGCTACTCACCTTAACAACCCA
>M4_Pair3_F
CTAGGGGTGAAATCGAGCCG
>M4_Pair3_R
CCAAACCACTTGACAACAAACCT
>M4_Pair4_F
TCGAATGCTGTGAGAACCCG
>M4_Pair4_R
TCCAAACCACTTGACAACAAACC
>M4_Pair5_F
GCCACCTAGGGGTGAAATCG
>M4_Pair5_R
CCAAGAAAAGAAGCAACTTGGC
>M4_Pair6_F
TGAGCCACCTAGGGGTGAAA
>M4_Pair6_R
CCAAACCACTTGACAACAAACC
>M4_Pair7_F
CGAATGCTGTGAGAACCCGT
>M4_Pair7_R
ACCCAAGAAAAGAAGCAACTTGG
>M4_Pair8_F
GCTCGAATGCTGTGAGAACC
>M4_Pair8_R
AGCTACTCACCTTAACAACCCAA
>M4_Pair9_F
GGGTGAAATCGAGCCGAGTC
>M4_Pair9_R
CCAAGAAAAGAAGCAACTTGGCA
>M4_Pair10_F
ACCTAGGGGTGAAATCGAGC
>M4_Pair10_R
GAAAAGAAGCAACTTGGCACT
EOF

cat > M4_primer_pairs.txt <<'EOF'
M4_Pair1	CCTAGGGGTGAAATCGAGCC	AGAAAAGAAGCAACTTGGCACT
M4_Pair2	CGAGCTCGAATGCTGTGAGA	AGCTACTCACCTTAACAACCCA
M4_Pair3	CTAGGGGTGAAATCGAGCCG	CCAAACCACTTGACAACAAACCT
M4_Pair4	TCGAATGCTGTGAGAACCCG	TCCAAACCACTTGACAACAAACC
M4_Pair5	GCCACCTAGGGGTGAAATCG	CCAAGAAAAGAAGCAACTTGGC
M4_Pair6	TGAGCCACCTAGGGGTGAAA	CCAAACCACTTGACAACAAACC
M4_Pair7	CGAATGCTGTGAGAACCCGT	ACCCAAGAAAAGAAGCAACTTGG
M4_Pair8	GCTCGAATGCTGTGAGAACC	AGCTACTCACCTTAACAACCCAA
M4_Pair9	GGGTGAAATCGAGCCGAGTC	CCAAGAAAAGAAGCAACTTGGCA
M4_Pair10	ACCTAGGGGTGAAATCGAGC	GAAAAGAAGCAACTTGGCACT
EOF

cat > M5_primers.fa <<'EOF'
>M5_Pair1_F
CAAATGCATGGTCCGGCAAA
>M5_Pair1_R
GCACAGGAGTCTTAGCTTCCA
>M5_Pair2_F
GGGGTGAATGGCCCTCAATA
>M5_Pair2_R
AACCAAACTCAAGACCGTGC
>M5_Pair3_F
CGAGCAAACCTTGGGGTGAA
>M5_Pair3_R
AGACCGTGCAACAGCCAAAA
>M5_Pair4_F
TCGAGCAAACCTTGGGGTG
>M5_Pair4_R
CCGTGCAACAGCCAAAACAC
>M5_Pair5_F
TTGGAAAGACCGAGCAGCTT
>M5_Pair5_R
GCACAGGAGTCTTAGCTTCCAA
>M5_Pair6_F
GAGCAAACCTTGGGGTGAATG
>M5_Pair6_R
CCAAACTCAAGACCGTGCAAC
>M5_Pair7_F
GGGGTGAATGGCCCTCAAT
>M5_Pair7_R
AACTCAAGACCGTGCAACAG
>M5_Pair8_F
TCTCGAGCAAACCTTGGGG
>M5_Pair8_R
AAACCAAACTCAAGACCGTGC
>M5_Pair9_F
GTCCACAAATGCATGGTCCG
>M5_Pair9_R
TGCACAGGAGTCTTAGCTTC
>M5_Pair10_F
CCCTCCTCCCCACATTTGTCA
>M5_Pair10_R
TAGAGAGGGAGAAAATCCTCCAAGT
EOF

cat > M5_primer_pairs.txt <<'EOF'
M5_Pair1	CAAATGCATGGTCCGGCAAA	GCACAGGAGTCTTAGCTTCCA
M5_Pair2	GGGGTGAATGGCCCTCAATA	AACCAAACTCAAGACCGTGC
M5_Pair3	CGAGCAAACCTTGGGGTGAA	AGACCGTGCAACAGCCAAAA
M5_Pair4	TCGAGCAAACCTTGGGGTG	CCGTGCAACAGCCAAAACAC
M5_Pair5	TTGGAAAGACCGAGCAGCTT	GCACAGGAGTCTTAGCTTCCAA
M5_Pair6	GAGCAAACCTTGGGGTGAATG	CCAAACTCAAGACCGTGCAAC
M5_Pair7	GGGGTGAATGGCCCTCAAT	AACTCAAGACCGTGCAACAG
M5_Pair8	TCTCGAGCAAACCTTGGGG	AAACCAAACTCAAGACCGTGC
M5_Pair9	GTCCACAAATGCATGGTCCG	TGCACAGGAGTCTTAGCTTC
M5_Pair10	CCCTCCTCCCCACATTTGTCA	TAGAGAGGGAGAAAATCCTCCAAGT
EOF


cat > M6_primers.fa <<'EOF'
>M6_Pair1_F
TGGCACACTAGAAACCAAGCA
>M6_Pair1_R
CCTGTTTTCGACCAGCAAGC
>M6_Pair2_F
GGCACACTAGAAACCAAGCAC
>M6_Pair2_R
CCAGTCCCTGTTTTCGACCA
>M6_Pair3_F
TGGCACACTAGAAACCAAGC
>M6_Pair3_R
TCCAGTCCCTGTTTTCGACC
>M6_Pair4_F
TTTGGGGCAAGACACGATGA
>M6_Pair4_R
CCACAAGACTTCATCCCCATCA
>M6_Pair5_F
GGGAAAAAGGATGGGAAGACCT
>M6_Pair5_R
CCCTGTTTTCGACCAGCAAG
>M6_Pair6_F
TGGACAAGTGGCACACTAGAAA
>M6_Pair6_R
ATCCAGTCCCTGTTTTCGACC
>M6_Pair7_F
TTGGACAAGTGGCACACTAGAA
>M6_Pair7_R
CTGTTTTCGACCAGCAAGCAA
>M6_Pair8_F
GCACACTAGAAACCAAGCACT
>M6_Pair8_R
TGTTTTCGACCAGCAAGCAA
>M6_Pair9_F
GGGGCAAGACACGATGAAAA
>M6_Pair9_R
TTCGACCAGCAAGCAAAAATGT
>M6_Pair10_F
ATTTGGGGCAAGACACGATGA
>M6_Pair10_R
TCCACAAGACTTCATCCCCATC
EOF

cat > M6_primer_pairs.txt <<'EOF'
M6_Pair1	TGGCACACTAGAAACCAAGCA	CCTGTTTTCGACCAGCAAGC
M6_Pair2	GGCACACTAGAAACCAAGCAC	CCAGTCCCTGTTTTCGACCA
M6_Pair3	TGGCACACTAGAAACCAAGC	TCCAGTCCCTGTTTTCGACC
M6_Pair4	TTTGGGGCAAGACACGATGA	CCACAAGACTTCATCCCCATCA
M6_Pair5	GGGAAAAAGGATGGGAAGACCT	CCCTGTTTTCGACCAGCAAG
M6_Pair6	TGGACAAGTGGCACACTAGAAA	ATCCAGTCCCTGTTTTCGACC
M6_Pair7	TTGGACAAGTGGCACACTAGAA	CTGTTTTCGACCAGCAAGCAA
M6_Pair8	GCACACTAGAAACCAAGCACT	TGTTTTCGACCAGCAAGCAA
M6_Pair9	GGGGCAAGACACGATGAAAA	TTCGACCAGCAAGCAAAAATGT
M6_Pair10	ATTTGGGGCAAGACACGATGA	TCCACAAGACTTCATCCCCATC
EOF