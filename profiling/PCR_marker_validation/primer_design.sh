

cd /project/coffea_pangenome/CLR/Catimor.5175/
module load samtools 
module load blast+

blastn -db catimor_db -query initial_primers_for_Car07C0316.fa -out initial_primers_for_Car07C0316_hits.txt -outfmt "6 qseqid sseqid pident length sstart send" -task blastn-short

#blast against moka
blastn -db /project/coffea_pangenome/CLR/Mokka/moka_db -query initial_primers_for_Car07C0316.fa -out initial_primers_for_Car07C0316_hits_moka_db.txt -outfmt "6 qseqid sseqid pident length sstart send" -task blastn-short



##redesign for 35bp indel:
blastn \
    -task blastn-short \
    -query Car07C0316_35bp_NCBI_primers.fa \
    -db catimor_db \
    -out Car07C0316_35bp_NCBI_primers_vs_Catimor2.tsv \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen" \
    -dust no \
    -word_size 7 \
    -evalue 1000

blastn \
    -task blastn-short \
    -query Car07C0316_35bp_NCBI_primers.fa \
    -db /project/coffea_pangenome/CLR/Mokka/moka_db \
    -out Car07C0316_35bp_NCBI_primers_vs_Moka.tsv \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen" \
    -dust no \
    -word_size 7 \
    -evalue 1000


awk 'BEGIN{OFS="\t"} $4 >= $13-2 && $3 >= 90' \
Car07C0316_35bp_NCBI_primers_vs_Catimor2.tsv \
> Car07C0316_35bp_NCBI_primers_vs_Catimor2.strong_hits.tsv

awk 'BEGIN{OFS="\t"} $4 >= $13-2 && $3 >= 90' \
Car07C0316_35bp_NCBI_primers_vs_Moka.tsv \
> Car07C0316_35bp_NCBI_primers_vs_Moka.strong_hits.tsv


cat > Pair5_primersearch.txt <<EOF
Pair5	GGGACCTTTTCCAGCTCCTT	GCTGCTCAATCTTGAAGTGCTTA
EOF

module load emboss

primersearch \
    -seqall Timor2.5175.genome.fa \
    -infile Pair5_primersearch.txt \
    -mismatchpercent 10 \
    -outfile Pair5_primersearch_Catimor2.out


primersearch \
    -seqall /project/coffea_pangenome/CLR/Mokka/Moka.genome.fa \
    -infile Pair5_primersearch.txt \
    -mismatchpercent 10 \
    -outfile Pair5_primersearch_Moka.out

awk '/^Primer name/ {print} /^Amplimer / { p=1; buf="" } p { buf=buf $0 ORS } /Amplimer length:/ { if ($(NF-1) <= 2000) printf "%s", buf; p=0 }' Pair5_primersearch_Catimor2.out > Pair5_primersearch_Catimor2.filtered.out

awk '/^Primer name/ {print} /^Amplimer / { p=1; buf="" } p { buf=buf $0 ORS } /Amplimer length:/ { if ($(NF-1) <= 2000) printf "%s", buf; p=0 }' Pair5_primersearch_Moka.out > Pair5_primersearch_Moka.filtered.out



#####

blastn \
    -task blastn-short \
    -query M2_6139130_NCBI_primers.fa \
    -db catimor_db \
    -out M2_6139130_NCBI_primers_vs_Catimor2.tsv \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen" \
    -dust no \
    -word_size 7 \
    -evalue 1000


blastn \
    -task blastn-short \
    -query M2_6139130_NCBI_primers.fa \
    -db /project/coffea_pangenome/CLR/Mokka/moka_db \
    -out M2_6139130_NCBI_primers_vs_Moka.tsv \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen" \
    -dust no \
    -word_size 7 \
    -evalue 1000


awk 'BEGIN{OFS="\t"} $4 >= $13-2 && $3 >= 90' \
M2_6139130_NCBI_primers_vs_Catimor2.tsv \
> M2_6139130_NCBI_primers_vs_Catimor2.strong_hits.tsv


awk 'BEGIN{OFS="\t"} $4 >= $13-2 && $3 >= 90' \
M2_6139130_NCBI_primers_vs_Moka.tsv \
> M2_6139130_NCBI_primers_vs_Moka.strong_hits.tsv

cat > M2_Pair3_primersearch.txt <<EOF
M2_Pair3	CCTCCTCCCCACATTTGTCAG	AGGGAGAAAATCCTCCAAGTGAA
EOF


primersearch \
    -seqall Timor2.5175.genome.fa \
    -infile M2_Pair3_primersearch.txt \
    -mismatchpercent 10 \
    -outfile M2_Pair3_primersearch_Catimor2.out


primersearch \
    -seqall /project/coffea_pangenome/CLR/Mokka/Moka.genome.fa \
    -infile M2_Pair3_primersearch.txt \
    -mismatchpercent 10 \
    -outfile M2_Pair3_primersearch_Moka.out


#####

blastn \
    -task blastn-short \
    -query M3_5762479_NCBI_primers.fa \
    -db catimor_db \
    -out M3_5762479_NCBI_primers_vs_Catimor2.tsv \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen" \
    -dust no \
    -word_size 7 \
    -evalue 1000

blastn \
    -task blastn-short \
    -query M3_5762479_NCBI_primers.fa \
    -db /project/coffea_pangenome/CLR/Mokka/moka_db \
    -out M3_5762479_NCBI_primers_vs_Moka.tsv \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen" \
    -dust no \
    -word_size 7 \
    -evalue 1000


awk 'BEGIN{OFS="\t"} $4 >= $13-2 && $3 >= 90' \
M3_5762479_NCBI_primers_vs_Catimor2.tsv \
> M3_5762479_NCBI_primers_vs_Catimor2.strong_hits.tsv


awk 'BEGIN{OFS="\t"} $4 >= $13-2 && $3 >= 90' \
M3_5762479_NCBI_primers_vs_Moka.tsv \
> M3_5762479_NCBI_primers_vs_Moka.strong_hits.tsv


cat > M3_Pair1_primersearch.txt <<EOF
M3_Pair1	GTGGAGGTGATGCACTTGGA	TCATGAGCGTCCTGCACATC
EOF

primersearch \
    -seqall Timor2.5175.genome.fa \
    -infile M3_Pair1_primersearch.txt \
    -mismatchpercent 10 \
    -outfile M3_Pair1_primersearch_Catimor2.out


primersearch \
    -seqall /project/coffea_pangenome/CLR/Mokka/Moka.genome.fa \
    -infile M3_Pair1_primersearch.txt \
    -mismatchpercent 10 \
    -outfile M3_Pair1_primersearch_Moka.out

#####

blastn \
    -task blastn-short \
    -query M4_primers.fa \
    -db catimor_db \
    -out M4_primers_vs_Catimor2.tsv \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen" \
    -dust no \
    -word_size 7 \
    -evalue 1000

blastn \
    -task blastn-short \
    -query M4_primers.fa \
    -db /project/coffea_pangenome/CLR/Mokka/moka_db \
    -out M4_primers_vs_Moka.tsv \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen" \
    -dust no \
    -word_size 7 \
    -evalue 1000

awk 'BEGIN{OFS="\t"} $4 >= $13-2 && $3 >= 90' \
M4_primers_vs_Catimor2.tsv \
> M4_primers_vs_Catimor2.strong_hits.tsv


awk 'BEGIN{OFS="\t"} $4 >= $13-2 && $3 >= 90' \
M4_primers_vs_Moka.tsv \
> M4_primers_vs_Moka.strong_hits.tsv


# Against Catimor2
primersearch \
    -seqall Timor2.5175.genome.fa \
    -infile M4_primer_pairs.txt \
    -mismatchpercent 10 \
    -outfile M4_primersearch_Catimor2.out

# Against Moka
primersearch \
    -seqall /project/coffea_pangenome/CLR/Mokka/Moka.genome.fa \
    -infile M4_primer_pairs.txt \
    -mismatchpercent 10 \
    -outfile M4_primersearch_Moka.out



awk '/^Primer name/ {print} /^Amplimer / { p=1; buf="" } p { buf=buf $0 ORS } /Amplimer length:/ { if ($(NF-1) <= 2000) printf "%s", buf; p=0 }' M4_primersearch_Catimor2.out > M4_primersearch_Catimor2.filtered.out

awk '/^Primer name/ {print} /^Amplimer / { p=1; buf="" } p { buf=buf $0 ORS } /Amplimer length:/ { if ($(NF-1) <= 2000) printf "%s", buf; p=0 }' M4_primersearch_Moka.out > M4_primersearch_Moka.filtered.out
#####


#####

blastn \
    -task blastn-short \
    -query M5_primers.fa \
    -db catimor_db \
    -out M5_primers_vs_Catimor2.tsv \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen" \
    -dust no \
    -word_size 7 \
    -evalue 1000

blastn \
    -task blastn-short \
    -query M5_primers.fa \
    -db /project/coffea_pangenome/CLR/Mokka/moka_db \
    -out M5_primers_vs_Moka.tsv \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen" \
    -dust no \
    -word_size 7 \
    -evalue 1000

awk 'BEGIN{OFS="\t"} $4 >= $13-2 && $3 >= 90' \
M5_primers_vs_Catimor2.tsv \
> M5_primers_vs_Catimor2.strong_hits.tsv


awk 'BEGIN{OFS="\t"} $4 >= $13-2 && $3 >= 90' \
M5_primers_vs_Moka.tsv \
> M5_primers_vs_Moka.strong_hits.tsv


# Against Catimor2
primersearch \
    -seqall Timor2.5175.genome.fa \
    -infile M5_primer_pairs.txt \
    -mismatchpercent 10 \
    -outfile M5_primersearch_Catimor2.out

# Against Moka
primersearch \
    -seqall /project/coffea_pangenome/CLR/Mokka/Moka.genome.fa \
    -infile M5_primer_pairs.txt \
    -mismatchpercent 10 \
    -outfile M5_primersearch_Moka.out



awk '/^Primer name/ {print} /^Amplimer / { p=1; buf="" } p { buf=buf $0 ORS } /Amplimer length:/ { if ($(NF-1) <= 2000) printf "%s", buf; p=0 }' M5_primersearch_Catimor2.out > M5_primersearch_Catimor2.filtered.out

awk '/^Primer name/ {print} /^Amplimer / { p=1; buf="" } p { buf=buf $0 ORS } /Amplimer length:/ { if ($(NF-1) <= 2000) printf "%s", buf; p=0 }' M5_primersearch_Moka.out > M5_primersearch_Moka.filtered.out
#####


#####

blastn \
    -task blastn-short \
    -query M6_primers.fa \
    -db catimor_db \
    -out M6_primers_vs_Catimor2.tsv \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen" \
    -dust no \
    -word_size 7 \
    -evalue 1000

blastn \
    -task blastn-short \
    -query M6_primers.fa \
    -db /project/coffea_pangenome/CLR/Mokka/moka_db \
    -out M6_primers_vs_Moka.tsv \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen" \
    -dust no \
    -word_size 7 \
    -evalue 1000

awk 'BEGIN{OFS="\t"} $4 >= $13-2 && $3 >= 90' \
M6_primers_vs_Catimor2.tsv \
> M6_primers_vs_Catimor2.strong_hits.tsv


awk 'BEGIN{OFS="\t"} $4 >= $13-2 && $3 >= 90' \
M6_primers_vs_Moka.tsv \
> M6_primers_vs_Moka.strong_hits.tsv


# Against Catimor2
primersearch \
    -seqall Timor2.5175.genome.fa \
    -infile M6_primer_pairs.txt \
    -mismatchpercent 10 \
    -outfile M6_primersearch_Catimor2.out

# Against Moka
primersearch \
    -seqall /project/coffea_pangenome/CLR/Mokka/Moka.genome.fa \
    -infile M6_primer_pairs.txt \
    -mismatchpercent 10 \
    -outfile M6_primersearch_Moka.out



awk '/^Primer name/ {print} /^Amplimer / { p=1; buf="" } p { buf=buf $0 ORS } /Amplimer length:/ { if ($(NF-1) <= 2000) printf "%s", buf; p=0 }' M6_primersearch_Catimor2.out > M6_primersearch_Catimor2.filtered.out

awk '/^Primer name/ {print} /^Amplimer / { p=1; buf="" } p { buf=buf $0 ORS } /Amplimer length:/ { if ($(NF-1) <= 2000) printf "%s", buf; p=0 }' M6_primersearch_Moka.out > M6_primersearch_Moka.filtered.out
#####




