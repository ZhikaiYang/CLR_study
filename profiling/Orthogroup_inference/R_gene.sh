# /project/coffea_pangenome/CLR/R_gene

module load orthofinder

mkdir -p /project/coffea_pangenome/CLR/R_gene/orthofinder_input

cp /project/coffea_pangenome/CLR/R_gene/Timor2.pep.fa /project/coffea_pangenome/CLR/R_gene/orthofinder_input/Catimor2.fa
cp /project/coffea_pangenome/CLR/R_gene/Moka.pep.fa     /project/coffea_pangenome/CLR/R_gene/orthofinder_input/Moka.fa

orthofinder -f /project/coffea_pangenome/CLR/R_gene/orthofinder_input -t 16 -a 16 \
  -o /project/coffea_pangenome/CLR/R_gene/orthofinder_results


mkdir -p task2_RGA/{input,scripts,results}

cp RGA.Timor2.RGA.candidates.lst task2_RGA/input/
cp RGA.Moka.RGA.candidates.lst task2_RGA/input/
cp Catimor2_BSA_QTL_gene_ids.txt task2_RGA/input/
cp Moka_BSA_QTL_gene_ids.txt task2_RGA/input/
cp orthofinder_results/Results_Sep02/Orthogroups/Orthogroups.tsv task2_RGA/input/

#task2_RGA/scripts/rga_qtl_overlap_summary.py

python task2_RGA/scripts/rga_qtl_overlap_summary.py \
  --cat-rga task2_RGA/input/RGA.Timor2.RGA.candidates.lst \
  --moka-rga task2_RGA/input/RGA.Moka.RGA.candidates.lst \
  --cat-qtl-genes task2_RGA/input/Catimor2_BSA_QTL_gene_ids.txt \
  --moka-qtl-genes task2_RGA/input/Moka_BSA_QTL_gene_ids.txt \
  --outdir task2_RGA/results

#task2_RGA/scripts/compare_RGA_orthogroups.py
python task2_RGA/scripts/compare_RGA_orthogroups.py \
  --orthogroups task2_RGA/input/Orthogroups.tsv \
  --cat-rga task2_RGA/input/RGA.Timor2.RGA.candidates.lst \
  --moka-rga task2_RGA/input/RGA.Moka.RGA.candidates.lst \
  --cat-qtl-genes task2_RGA/input/Catimor2_BSA_QTL_gene_ids.txt \
  --moka-qtl-genes task2_RGA/input/Moka_BSA_QTL_gene_ids.txt \
  --cat-column Catimor2 \
  --moka-column Moka \
  --candidate Car07C0316 \
  --outdir task2_RGA/results



# Make gene lists manually from the candidate report
cat > task2_RGA/results/Car07C0316_orthogroup_Catimor2_genes.txt << EOF
Car07C0316
Car07E2663
EOF

cat > task2_RGA/results/Car07C0316_orthogroup_Moka_genes.txt << EOF
Car07C0215
Car07C0216
Car07C0225
Car07C0235
Car07C0236
Car07C0246
Car07C0255
EOF

module load seqkit
seqkit grep -f task2_RGA/results/Car07C0316_orthogroup_Catimor2_genes.txt \
  Timor2.pep.fa \
  > task2_RGA/results/Car07C0316_orthogroup.Catimor2.pep.fa

seqkit grep -f task2_RGA/results/Car07C0316_orthogroup_Moka_genes.txt \
  Moka.pep.fa \
  > task2_RGA/results/Car07C0316_orthogroup.Moka.pep.fa

cat task2_RGA/results/Car07C0316_orthogroup.Catimor2.pep.fa \
    task2_RGA/results/Car07C0316_orthogroup.Moka.pep.fa \
    > task2_RGA/results/Car07C0316_orthogroup.all.pep.fa

module load hmmer3/3.4
hmmscan \
  --domtblout task2_RGA/results/Car07C0316_orthogroup.pfam.domtblout \
  Pfam-A.hmm \
  task2_RGA/results/Car07C0316_orthogroup.all.pep.fa \
  > task2_RGA/results/Car07C0316_orthogroup.hmmscan.log


python task2_RGA/scripts/classify_RGA_orthogroups.py

awk -F'\t' 'NR==1 || $NF=="Catimor2_QTL_RGA_only"' \
  task2_RGA/results/Catimor2_Moka_RGA_orthogroup_categories.tsv \
  > task2_RGA/results/priority_Catimor2_QTL_RGA_only.tsv