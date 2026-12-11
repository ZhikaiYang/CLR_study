# /project/coffea_pangenome/CLR/R_gene

python extract_gene_positions.py /project/coffea_pangenome/CLR/Catimor.5175/Timor2.gene.gff orthogroup_genes.tsv Catimor2 Catimor2_orthogroup_positions.tsv

python extract_gene_positions.py /project/coffea_pangenome/CLR/Mokka/Moka.gene.gff orthogroup_genes.tsv Moka Moka_orthogroup_positions.tsv

cat Catimor2_orthogroup_positions.tsv > coffee_orthogroup_positions.tsv
tail -n +2 Moka_orthogroup_positions.tsv >> coffee_orthogroup_positions.tsv


cut -f1,2 /project/coffea_pangenome/CLR/Comparative_analysis/syri_zky/Catimor2.chrlen | awk 'BEGIN{OFS="\t"; print "species","chrom","length"} {print "Catimor2",$1,$2}' > Catimor2_chr_lengths.tsv

cut -f1,2 /project/coffea_pangenome/CLR/Comparative_analysis/syri_zky/Moka.chrlen | awk 'BEGIN{OFS="\t"; print "species","chrom","length"} {print "Moka",$1,$2}' > Moka_chr_lengths.tsv


cat Catimor2_chr_lengths.tsv > coffee_chr_lengths.tsv
tail -n +2 Moka_chr_lengths.tsv >> coffee_chr_lengths.tsv



###################

python extract_coffee_gene_positions.py /project/coffea_pangenome/CLR/Catimor.5175/Timor2.gene.gff coffee_extreme_orthogroups.tsv Catimor2 Catimor2_all_orthogroup_positions.tsv

python extract_coffee_gene_positions.py /project/coffea_pangenome/CLR/Mokka/Moka.gene.gff coffee_extreme_orthogroups.tsv Moka Moka_all_orthogroup_positions.tsv

cat Catimor2_all_orthogroup_positions.tsv > coffee_all_orthogroup_positions.tsv
tail -n +2 Moka_all_orthogroup_positions.tsv >> coffee_all_orthogroup_positions.tsv



##########################################################

cp /project/coffea_pangenome/Flowering/genomes/Catimor2/Timor2.cds.fa ./
cp /project/coffea_pangenome/Flowering/genomes/Catimor2/Timor2.gene.gff ./

cp /project/coffea_pangenome/Flowering/genomes/Moka/Moka.gene.gff ./
cp /project/coffea_pangenome/Flowering/genomes/Moka/Moka.cds.fa ./



module load miniconda

conda create -p /project/coffea_pangenome/CLR/envs/mcscanx_kaks \
  -c conda-forge -c bioconda \
  python=3.10 biopython pandas diamond mafft perl perl-bioperl mcscanx kakscalculator2 seqkit


# To activate this environment, use                                                                                                   
#                                                                                                                                     
#     $ conda activate /project/coffea_pangenome/CLR/envs/mcscanx_kaks                                                                
#                                                                                                                                     
# To deactivate an active environment, use                                                                                            
#                                                                                                                                     
#     $ conda deactivate  


conda search -c bioconda paraat


mkdir -p /project/coffea_pangenome/CLR/tools
cd /project/coffea_pangenome/CLR/tools

tar -xvzf ParaAT2.0.tar.gz



############################
source /project/coffea_pangenome/CLR/load_mcscanx_kaks_env.sh


python normalize_prefix_fasta.py Timor2.pep.fa Cat Timor2.pep.pref.fa
python normalize_prefix_fasta.py Moka.pep.fa Mok Moka.pep.pref.fa

python normalize_prefix_fasta.py Timor2.cds.fa Cat Timor2.cds.pref.fa
python normalize_prefix_fasta.py Moka.cds.fa Mok Moka.cds.pref.fa


cat Timor2.pep.pref.fa Moka.pep.pref.fa > coffee.pep.fa
cat Timor2.cds.pref.fa Moka.cds.pref.fa > coffee.cds.fa

grep ">" coffee.pep.fa | head
grep ">" coffee.cds.fa | head

python gff_to_mcscanx_gff_no_pandas.py Timor2.gene.gff Cat Timor2.mcscanx.gff
python gff_to_mcscanx_gff_no_pandas.py Moka.gene.gff Mok Moka.mcscanx.gff

cat Timor2.mcscanx.gff Moka.mcscanx.gff > coffee.gff

diamond makedb --in coffee.pep.fa -d coffee

diamond blastp \
  -d coffee \
  -q coffee.pep.fa \
  -o coffee.raw.blast \
  --outfmt 6 \
  --evalue 1e-5 \
  --max-target-seqs 100 \
  --sensitive \
  -p 16

awk '$1 != $2' coffee.raw.blast > coffee.blast

MCScanX coffee

grep "Number of collinear genes" coffee.collinearity
grep "Number of all genes" coffee.collinearity

python extract_target_synteny_from_mcscanx.py \
  coffee.collinearity \
  coffee.gff \
  coffee_extreme_orthogroups.tsv \
  coffee_three_orthogroups

#Interpret MCScanX output
column -t coffee_three_orthogroups.target_synteny_status.tsv | less -S

column -t coffee_three_orthogroups.target_target_pairs_in_synteny.tsv | less -S

cut -f1,2 coffee_three_orthogroups.target_target_pairs_in_synteny.tsv | sort | uniq -c

###########Prepare pairs for Ka/Ks
awk -F'\t' 'NR > 1 && $2 == "direct_anchor" {print $6"\t"$7}' \
  coffee_three_orthogroups.target_target_pairs_in_synteny.tsv \
  | sort -u > kaks_pairs.direct_anchor.txt

cat kaks_pairs.direct_anchor.txt
wc -l kaks_pairs.direct_anchor.txt


awk -F'\t' 'NR > 1 {print $6"\t"$7}' \
  coffee_three_orthogroups.target_target_pairs_in_synteny.tsv \
  | sort -u > kaks_pairs.same_block.txt


############Run ParaAT to generate codon alignments

mkdir -p ParaAT_direct_anchor

echo 6 > proc


ParaAT.pl \
  -h kaks_pairs.direct_anchor.txt \
  -n coffee.cds.fa \
  -a coffee.pep.fa \
  -p proc \
  -o ParaAT_direct_anchor \
  -m mafft \
  -f axt


#Check whether all direct-anchor IDs are present
#Before or after rerunning, confirm all 6 unique genes are in both FASTA files.
awk '{print $1; print $2}' kaks_pairs.direct_anchor.txt | sort -u > direct_anchor.ids

#Check protein IDs:
grep "^>" coffee.pep.fa | sed 's/^>//' | awk '{print $1}' | sort -u > pep.ids

echo "Missing from protein FASTA:"
comm -23 direct_anchor.ids pep.ids

#Check CDS IDs:
grep "^>" coffee.cds.fa | sed 's/^>//' | awk '{print $1}' | sort -u > cds.ids

echo "Missing from CDS FASTA:"
comm -23 direct_anchor.ids cds.ids

#######################Calculate Ka/Ks using KaKs_Calculator
mkdir -p KaKs_direct_anchor

for f in ParaAT_direct_anchor/*.axt
do
    base=$(basename "$f" .axt)
    KaKs_Calculator \
      -i "$f" \
      -o "KaKs_direct_anchor/${base}.kaks" \
      -m YN
done
########################################################
mkdir -p KaKs_direct_anchor

KAKS=$(command -v KaKs_Calculator || command -v KaKs_Calculator2 || true)

echo "$KAKS"

for f in $(find ParaAT_direct_anchor -type f -name "*.axt")
do
    base=$(basename "$f" .axt)

    "$KAKS" \
      -i "$f" \
      -o "KaKs_direct_anchor/${base}.kaks" \
      -m YN
done

############Combine Ka/Ks results
first=1

for f in KaKs_direct_anchor/*.kaks
do
    if [ "$first" -eq 1 ]; then
        cat "$f" > coffee_direct_anchor_KaKs.combined.tsv
        first=0
    else
        tail -n +2 "$f" >> coffee_direct_anchor_KaKs.combined.tsv
    fi
done

column -t coffee_direct_anchor_KaKs.combined.tsv | less -S
#######################Add orthogroup information to Ka/Ks table

python annotate_kaks_with_orthogroup.py \
  coffee_direct_anchor_KaKs.combined.tsv \
  coffee_three_orthogroups.target_target_pairs_in_synteny.tsv \
  coffee_direct_anchor_KaKs.annotated.tsv

column -t coffee_direct_anchor_KaKs.annotated.tsv | less -S

#######################Filter unreliable Ka/Ks values
python - <<'PY'
import pandas as pd
import numpy as np

infile = "coffee_direct_anchor_KaKs.annotated.tsv"
outfile = "coffee_direct_anchor_KaKs.filtered.tsv"

df = pd.read_csv(infile, sep="\t")

for col in ["Ka", "Ks", "Ka/Ks", "P-Value(Fisher)"]:
    if col in df.columns:
        df[col] = pd.to_numeric(df[col], errors="coerce")

filtered = df[
    df["Ka"].notna() &
    df["Ks"].notna() &
    df["Ka/Ks"].notna() &
    (df["Ks"] > 0.001) &
    (df["Ks"] < 2)
].copy()

filtered.to_csv(outfile, sep="\t", index=False)

print("Original pairs:", len(df))
print("Filtered pairs:", len(filtered))
print("Wrote:", outfile)
PY

##############Summarize Ka/Ks by orthogroup

python - <<'PY'
import pandas as pd

df = pd.read_csv("coffee_direct_anchor_KaKs.filtered.tsv", sep="\t")

for col in ["Ka", "Ks", "Ka/Ks"]:
    df[col] = pd.to_numeric(df[col], errors="coerce")

summary = df.groupby("orthogroup").agg(
    n_pairs=("Sequence", "count"),
    mean_Ka=("Ka", "mean"),
    median_Ka=("Ka", "median"),
    mean_Ks=("Ks", "mean"),
    median_Ks=("Ks", "median"),
    mean_KaKs=("Ka/Ks", "mean"),
    median_KaKs=("Ka/Ks", "median")
).reset_index()

summary.to_csv("coffee_direct_anchor_KaKs.summary_by_orthogroup.tsv", sep="\t", index=False)

print(summary)
PY


############################## Ka/Ks for 204 same-block pairs

awk 'NF >= 2 {print $1"\t"$2}' kaks_pairs.same_block.txt > kaks_pairs.same_block.clean.txt

#####Run ParaAT
ParaAT.pl \
  -h kaks_pairs.same_block.clean.txt \
  -n coffee.cds.fa \
  -a coffee.pep.fa \
  -p proc \
  -o ParaAT_same_block \
  -m mafft \
  -f axt

find ParaAT_same_block -type f -name "*.axt" | wc -l


########Run KaKs_Calculator

mkdir -p KaKs_same_block

KAKS=$(command -v KaKs_Calculator || command -v KaKs_Calculator2 || true)

if [ -z "$KAKS" ]; then
    echo "ERROR: KaKs_Calculator not found"
    exit 1
fi

for f in $(find ParaAT_same_block -type f -name "*.axt")
do
    base=$(basename "$f" .axt)

    "$KAKS" \
      -i "$f" \
      -o "KaKs_same_block/${base}.kaks" \
      -m YN
done

#########Combine same-block results
first=1

for f in KaKs_same_block/*.kaks
do
    if [ "$first" -eq 1 ]; then
        cat "$f" > coffee_same_block_KaKs.combined.tsv
        first=0
    else
        tail -n +2 "$f" >> coffee_same_block_KaKs.combined.tsv
    fi
done


#######################Add orthogroup information to Ka/Ks table

python annotate_kaks_with_orthogroup.py \
  coffee_same_block_KaKs.combined.tsv \
  coffee_three_orthogroups.target_target_pairs_in_synteny.tsv \
  coffee_same_block_KaKs.annotated.tsv


####Filter same-block results
python - <<'PY'
import pandas as pd

infile = "coffee_same_block_KaKs.annotated.tsv"
outfile = "coffee_same_block_KaKs.filtered.tsv"

df = pd.read_csv(infile, sep="\t")

for col in ["Ka", "Ks", "Ka/Ks", "P-Value(Fisher)"]:
    if col in df.columns:
        df[col] = pd.to_numeric(df[col], errors="coerce")

filtered = df[
    df["Ka"].notna() &
    df["Ks"].notna() &
    df["Ka/Ks"].notna() &
    (df["Ks"] > 0.001) &
    (df["Ks"] < 2)
].copy()

filtered.to_csv(outfile, sep="\t", index=False)

print("Original pairs:", len(df))
print("Filtered pairs:", len(filtered))
print("Wrote:", outfile)
PY


#############################################################Combine direct-anchor and same-block Ka/Ks results

python - <<'PY'
import pandas as pd

files = []

for f in [
    "coffee_direct_anchor_KaKs.filtered.tsv",
    "coffee_same_block_KaKs.filtered.tsv"
]:
    try:
        df = pd.read_csv(f, sep="\t")
        files.append(df)
        print(f, len(df))
    except FileNotFoundError:
        print("Missing:", f)

out = pd.concat(files, ignore_index=True)

# Remove duplicate Sequence rows if any
out = out.drop_duplicates(subset=["Sequence", "Method"])

out.to_csv("coffee_all_syntenic_KaKs.filtered.tsv", sep="\t", index=False)

print("Total combined filtered pairs:", len(out))
print("Wrote coffee_all_syntenic_KaKs.filtered.tsv")
PY



##################################### Extract proteins for your three orthogroups

awk 'NR > 1 {
    if ($1 == "Catimor2" || $1 == "Timor2") print "Cat_"$3;
    else if ($1 == "Moka") print "Mok_"$3;
}' coffee_extreme_orthogroups.tsv | sort -u > three_orthogroups.prefixed.ids

head three_orthogroups.prefixed.ids
wc -l three_orthogroups.prefixed.ids

python extract_fasta_by_id.py \
  three_orthogroups.prefixed.ids \
  coffee.pep.fa \
  three_orthogroups.pep.fa

grep -c "^>" three_orthogroups.pep.fa


########Build protein alignment
mafft --auto three_orthogroups.pep.fa > three_orthogroups.pep.mafft.fa

############Build tree
module load fasttreemp

FastTree three_orthogroups.pep.mafft.fa > three_orthogroups.FastTree.nwk


############## Prepare tip metadata
python - <<'PY'
import pandas as pd

targets = pd.read_csv("coffee_extreme_orthogroups.tsv", sep="\t")

rows = []

for _, r in targets.iterrows():
    species = r["species"]
    gene = r["gene"]

    if species in ["Catimor2", "Timor2"]:
        pref = "Cat_" + gene
    elif species == "Moka":
        pref = "Mok_" + gene
    else:
        pref = gene

    rows.append({
        "label": pref,
        "species": species,
        "orthogroup": r["orthogroup"],
        "gene": gene
    })

out = pd.DataFrame(rows).drop_duplicates()
out.to_csv("three_orthogroups.tip_metadata.tsv", sep="\t", index=False)
print(out.head())
PY