#!/ibn/bash

### Setup

# Directory
cd /Volumes/Synclair/Oyster_Genetics/Variants

# Environment, plink and vcftools
conda activate variant

### Filtering of dataset, to be done after 00_reconsistute_vcfs.sh and 01_inversion_genotyping.R

# First filter full dataset for global missingness, we want less than 0.03
vcftools \
--vcf MI_2023_all_data_RECODED.vcf \
--missing-indv \
--stdout | awk '$5 > 0.03 && NR > 1 {print $1}' > high_miss_inds

# Sort the vcf
cat MI_2023_all_data_RECODED.vcf | \
awk '$1 ~ /^#/ {print $0;next} {print $0 | "sort -k1,1 -k2,2n"}' > MI_2023_all_data_RECODED_SORTED.vcf

# Remove high missing individuals 
vcftools \
--vcf MI_2023_all_data_RECODED_SORTED.vcf \
--remove high_miss_inds \
--recode --recode-INFO-all --out MI_2023_all_data_RECODED_SORTED_miss0.03
rename 's/\.recode//g' * ; rm *log

# Now from this, we split it out into inversion specific files
vcftools \
--vcf MI_2023_all_data_RECODED_SORTED_miss0.03.vcf \
--positions ../Analysis/chr4_inv_loci.txt \
--recode --recode-INFO-all --out MI_2023_filtered_inv4 

vcftools \
--vcf MI_2023_all_data_RECODED_SORTED_miss0.03.vcf \
--positions ../Analysis/chr6_inv_loci.txt \
--recode --recode-INFO-all --out MI_2023_filtered_inv6

vcftools \
--vcf MI_2023_all_data_RECODED_SORTED_miss0.03.vcf \
--positions ../Analysis/chr9_inv_loci.txt \
--recode --recode-INFO-all --out MI_2023_filtered_inv9

vcftools \
--vcf MI_2023_all_data_RECODED_SORTED_miss0.03.vcf \
--positions ../Analysis/non_inv_loci.txt \
--recode --recode-INFO-all --out MI_2023_filtered_no_inv

rename 's/\.recode//g' * ; rm *log

### Use the NoInv file to calculate LD for all populations separately
grep Clew_Bay ../Data/pop_assignment_14k.txt > C_keep
grep Cork_Harbour ../Data/pop_assignment_14k.txt > R_keep
grep Galway_Bay ../Data/pop_assignment_14k.txt > G_keep
grep Kilkieran_Bay ../Data/pop_assignment_14k.txt > K_keep
grep Lough_Swilly ../Data/pop_assignment_14k.txt > L_keep
grep Tralee_Bay ../Data/pop_assignment_14k.txt > T_keep

for POP in C R G K L T; do
 
    vcftools \
    --vcf MI_2023_filtered_no_inv.vcf \
    --keep ${POP}_keep \
    --geno-r2 --ld-window-bp 2000000 \
    --out ../Analysis/${POP}_LD

done

### Now prune for LD to get independent SNPs for analysis

plink --allow-extra-chr --vcf MI_2023_filtered_no_inv.vcf --indep-pairwise 500 kb 1 0.1

vcftools \
--vcf MI_2023_filtered_no_inv.vcf \
--snps plink.prune.in \
--recode --recode-INFO-all --out MI_2023_filtered_no_inv_pruned0.1

rename 's/\.recode//g' * ; rm *log

### Perform PCA on all variants

plink --vcf MI_2023_filtered_no_inv_pruned0.1.vcf --pca
mv plink.eigenval ../Analysis/all_inds_no_inv_pruned0.1_plink_pca.eigenval
mv plink.eigenvec ../Analysis/all_inds_no_inv_pruned0.1_plink_pca.eigenvec

### Get Fst for all pairs

mkdir -p ../Analysis/FST

for POP1 in C R G K L T; do
    for POP2 in C R G K L T; do

        if [[ "$POP1" == "$POP2" ]]; then
            continue
        fi

        vcftools --vcf MI_2023_filtered_no_inv_pruned0.1.vcf --weir-fst-pop ${POP1}_keep --weir-fst-pop ${POP2}_keep --out ../Analysis/FST/${POP1}_${POP2}

    done
done

# We also do it on unpruned data for a selection scan approach later
for POP1 in C R G K L T; do
    for POP2 in C R G K L T; do

        if [[ "$POP1" == "$POP2" ]]; then
            continue
        fi

        vcftools --vcf MI_2023_filtered_no_inv.vcf --weir-fst-pop ${POP1}_keep --weir-fst-pop ${POP2}_keep --out ../Analysis/FST/${POP1}_${POP2}_unpruned

    done
done

### PLINK ROH analysis, using recommendations from Meyermans et al. (2020) BMC Genomics
# The size of the genome outside of inverion boundaries is 892946111 bp
# The mean SNP density outside of inversion boundaries is ~80kb/SNP
# LD and MAF pruning are not recommended for medium density data
# Minimum number of SNPs in ROH is 40, based on a calculation in Meyermans

for POP in C R G K L T; do
 
    vcftools \
    --vcf MI_2023_filtered_no_inv.vcf \
    --keep ${POP}_keep \
    --recode --recode-INFO-all --out tmp

    plink \
    --vcf tmp.recode.vcf \
    --make-bed \
    --double-id \
    --allow-extra-chr \
    --out tmp_plink

    plink \
    --bfile tmp_plink \
    --homozyg \
    --allow-extra-chr \
    --homozyg-snp 40 \
    --homozyg-density 80 \
    --homozyg-gap 300 \
    --homozyg-window-snp 138 \
    --out ../Analysis/PLINK_ROH_${POP}

    rm tmp*

done

### IQTREE

# But we will make a tree

cd Variants

IQTREE=~/Downloads/iqtree-2.4.0-macOS/bin/iqtree2

# First convert SNPs from all regions to phylip

git clone https://github.com/edgardomortiz/vcf2phylip

vcftools \
--vcf MI_2023_filtered_no_inv_pruned0.1.vcf \
--maf 0.0001 \
--max-maf 0.9999 \
--stdout \
--recode \
--recode-INFO-all > tmp.vcf

python vcf2phylip/vcf2phylip.py -i tmp.vcf --output-prefix noinv_snp_phy

rm tmp.vcf

# Now run IQtree

$IQTREE -T 4 -s Variants/noinv_snp_phy.min4.phy -st DNA -m GTR -B 1000

# Cleanup

mkdir -p Analysis/trees
mv Variants/*min4* Analysis/trees

### Non neutral population structure! Cork versus everything else except Lough Swilly

cat C_keep G_keep K_keep T_keep L_keep > notC_keep
vcftools --vcf MI_2023_filtered_no_inv.vcf --weir-fst-pop C_keep --weir-fst-pop notC_keep --out ../Analysis/FST/Cork_v_All

### Analysing Fst between inversion arrangements, pooling all pops
awk '$3 == "Alpha_Alpha" {print $1}' ../Analysis/chr4_inv_genotypes.txt > aa_4
awk '$3 == "Beta_Beta" {print $1}' ../Analysis/chr4_inv_genotypes.txt > bb_4

awk '$3 == "Alpha_Alpha" {print $1}' ../Analysis/chr6_inv_genotypes.txt > aa_6
awk '$3 == "Beta_Beta" {print $1}' ../Analysis/chr6_inv_genotypes.txt > bb_6

awk '$3 == "Alpha_Alpha" {print $1}' ../Analysis/chr9_inv_genotypes.txt > aa_9
awk '$3 == "Beta_Beta" {print $1}' ../Analysis/chr9_inv_genotypes.txt > bb_9

vcftools --vcf MI_2023_filtered_inv4.vcf --weir-fst-pop aa_4 --weir-fst-pop bb_4
vcftools --vcf MI_2023_filtered_inv6.vcf --weir-fst-pop aa_6 --weir-fst-pop bb_6
vcftools --vcf MI_2023_filtered_inv9.vcf --weir-fst-pop aa_9 --weir-fst-pop bb_9

# Chr4: Mean: 0.57973, Weighted: 0.7559
# Chr6: Mean: 0.71427, Weighted: 0.84982
# Chr9: Mean: 0.52286, Weighted: 0.71992

# So 6 is also probably the oldest/most diverged, highest burden of deleterious mutations?
# Best candidate to be split up by more haplotypes?

############# POST HOC
############# ANALYSING LD AMONG INVERSION HOMOZYGOTES FOR CHROMOSOME 6

awk '$2 == 0 {print $1}' Analysis/chr6_inv_genotypes.txt > chr6_homokaryotype_1
vcftools \
--vcf Variants/MI_2023_filtered_inv6.vcf \
--keep chr6_homokaryotype_1 \
--geno-r2 \
--out Analysis/chr6_homokaryotype_1

### Analysing Fst among inversion genotypes

mkdir -p ../Analysis/Inversion_FST

for POP1 in C R G K L T; do
    for POP2 in C R G K L T; do

        if [[ "$POP1" == "$POP2" ]]; then
            continue
        fi

        vcftools --vcf inversion_genotypes.vcf --weir-fst-pop ${POP1}_keep --weir-fst-pop ${POP2}_keep --out ../Analysis/Inversion_FST/${POP1}_${POP2}

    done
done
