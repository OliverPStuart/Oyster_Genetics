
# Directory
cd /Volumes/Synclair/Oyster_Genetics/Variants

# Environment, plink and vcftools
conda activate variant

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
