#!/ibn/bash

### Setup

# Directory
cd /Volumes/Synclair/Oyster_Genetics/Variants

### Analysis

# Get vcf and scrub genotypes from it, basically empty dummy vcf 
activate variant
bcftools annotate --rename-chrs ../References/chrom_map.txt MI_2023_all_data_RECODED_SORTED.vcf -Ov -o renamed.vcf
awk '!/##/ && $1 != 99' renamed.vcf | cut -f1-8 > dummy.vcf
conda deactivate

# Run SnpEff
java -Xmx3g -jar ~/snpEff/snpEff.jar eff xbOstEdul1.1 dummy.vcf -o gatk > vars_classified.vcf

# Cleanup
rm renamed.vcf dummy.vcf 

### NB: Conda often installs its own java version! Deactivate before running SnpEff
