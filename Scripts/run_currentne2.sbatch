#!/bin/bash
#SBATCH --partition=cpuq-long
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=30
#SBATCH --time=01:00:00
#SBATCH --mem=48G
#SBATCH --output=job_%j.out
#SBATCH --error=job_%j.err

# Directories
HOME_DIR=/home/OStuart/Oyster_Genetics ; cd ${HOME_DIR}

# Files
VCF=${HOME_DIR}/Variants/MI_2023_filtered_no_inv.vcf
POP_ASSIGNMENT=${HOME_DIR}/Data/pop_assignment_14k.txt

# Get population identifiers from file
POPS=$(awk 'NR > 1 {print $2}' ${POP_ASSIGNMENT} | uniq)

# Software
CURRENTNE2=/home/OStuart/currentNe2/currentne2

# Loop over the POPS array and run currentNe2
for POP in ${POPS}
do

# Get list of individuals
grep ${POP} ${POP_ASSIGNMENT} | cut -f1 > inds_tmp

# Subset vcf
vcftools --vcf ${VCF} --keep inds_tmp --recode --recode-INFO-all --stdout > ${POP}.vcf

# Run estimation
${CURRENTNE2} -t 24 -r 1 ${POP}.vcf

# Cleanup
mv ${POP}_currentNe2_OUTPUT.txt Analysis
rm inds_tmp ${POP}.vcf out.log

done
