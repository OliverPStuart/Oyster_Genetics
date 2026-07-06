# Script to take NEXAR genotype tables and turn them into CSVs for analysis

### Directory

setwd("/Volumes/Synclair/Oyster_Genetics/")

### Libraries

suppressPackageStartupMessages({
  library(vcfR)
  library(tidyverse)
  library(readr)
  library(magrittr)
  library(dplyr)
})

### Functions

# Not in
`%ni%` <- Negate(`%in%`)

### Data

# CSV format genotypes
file_ <- "Variants/MI_phase2_2025_12.nexar_gtypes.csv"
nexar <- read.csv(file_)
name_ <- tools::file_path_sans_ext(basename(file_))

# VCF to take header info from
# They should all have the same header info, so any will do
vcf <- read.vcfR("Variants/MI_2023_all_data_RECODED_SORTED_miss0.03.vcf")

### Processing

# Simpler to just iteratively construct the data.frame using known structure
# Not a big dataset here, so we can just loop it inefficiently

# Get variant IDs
ids <- gsub("\\.","-",colnames(nexar)[-1])

# Make the dummy data.frame into which we will add more data
nexar_vcf_fix <- as.data.frame(vcf@fix[vcf@fix[,3] %in% ids,])
nexar_vcf_fix[is.na(nexar_vcf_fix)] <- "."
colnames(nexar_vcf_fix)[1] <- "#CHROM"
nexar_vcf_fix$FORMAT <- "GT"

# Now loop over these, creating a vector of 0/1 genotypes for each
geno_matrix <- matrix(data=NA,
                      nrow=1,ncol=nrow(nexar))
for(i in 1:nrow(nexar_vcf_fix)){
  
  # Get variant ID and genotype as vector
  id_ <- nexar_vcf_fix$ID[i]
  genos_ <- nexar[,colnames(nexar)==gsub("-","\\.",id_)]
  
  # What are the ref and alt alleles?
  ref_ <- nexar_vcf_fix$REF[i]
  alt_ <- nexar_vcf_fix$ALT[i]
  
  # Now write a new genotype vector recoded 
  genos_recoded_ <- c()
  for(j in 1:length(genos_)){
    geno_ <- genos_[j]
    if(geno_ == "0:0"){genos_recoded_[j] <- "./."}
    else {
    ref_count <- stringr::str_count(geno_,ref_)
    alt_count <- stringr::str_count(geno_,alt_)
    
    genos_recoded_[j] <- case_when(ref_count == 2 ~ "0/0",
                                   alt_count == 2 ~ "1/1",
                                   ref_count == 1 & alt_count == 1 ~ "0/1")
    }
  }
  
  # Now take the recoded genotypes and add them to a matrix
  geno_matrix <- rbind(geno_matrix,genos_recoded_)
  
}

geno_matrix <- as.data.frame(geno_matrix[-1,])
colnames(geno_matrix) <- nexar$sample_id

# Now make a single data.frame
new_vcf <- cbind(nexar_vcf_fix,geno_matrix)

# vcfR writing is busted, so we do it manually
cat(vcf@meta,file="Variants/tmp1",sep="\n",append=F)
write.table(x = new_vcf,file="Variants/tmp2",quote=F,sep="\t",col.names=T,row.names=F)
system(paste0("cat Variants/tmp1 Variants/tmp2 > Variants/",name_,".vcf ; rm Variants/tmp*"))




