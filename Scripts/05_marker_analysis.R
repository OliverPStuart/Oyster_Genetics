# Script to analyse oyster Bonamia markers from Identigen

### Environment

# Directory
setwd("/Volumes/Synclair/Oyster_Genetics/")

# Packages
suppressPackageStartupMessages({
  library(vcfR)
  library(tidyverse)
  library(readr)
  library(ggplot2)
  library(magrittr)
  library(dplyr)
  library(patchwork)
  library(sf)
  library(ggspatial)
  library(sp)
  library(LEA)
  library(RColorBrewer)
})

# Functions

# Not in
`%ni%` <- Negate(`%in%`)

# Function to turn a vcf object into a tidy data.frame
tidy_vcf <- function(vcf){
  
  snp_IDs <-vcf@fix[,c(1,2,3,4,5)] %>%
    as.data.frame() %>%
    mutate(Key = 1:nrow(vcf@fix))
  
  vcf_tidy <- vcf %>% 
    extract_gt_tidy() %>% 
    select(-gt_GT_alleles) %>% 
    mutate(gt1 = stringr::str_split_fixed(gt_GT, "/", n = 2)[,1],
           gt2 = stringr::str_split_fixed(gt_GT, "/", n = 2)[,2],
           geno_code = case_when(
             # homozygous for reference allele = 0
             gt1 == 0 & gt2 == 0 ~ 0,
             # heterozygous = 1
             gt1 == 0 & gt2 == 1 ~ 1,
             gt1 == 1 & gt2 == 0 ~ 1,
             # homozygous for alternate allele = 2
             gt1 == 1 & gt2 == 1 ~ 2,
             # missing data = -9
             gt1 == "" | gt2 == "" ~ -9
           )) %>% 
    select(-gt_GT, -gt1, -gt2) %>%
    merge(.,snp_IDs)
  return(vcf_tidy)
  
}

# Data

# Get population information and individual assignments
pops <- read.table("Data/site_details.txt",header=T,stringsAsFactors=F)
inds <- read.table("Data/pop_assignment_14k.txt",header=T,stringsAsFactors=F)

# VCF of all 12K SNPs, tidy format
vcf <- read.vcfR("Variants/MI_2023_all_data_RECODED_SORTED_miss0.03.vcf")
vcf_tidy <- tidy_vcf(vcf) %>%
  mutate(POS=as.numeric(POS),
         CHROM=as.numeric(CHROM))

# Bonamia status prediction from markers
status_1 <- read.csv("/Users/ollie/Documents/UCC_Sync/Projects/2025_Oyster_Genetics/oyster_gtypes_class_results/phase1_class_prediction.csv")
status_2 <- read.csv("/Users/ollie/Documents/UCC_Sync/Projects/2025_Oyster_Genetics/oyster_gtypes_class_results/phase2_class_prediction.csv")

# ID of Bonamia markers
bonamia_markers <- colnames(read.csv("/Users/ollie/Documents/UCC_Sync/Projects/2025_Oyster_Genetics/oyster_gtypes_class_results/MI_phase2_2025_12.nexar_gtypes.csv"))[-1]
bonamia_markers <- gsub("\\.","-",bonamia_markers)

# Genome info
genome <- read.table("References/GCF_947568905.1_xbOstEdul1.1_genomic.fna.fai")[1:10,1:2]
colnames(genome) <- c("Contig_Name","Length")
genome <- genome %>%
  mutate(Chromosome_ID=1:n(),
         Length=as.numeric(Length))

# Inversion locations
invs <- data.frame(Chromosome_ID=c(4,6,9),
                   Start=c(vcf_tidy %>% filter(CHROM==4) %>% filter(POS==min(POS)) %>% pull(POS) %>% unique,
                           85810659,
                           vcf_tidy %>% filter(CHROM==9) %>% filter(POS==min(POS)) %>% pull(POS) %>% unique),
                   End=c(18527911,
                         vcf_tidy %>% filter(CHROM==6) %>% filter(POS==max(POS)) %>% pull(POS) %>% unique,
                         40951382))
# Chromosome 4: 18527911 (end of inversion)
# Chromosome 6: 85810659 (beginning of inversion)
# Chromosome 9: 40951382 (end of inversion)
# Otherwise using the last or final SNP of the chromosome as the other boundary

# Inversions genotypes
inv_genos <- rbind(
  read.table("Analysis/chr4_inv_genotypes.txt",header=T,stringsAsFactors = F),
  read.table("Analysis/chr6_inv_genotypes.txt",header=T,stringsAsFactors = F),
  read.table("Analysis/chr9_inv_genotypes.txt",header=T,stringsAsFactors = F)
)

### Analysis

# Where are the markers with respect to inversions?

# Get positions
marker_positions <- vcf_tidy %>%
  select(CHROM,POS,ID) %>%
  unique() %>%
  filter(ID %in% bonamia_markers) %>%
  mutate(Chromosome_ID=CHROM)

# How many are inside the inversion?
marker_in_inv <- round(marker_positions %>%
  mutate(Inside_Inv9=case_when(
    Chromosome_ID == 9 & POS <= invs[3,3] & POS >= invs[3,2] ~ T,
    .default=F
  )) %>%
  count(Inside_Inv9) %>%
  mutate(Perc=n/sum(n) * 100) %>%
  filter(Inside_Inv9==T) %>% pull(Perc),2)
# About 41 %

# How much of the whole genome is taken by the inversion?
genome_in_inv <- round((invs[3,3] - invs[3,2]) / sum(genome$Length) * 100,2)
# About 4.3 %

# Plot ideogram with inversions and markers highlighted
marker_location_plot <- ggplot(genome) + 
  geom_rect(aes(ymin=Chromosome_ID-0.25,
                ymax=Chromosome_ID+0.25,
                xmin=0,xmax=Length),
            colour="black",
            fill="lightgrey") + 
  theme_bw() +
  theme(panel.grid=element_blank(),
        panel.border = element_blank(),
        axis.ticks=element_blank()) +
  scale_y_continuous(breaks=1:10,
                     labels=1:10,
                     limits=c(0.6,10.4),expand=c(0,0)) +
  scale_x_continuous(limits=c(0,max(genome$Length+5e6)),expand=c(0,0),
                     breaks=c(0,3,6,9)*1e7,
                     labels=c(0,3,6,9)) +
  labs(y="Chromosome",x=expression(paste("Position (",10^7,")"))) + 
  geom_rect(data=invs,
            aes(ymin=Chromosome_ID-0.235,
                ymax=Chromosome_ID+0.235,
                xmin=Start,xmax=End),
            colour=NA,
            fill="springgreen3",alpha=0.5) + 
  geom_point(data=marker_positions,
             aes(y=Chromosome_ID,x=POS),size=1) + 
  geom_text(label=paste0("Genome in chr9 inversion: ",genome_in_inv, " %"),
            y=9.5,x=11.5e7,size=3.5,hjust=1) +
  geom_text(label=paste0("Markers in chr9 inversion: ",marker_in_inv, " %"),
            y=9,x=11.5e7,size=3.5,hjust=1)

png("Figures/marker_location_plot.png",res=300,width=8,height=3.5,units='in')
plot(marker_location_plot)
dev.off()

# Do the class predictions align with inversion genotypes?
# There are no markers in the other inversions, so we'll only look at 9
status_count <- inv_genos %>% filter(Inversion=="Chr9") %>%
  mutate(Sample=gsub("\\.CEL","",Sample)) %>%
  merge(.,status_1,by.x="Sample",by.y="sample_id") %>%
  count(Genotype,prediction)
overall_count <- inv_genos %>% filter(Inversion=="Chr9") %>%
  mutate(Sample=gsub("\\.CEL","",Sample)) %>%
  merge(.,status_1,by.x="Sample",by.y="sample_id") %>%
  count(Genotype) %>%
  mutate(prediction="Overall")

prop_plot <- bind_rows(status_count,overall_count) %>%
  mutate(prediction=factor(prediction,
                           levels=c("Overall","Naive","LTE"),
                           labels=c("Overall","Naive","LTE"))) %>%
  ggplot(aes(y = prediction, x = n, fill = factor(Genotype))) +
  geom_col(position = "fill",colour="black") + 
  theme_bw() + 
  theme(panel.grid=element_blank(),
        panel.border = element_blank(),
        axis.ticks=element_blank()) + 
  labs(y="Status",x="Proportion",fill="") + 
  scale_fill_manual(values=c("cornflowerblue","springgreen3","yellow3"),
                    breaks=c(0,1,2),labels=c("Homozygote_A",
                                             "Heterozygote",
                                             "Homozygote_B"))
prop_plot
# So, if you have a 0 allele you are much more likely to be classified as naive

png("Figures/inv_prop_plot.png",res=300,width=8,height=3,units='in')
plot(prop_plot)
dev.off()

 # Are there easily identifiable alleles tagging each inversion allele that would allow us to genotype inversions with the marker panel?

# Cross tabulate the number of 012 genotypes for the markers and the inversions
geno_cross_tab <- vcf_tidy %>%
  filter(ID %in% bonamia_markers,
         geno_code != -9,
         CHROM == 9,
         POS <= invs[3,3],
         POS >= invs[3,2]) %>%
  merge(.,inv_genos %>% filter(Inversion=="Chr9"),
        by.x="Indiv",by.y="Sample") %>%
  group_by(ID) %>%
  count(Genotype,geno_code) %>%
  ungroup %>%
  tidyr::complete(ID,geno_code,Genotype,fill=list(n=0))

# Plot each marker individually as a 3 by 3 heatmap
geno_cross_tab %>%
  ggplot() + 
  geom_tile(aes(x=Genotype,y=geno_code,fill=n/sum(n))) + 
  geom_label(aes(x=Genotype,y=geno_code,
                 label=n),size=3) +
  facet_wrap(~ID) + 
  theme_bw() + 
  scale_fill_distiller(palette = 6,guide = "none") + 
  labs(x="Inversion genotype",
       y="SNP marker genotype")
# Some mostly concordant, some not
# Think on this...
# Can this information be used to infer which allele is ancestral?
# Can this information be used to infer which arrangement is ancestral?

# What about simply counting the proportion of genotypes that are discordant?
geno_cross_tab %>%
  mutate(Concordant=ifelse(geno_code==Genotype,"Concordant","Discordant")) %>%
  group_by(ID,Concordant) %>%
  dplyr::summarise(Count=sum(n)) %>%
  ungroup %>%
  tidyr::pivot_wider(values_from="Count",names_from="Concordant") %>%
  mutate(Prop_Concordant=Concordant/(Concordant+Discordant)) %>%
  select(ID,Prop_Concordant) %>%
  arrange(Prop_Concordant) %>%
  print(n=Inf)
  
# Think about how to use these to get the inversion genotypes with a certain margin of error
# Maybe we can't do it for everyone

# Maybe the easier way to do this is to extract genotypes from the tables
# And project with PCA

# If we do this for the other SNPs, do we get good clustering?
marker_ind <- vcf@fix[,3] %in% unique(geno_cross_tab$ID)
vcf_chr9_markers <- vcf[marker_ind]
vcf_pca_genind <- vcfR2genind(vcf_chr9_markers)
vcf_pca_genind_re <- adegenet::tab(vcf_pca_genind, freq=TRUE, NA.method="mean",NA.rm = TRUE)
pca_all <- ade4::dudi.pca(vcf_pca_genind_re, center=TRUE, scale=FALSE,scannf = FALSE, nf = 6)
pca_scores <- pca_all$li
colnames(pca_scores) <-  c("PC1","PC2","PC3","PC4","PC5","PC6")
pca_scores$Sample <- rownames(pca_scores)

# Get the PC1/PC2 loadings
loadings <- (pca_all$eig[1:2]/sum(pca_all$eig)) * 100

# Try to do k-means
# Cluster the genotypes with k-means clustering
clusters <- kmeans(pca_scores$PC1, 3, iter.max = 500, nstart = 5,
                   algorithm = c("Lloyd"), trace=FALSE)
pca_scores$Cluster=clusters$cluster

# Plot PCA, colour by type
pca_scores %>%
  ggplot(aes(x=PC1,y=PC2,colour=factor(Cluster))) +
  geom_point(size=1.5) + 
  theme_bw() +
  theme(axis.ticks=element_blank(),
        panel.grid.minor=element_blank(),
        legend.title = element_blank(),
        legend.position="left") +
  labs(x=paste0("PC1 (",round(loadings[1],2)," %)"),
       y=paste0("PC2 (",round(loadings[2],2)," %)"))

pca_scores %>%
  merge(.,inv_genos %>% filter(Inversion=="Chr9")) %>%
  ggplot(aes(x=PC1,y=PC2,colour=factor(Genotype))) +
  geom_point(size=1.5) + 
  theme_bw() +
  theme(axis.ticks=element_blank(),
        panel.grid.minor=element_blank(),
        legend.title = element_blank(),
        legend.position="left") +
  labs(x=paste0("PC1 (",round(loadings[1],2)," %)"),
       y=paste0("PC2 (",round(loadings[2],2)," %)"))

pca_scores %>%
  merge(inds) %>%
  ggplot(aes(x=PC1,y=PC2,colour=Population)) +
  geom_point(size=1.5) + 
  theme_bw() +
  theme(axis.ticks=element_blank(),
        panel.grid.minor=element_blank(),
        legend.title = element_blank(),
        legend.position="left") +
  labs(x=paste0("PC1 (",round(loadings[1],2)," %)"),
       y=paste0("PC2 (",round(loadings[2],2)," %)"))

# Will definitely be possible

# Requires a vcf with all individuals, both those from the full array and those from the small array

