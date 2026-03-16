# Analysing LD and defining inversion boundaries for the oysters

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
  
})

# Functions
# Not in
`%ni%` <- Negate(`%in%`)

# Function to get the original data.frame transformed to easily plot over chromosomes
#   dat = data.frame. Requires columns "Chromosome_ID", "Position", and {name}
#   genome = data.frame. Requires columns "Chromosome_ID", "Length"
genome_df <- function(dat,genome){
  
  # Get cumulative beginning positions of genome
  genome$Position_Cumu <- c(0,cumsum(as.numeric(genome$Length))+1)[-(nrow(genome)+1)]
  
  # Merge dat and genome to get x-axis position of all points
  dat <- merge(dat,genome,by="Chromosome_ID")
  dat$Position_Global <- dat$Position + dat$Position_Cumu
  
  return(dat)
  
}

# Function to reshape genome data.frame to make it usable for plotting labels
#   genome = data.frame. Requires columns "Chromosome_ID", "Length"
genome_labels <- function(genome){
  
  # Get cumulative beginning positions of genome
  genome$Position_Cumu <- c(0,cumsum(as.numeric(genome$Length))+1)[-(nrow(genome)+1)]
  
  # Get chromosome midpoints for plotting
  genome$Midpoint <- genome$Position_Cumu + genome$Length/2
  
  return(genome)
  
}

### Data
# Read vcf in
vcf <- read.vcfR("Variants/MI_2023_all_data_RECODED_SORTED.vcf")

# Remove those not on chromosomes
vcf <- vcf[which(vcf@fix[,1] != "99")]

# Get missing data
miss <- read.table("Variants/out.imiss",header=T,stringsAsFactors=F)[,c(1,5)]
colnames(miss) <- c("Sample","Miss")

# Get the genome file
genome <- read.table("References/GCF_947568905.1_xbOstEdul1.1_genomic.fna.fai")[1:10,1:2]
colnames(genome) <- c("Contig_ID","Length")
genome$Chromosome_ID <- 1:10

# Make genome labels
labels <- genome_labels(genome)

# Get population information and individual assignments
pops <- read.table("Data/site_details.txt",header=T,stringsAsFactors=F)
inds <- read.table("Data/pop_assignment_14k.txt",header=T,stringsAsFactors=F)

# Get pairwise LD for variants 500Kb apart
ld <- read.table("Variants/all_samples_ld.geno.ld",
                 header=T,stringsAsFactors=F)

### Using PCA to define inversion boundaries
# Convert vcf to genind and run PCA
vcf_pca_genind <- vcfR2genind(vcf)
vcf_pca_genind_re <- adegenet::tab(vcf_pca_genind, freq=TRUE, NA.method="mean",NA.rm = TRUE)
pca_all <- ade4::dudi.pca(vcf_pca_genind_re, center=TRUE, scale=FALSE,scannf = FALSE, nf = 6)

# Get scores into data frame
pca_scores <- pca_all$li
colnames(pca_scores) <-  c("PC1","PC2","PC3","PC4","PC5","PC6")
pca_scores$Sample <- rownames(pca_scores)
pca_scores <- merge(pca_scores,inds)

# Add in missing data
pca_scores <- merge(pca_scores,miss)

# Get the PC1/PC2 loadings
loadings <- (pca_all$eig[1:2]/sum(pca_all$eig)) * 100

# Plot PCA, colour by type
pca_scores %>%
  ggplot(aes(x=PC1,y=PC2)) +
  geom_point(size=1.5,aes(colour=Population)) + 
  theme_bw() +
  theme(axis.ticks=element_blank(),
        panel.grid.minor=element_blank(),
        legend.title = element_blank(),
        legend.position="left") +
  labs(x=paste0("PC1 (",round(loadings[1],2)," %)"),
       y=paste0("PC2 (",round(loadings[2],2)," %)"))

# Clearly there are inversions, let's try to identify their boundaries with PCA loadings

# Now look at loadings for all SNPs
# Extract SNP names (remove .0, .1, .NA)
snp_names <- sub("\\.(0|1|NA)$", "", rownames(pca_all$c1))

# Combine per SNP loadings into squared sum of loadings
snp_loadings <- as.data.frame(pca_all$c1) %>%
  mutate(SNP = snp_names) %>%
  group_by(SNP) %>%
  summarise(across(starts_with("CS"),
                   ~ sum(.^2)))
colnames(snp_loadings)[1] <- c("ID")

# Get all SNP positions from vcf
positions <- vcf@fix[,1:3]
colnames(positions) <- c("Chromosome_ID","Position","ID")
snp_loadings <- merge(snp_loadings,positions)
snp_loadings$Position <- as.numeric(snp_loadings$Position)
snp_loadings$Chromosome_ID <- as.numeric(snp_loadings$Chromosome_ID)

# Turn into genome df
pca_df <- genome_df(snp_loadings,genome)

# Make label dfs
labels_ <- genome_labels(genome)

# Plot each PC
pca_df %>%
  tidyr::pivot_longer(starts_with("CS"),names_to="PC",values_to="Loading") %>%
  ggplot(aes(x=Position_Global,y=Loading,colour=Chromosome_ID %% 2 == 0)) + 
  geom_point(alpha=0.7,stroke=0,size=2) + 
  labs(x="Chromsome") + 
  scale_colour_manual(values=c("grey67","grey23"),guide="none") + 
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        axis.title.y=element_text(angle=0,vjust=0.5)) + 
  scale_x_continuous(limits=c(0,sum(genome$Length)+1),expand=c(0,0),
                     breaks=labels_$Midpoint,
                     labels=labels_$Chromosome_ID) + 
  facet_wrap(~PC,scales="free_y")

# There are large regions on chromosomes 9, 4, and 6 that contribute disproportionately to structure

# For each of the three apparent inversions, let's plot the chromosome separately
chr9 <- pca_df %>%
  filter(Chromosome_ID == 9) %>%
  select(CS1,Position) %>%
  ggplot(aes(x=Position/1e6,y=CS1)) + 
  geom_point(alpha=0.7,stroke=0,size=2,colour="grey20") + 
  theme_bw() + 
  theme(axis.ticks=element_blank()) + 
  ggtitle("Chromosome 9") + 
  labs(x="Position (Mb)")
chr4 <- pca_df %>%
  filter(Chromosome_ID == 4) %>%
  select(CS2,Position) %>%
  ggplot(aes(x=Position/1e6,y=CS2)) + 
  geom_point(alpha=0.7,stroke=0,size=2,colour="grey20") + 
  theme_bw() + 
  theme(axis.ticks=element_blank()) + 
  ggtitle("Chromosome 4") + 
  labs(x="Position (Mb)")
chr6 <- pca_df %>%
  filter(Chromosome_ID == 6) %>%
  select(CS3,Position) %>%
  ggplot(aes(x=Position/1e6,y=CS3)) + 
  geom_point(alpha=0.7,stroke=0,size=2,colour="grey20") + 
  theme_bw() + 
  theme(axis.ticks=element_blank()) + 
  ggtitle("Chromosome 6") + 
  labs(x="Position (Mb)")

chr9 + chr4 + chr6 + plot_layout(ncol=1)

# After some fiddling around, we have rough boundaries

chr9 <- pca_df %>%
  filter(Chromosome_ID == 9) %>%
  select(CS1,Position) %>%
  ggplot(aes(x=Position/1e6,y=CS1,colour=(Position/1e6)<40.25)) + 
  geom_point(alpha=0.7,stroke=0,size=3) + 
  theme_bw() + 
  theme(axis.ticks=element_blank()) + 
  ggtitle("Chromosome 9") + 
  labs(x="Position (Mb)",colour="Inside inversion?") + 
  scale_colour_manual(values=c("cornflowerblue","violet"))
chr4 <- pca_df %>%
  filter(Chromosome_ID == 4) %>%
  select(CS2,Position) %>%
  ggplot(aes(x=Position/1e6,y=CS2,colour=(Position/1e6)<19.55)) + 
  geom_point(alpha=0.7,stroke=0,size=3) + 
  theme_bw() + 
  theme(axis.ticks=element_blank()) + 
  ggtitle("Chromosome 4") + 
  labs(x="Position (Mb)",colour="Inside inversion?") + 
  scale_colour_manual(values=c("cornflowerblue","violet"))
chr6 <- pca_df %>%
  filter(Chromosome_ID == 6) %>%
  select(CS3,Position) %>%
  ggplot(aes(x=Position/1e6,y=CS3,colour=(Position/1e6)>85.75)) + 
  geom_point(alpha=0.7,stroke=0,size=3) + 
  theme_bw() + 
  theme(axis.ticks=element_blank()) + 
  ggtitle("Chromosome 6") + 
  labs(x="Position (Mb)",colour="Inside inversion?") + 
  scale_colour_manual(values=c("cornflowerblue","violet"))

chr9 + chr4 + chr6 + plot_layout(ncol=1,axes="collect",guides="collect")

### Analysing inversions with LD data
# Use the Matschiner et al. (2022) cod method to try to define inversion boundaries
ld_summ <- ld %>% 
  filter(R.2 >= 0.8,CHR!=99) %>%
  group_by(CHR,POS1) %>%
  dplyr::summarise(Dist_Sum=sum(POS2-POS1)) %>%
  ungroup %>%
  as.data.frame

# Plot this on a karyogram
ggplot() + 
  geom_rect(data=genome,aes(ymin=1,ymax=Length,xmin=Chromosome_ID-0.3,xmax=Chromosome_ID+0.3),
            fill="grey75",
            colour="black") + 
  scale_y_continuous(limits=c(0,max(genome$Length)),
                     expand=c(0,0),
                     breaks=c(0,3e7,6e7,9e7,max(genome$Length)),
                     labels=round(c(0,3e7,6e7,9e7,max(genome$Length))/1e7,2)) + 
  scale_x_continuous(breaks=1:10,labels=1:10) + 
  labs(x="Chromosome",y="Position") + 
  geom_segment(data=ld_summ,
               mapping=aes(x=CHR-0.25,xend=CHR+0.25,
                           y=POS1,yend=POS1,colour=log10(Dist_Sum))) + 
  geom_rect(data=genome,aes(ymin=1,ymax=Length,xmin=Chromosome_ID-0.3,xmax=Chromosome_ID+0.3),
           fill=NA,
           colour="black") +
  theme_bw() + 
  scale_colour_distiller(palette = "Spectral",
                         guide = guide_colourbar(theme = theme(
                           legend.direction = "horizontal"
                         ))) + 
  theme(panel.grid=element_blank(),
        panel.border=element_blank(),
        axis.ticks.x=element_blank(),
        axis.line.y=element_line(),
        axis.title.y=element_text(angle=0,vjust=0.5),
        legend.title.position = "top") + 
  labs(y="Position\n(Mbp)",
       colour=expression(Summed~distance~(log[10]))) + 
  annotate("segment",
           x=4-0.5,xend=4+0.5,y=19.55e6,yend=19.55e6,
           colour="black",linewidth=1.5) +
  annotate("segment",
           x=6-0.5,xend=6+0.5,y=85.75e6,yend=85.75e6,
           colour="black",linewidth=1.5) +
  annotate("segment",
           x=9-0.5,xend=9+0.5,y=40.25e6,yend=40.25e6,
           colour="black",linewidth=1.5)

# The boundaries agree with PCA loadings

# Let's use Matschiner's method a more closely
ld_summ %>%
  filter(CHR %in% c(4,6,9))  %>%
  ggplot(aes(x=POS1,y=Dist_Sum)) + 
  geom_line() + 
  facet_grid(.~CHR,scales="free_x",space="free_x") + 
  geom_vline(data=data.frame(CHR=c(4,6,9),
                             xintercept=c(19.55e6,85.75e6,40.5e6)),
             mapping=aes(xintercept=xintercept),
             colour="hotpink") + 
  theme_bw()

# Positions of boundary SNPs for each inversion are
  # Chromosome 4: 18527911 (end of inversion)
  # Chromosome 6: 85810659 (beginning of inversion)
  # Chromosome 9: 40951382 (end of inversion)

### Redo PCA with only these SNPs
loci <- vcf@fix %>% as.data.frame
inv_chr4 <- loci %>% filter(CHROM==4,as.numeric(POS) <= 18527911) %>% select(CHROM,POS,ID)
inv_chr6 <- loci %>% filter(CHROM==6,as.numeric(POS) >= 85810659) %>% select(CHROM,POS,ID)
inv_chr9 <- loci %>% filter(CHROM==9,as.numeric(POS) <= 40951382) %>% select(CHROM,POS,ID)

# Little PCA function 
inv_pca <- function(x){
  vcf_pca_genind <- vcfR2genind(x)
  vcf_pca_genind_re <- adegenet::tab(vcf_pca_genind, freq=TRUE, NA.method="mean",NA.rm = TRUE)
  pca_all <- ade4::dudi.pca(vcf_pca_genind_re, center=TRUE, scale=FALSE,scannf = FALSE, nf = 6)
  pca_scores <- pca_all$li
  pca_scores$Sample <- rownames(pca_scores)
  pca_scores <- merge(pca_scores,miss)
  pca_scores <- merge(pca_scores,inds)
  loadings <- (pca_all$eig[1:2]/sum(pca_all$eig)) * 100
  p <- pca_scores %>%
    filter(Miss < 0.035) %>%
    merge(.,inds) %>%
    ggplot(aes(x=Axis1,y=Axis2)) +
    geom_point(size=1.5,aes(colour=Population)) + 
    theme_bw() +
    theme(axis.ticks=element_blank(),
          panel.grid.minor=element_blank(),
          legend.title = element_blank(),
          legend.position="left") + 
    labs(x=paste0("PC1 (",round(loadings[1],2)," %)"),
         y=paste0("PC2 (",round(loadings[2],2)," %)"))
  
  return(p)
}

pca9 <- inv_pca(vcf[vcf@fix[,3] %in% inv_chr9$ID]) + ggtitle("Chr9")
pca4 <- inv_pca(vcf[vcf@fix[,3] %in% inv_chr4$ID]) + ggtitle("Chr4")
pca6 <- inv_pca(vcf[vcf@fix[,3] %in% inv_chr6$ID]) + ggtitle("Chr6")

pca4 + pca6 + pca9 + plot_spacer() + plot_layout(nrow=2,guides="collect")

# Clearly three inversions segregating
# On chromosome 6 we see that the second PC maybe captures another structural rearrangement
# But it has as much of the PC variance as the aecond PC in the other inversions
# So it is not more strong than the rest of the geographic structure

### Genotyping the inversions!
# We now use k-means clustering to genotype the inversions
# There isn't really much geographic segregation to the alleles, so we just label them 1 and 2

### Chromosome 9
vcf_pca_genind <- vcfR2genind(vcf[vcf@fix[,3] %in% inv_chr9$ID])
vcf_pca_genind_re <- adegenet::tab(vcf_pca_genind, freq=TRUE, NA.method="mean",NA.rm = TRUE)
pca_all <- ade4::dudi.pca(vcf_pca_genind_re, center=TRUE, scale=FALSE,scannf = FALSE, nf = 6)
pca_scores <- pca_all$li
pca_scores$Sample <- rownames(pca_scores)

# Cluster the genotypes with k-means clustering
clusters <- kmeans(pca_scores$Axis1, 3, iter.max = 500, nstart = 5,
                   algorithm = c("Lloyd"), trace=FALSE)

# Decide which one is homa,het,homb
homa=which.min(clusters$centers[,1])
homb=which.max(clusters$centers[,1])
het=c(1,2,3)[c(1,2,3) %ni% c(homa,homb)]

# Designate one as major and one as minor
if(sum(clusters$cluster == homb) > sum(clusters$cluster == homa)){
  major=homb
  minor=homa
} else {
  major=homa
  minor=homb
}

# Assign 012 format genotypes to all individuals based on clusters
pca_scores <- pca_scores %>% 
  mutate(Cluster=clusters$cluster,
         Genotype=case_when(
           Cluster==major ~ 0,
           Cluster==minor ~ 2,
           Cluster==het ~ 1
         ))

ggplot(pca_scores,aes(x=Axis1,y=Axis2,colour=as.factor(Genotype))) + geom_point()

# Extract genotypes
inv9_genotypes <- pca_scores[,c(7,9)] %>% mutate(Inversion="Chr9")

### Chromosome 6
vcf_pca_genind <- vcfR2genind(vcf[vcf@fix[,3] %in% inv_chr6$ID])
vcf_pca_genind_re <- adegenet::tab(vcf_pca_genind, freq=TRUE, NA.method="mean",NA.rm = TRUE)
pca_all <- ade4::dudi.pca(vcf_pca_genind_re, center=TRUE, scale=FALSE,scannf = FALSE, nf = 6)
pca_scores <- pca_all$li
pca_scores$Sample <- rownames(pca_scores)

# Cluster the genotypes with k-means clustering
clusters <- kmeans(pca_scores$Axis1, 3, iter.max = 500, nstart = 5,
                   algorithm = c("Lloyd"), trace=FALSE)

# Decide which one is homa,het,homb
homa=which.min(clusters$centers[,1])
homb=which.max(clusters$centers[,1])
het=c(1,2,3)[c(1,2,3) %ni% c(homa,homb)]

# Designate one as major and one as minor
if(sum(clusters$cluster == homb) > sum(clusters$cluster == homa)){
  major=homb
  minor=homa
} else {
  major=homa
  minor=homb
}

# Assign 012 format genotypes to all individuals based on clusters
pca_scores <- pca_scores %>% 
  mutate(Cluster=clusters$cluster,
         Genotype=case_when(
           Cluster==major ~ 0,
           Cluster==minor ~ 2,
           Cluster==het ~ 1
         ))

ggplot(pca_scores,aes(x=Axis1,y=Axis2,colour=as.factor(Genotype))) + geom_point()

# Extract genotypes
inv6_genotypes <- pca_scores[,c(7,9)] %>% mutate(Inversion="Chr6")

### Chromosome 4
vcf_pca_genind <- vcfR2genind(vcf[vcf@fix[,3] %in% inv_chr4$ID])
vcf_pca_genind_re <- adegenet::tab(vcf_pca_genind, freq=TRUE, NA.method="mean",NA.rm = TRUE)
pca_all <- ade4::dudi.pca(vcf_pca_genind_re, center=TRUE, scale=FALSE,scannf = FALSE, nf = 6)
pca_scores <- pca_all$li
pca_scores$Sample <- rownames(pca_scores)

# Cluster the genotypes with k-means clustering
clusters <- kmeans(pca_scores$Axis1, 3, iter.max = 500, nstart = 5,
                   algorithm = c("Lloyd"), trace=FALSE)

# Decide which one is homa,het,homb
homa=which.min(clusters$centers[,1])
homb=which.max(clusters$centers[,1])
het=c(1,2,3)[c(1,2,3) %ni% c(homa,homb)]

# Designate one as major and one as minor
if(sum(clusters$cluster == homb) > sum(clusters$cluster == homa)){
  major=homb
  minor=homa
} else {
  major=homa
  minor=homb
}

# Assign 012 format genotypes to all individuals based on clusters
pca_scores <- pca_scores %>% 
  mutate(Cluster=clusters$cluster,
         Genotype=case_when(
           Cluster==major ~ 0,
           Cluster==minor ~ 2,
           Cluster==het ~ 1
         ))

ggplot(pca_scores,aes(x=Axis1,y=Axis2,colour=as.factor(Genotype))) + geom_point()

# Extract genotypes
inv4_genotypes <- pca_scores[,c(7,9)] %>% mutate(Inversion="Chr4")

### Now we have 012 format genotypes for all three inversions, let's save this table
write.table(inv4_genotypes,"Analysis/chr4_inv_genotypes.txt",col.names=T,row.names=F,sep="\t",quote=F)
write.table(inv6_genotypes,"Analysis/chr6_inv_genotypes.txt",col.names=T,row.names=F,sep="\t",quote=F)
write.table(inv9_genotypes,"Analysis/chr9_inv_genotypes.txt",col.names=T,row.names=F,sep="\t",quote=F)

### Also save a list of loci for all three inversion, as well as a list of non-inversion genotypes
write.table(inv_chr4,"Analysis/chr4_inv_loci.txt",col.names=F,row.names=F,sep="\t",quote=F)
write.table(inv_chr6,"Analysis/chr6_inv_loci.txt",col.names=F,row.names=F,sep="\t",quote=F)
write.table(inv_chr9,"Analysis/chr9_inv_loci.txt",col.names=F,row.names=F,sep="\t",quote=F)
loci %>% filter(ID %ni% c(inv_chr4$ID,inv_chr6$ID,inv_chr9$ID)) %>%
  select(CHROM,POS,ID) %>%
  write.table(.,"Analysis/non_inv_loci.txt",col.names=F,row.names=F,sep="\t",quote=F)
