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
  library(statebins)
  library(parsnip)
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

# Get all locus names
snp_ids <- as.data.frame(vcf@fix[,c(1:5)])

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
pops <- read.table("Data/site_details.txt",header=T,stringsAsFactors=F,
                   comment.char="^")[1:6,] %>%
  mutate(Population=factor(Population,
                           levels=c("Lough_Swilly",
                                    "Clew_Bay",
                                    "Kilkieran_Bay",
                                    "Galway_Bay",
                                    "Tralee_Bay",
                                    "Cork_Harbour"),
                           labels=c("Lough_Swilly",
                                    "Clew_Bay",
                                    "Kilkieran_Bay",
                                    "Galway_Bay",
                                    "Tralee_Bay",
                                    "Cork_Harbour"))) %>%
  arrange(Population)

inds <- read.table("Data/pop_assignment_14k.txt",header=T,stringsAsFactors=F) %>%
  mutate(Population=factor(Population,
                           levels=c("Lough_Swilly",
                                    "Clew_Bay",
                                    "Kilkieran_Bay",
                                    "Galway_Bay",
                                    "Tralee_Bay",
                                    "Cork_Harbour"),
                           labels=c("Lough_Swilly",
                                    "Clew_Bay",
                                    "Kilkieran_Bay",
                                    "Galway_Bay",
                                    "Tralee_Bay",
                                    "Cork_Harbour"))) %>%
  arrange(Population)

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
pca_scores <- merge(pca_scores,inds) %>%
  mutate(Population=factor(Population,
                           levels=c("Lough_Swilly",
                                    "Clew_Bay",
                                    "Kilkieran_Bay",
                                    "Galway_Bay",
                                    "Tralee_Bay",
                                    "Cork_Harbour"),
                           labels=c("Lough_Swilly",
                                    "Clew_Bay",
                                    "Kilkieran_Bay",
                                    "Galway_Bay",
                                    "Tralee_Bay",
                                    "Cork_Harbour")))

# Add in missing data
pca_scores <- merge(pca_scores,miss)

# Get the PC1/PC2 loadings
loadings <- 100*pca_all$eig/sum(pca_all$eig)

# Plot PCA, colour by type
unfiltered_pca <- pca_scores %>%
  ggplot(aes(x=PC1,y=PC2)) +
  geom_vline(xintercept=0,linewidth=0.25) + geom_hline(yintercept=0,linewidth=0.25) +
  geom_point(size=1.5,aes(colour=Population)) + 
  theme_bw() +
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank(),
        legend.title = element_blank(),
        legend.position="left") +
  labs(x=paste0("PC1 (",round(loadings[1],2)," %)"),
       y=paste0("PC2 (",round(loadings[2],2)," %)")) + 
  scale_colour_manual(breaks=pops$Population,
                      values=pops$Colour,
                      labels=gsub("_"," ",pops$Population))

png("Figures/unfiltered_pca.png",res=300,width=6,height=5,units='in')
plot(unfiltered_pca)
dev.off()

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
colnames(snp_loadings) <- gsub("CS","PC",colnames(snp_loadings))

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
pca_loadings_plot <- pca_df %>%
  tidyr::pivot_longer(starts_with("PC"),names_to="PC",values_to="Loading") %>%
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
  facet_wrap(~PC,scales="free_y",ncol=1)

png("Figures/pca_loadings_plot.png",res=300,width=6,height=6,units='in')
plot(pca_loadings_plot)
dev.off()

# There are large regions on chromosomes 9, 4, and 6 that contribute disproportionately to structure

# For each of the three apparent inversions, let's plot the chromosome separately
pc_loadings_plot_df <- rbind(pca_df %>% filter(Chromosome_ID==9) %>% 
        mutate(PC=PC1,Inversion=ifelse(Position <= 40951382,T,F)) %>% 
        select(Chromosome_ID,Position,PC,Inversion),
      pca_df %>% filter(Chromosome_ID==4) %>%
        mutate(PC=PC2,Inversion=ifelse(Position <= 18527911,T,F)) %>% 
        select(Chromosome_ID,Position,PC,Inversion),
      pca_df %>% filter(Chromosome_ID==6) %>% 
        mutate(PC=PC3,Inversion=ifelse(Position >= 85810659,T,F)) %>% 
        select(Chromosome_ID,Position,PC,Inversion))

pc_loadings_plot <- pc_loadings_plot_df %>%
  mutate(Chromosome_ID=factor(Chromosome_ID,
                              levels=c(4,6,9),
                              labels=c("Chromosome 4: NC_079167.1",
                                       "Chromosome 6: NC_079169.1",
                                       "Chromosome 9: NC_079172.1"))) %>%
  ggplot(aes(x=Position/1e6,y=PC,colour=Inversion)) + 
  geom_point() + 
  facet_grid(.~Chromosome_ID,scales="free",space="free") + 
  scale_colour_manual(values=c("grey20","orange")) +
  theme_bw() + 
  theme(axis.line.y=element_blank(),
        axis.ticks.y=element_blank(),
        panel.grid=element_blank(),strip.background=element_blank()) + 
  labs(x="Position (Mbp)",y="PC Score",colour="In inversion")

# Use the maximum positions on this to add data onto the ld_summ figure
pc_loadings_plot_df %>%
  group_by(Chromosome_ID) %>%
  dplyr::summarise(Max_Pos=max(Position),
                   Min_Pos=min(Position))

### Analysing inversions with LD data
# Use the Matschiner et al. (2022) cod method to try to define inversion boundaries
ld_summ <- ld %>% 
  filter(R.2 >= 0.8,CHR!=99) %>%
  group_by(CHR,POS1) %>%
  dplyr::summarise(Dist_Sum=sum(POS2-POS1)) %>%
  ungroup %>%
  as.data.frame %>%
  mutate(Chromosome_ID=CHR,Position=POS1)

ld_summ_plot_df <- rbind(ld_summ %>% filter(Chromosome_ID==9) %>% 
                               mutate(Inversion=ifelse(Position <= 40951382,T,F)) %>% 
                               select(Chromosome_ID,Position,Dist_Sum,Inversion),
                         ld_summ %>% filter(Chromosome_ID==4) %>%
                               mutate(Inversion=ifelse(Position <= 18527911,T,F)) %>% 
                           select(Chromosome_ID,Position,Dist_Sum,Inversion),
                         ld_summ %>% filter(Chromosome_ID==6) %>% 
                               mutate(Inversion=ifelse(Position >= 85810659,T,F)) %>% 
                           select(Chromosome_ID,Position,Dist_Sum,Inversion),
                         data.frame(Chromosome_ID=c(4,6,9,4,6,9),
                                    Position=c(94180208,93338714,75454444,
                                               803156,125416,2862740),
                                    Dist_Sum=c(1,1,1,1,1,1),
                                    Inversion=c(F,F,F,F,F,F)))
                         
ld_summ_plot <- ld_summ_plot_df %>%
  ggplot(aes(x=Position/1e6,xend=Position/1e6,
             y=0,yend=Dist_Sum,colour=Inversion)) + 
  geom_segment() + 
  facet_grid(.~Chromosome_ID,scales="free",space="free") + 
  scale_colour_manual(values=c("grey20","orange")) +
  theme_bw() + 
  theme(axis.line.y=element_blank(),
        axis.ticks.y=element_blank(),
        panel.grid=element_blank(),
        strip.background = element_blank(),
        strip.text=element_blank()) + 
  labs(x="Position (Mbp)",y="Sum of distances among\nhigh LD loci",colour="In inversion") + 
  guides(colour="none")

inv_det_plot <- pc_loadings_plot +
  ld_summ_plot + 
  plot_layout(nrow=2,axes="collect",guides="collect")

png("Figures/inv_det_plot.png",res=300,width=9,height=4,units='in')
plot(inv_det_plot)
dev.off()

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
         y=paste0("PC2 (",round(loadings[2],2)," %)")) + 
    scale_colour_manual(breaks=pops$Population,
                        values=pops$Colour)
  
  return(p)
}

pca9 <- inv_pca(vcf[vcf@fix[,3] %in% inv_chr9$ID]) + ggtitle("Chr9")
pca4 <- inv_pca(vcf[vcf@fix[,3] %in% inv_chr4$ID]) + ggtitle("Chr4")
pca6 <- inv_pca(vcf[vcf@fix[,3] %in% inv_chr6$ID]) + ggtitle("Chr6")

pca4 + pca6 + pca9 + plot_layout(nrow=1,guides="collect")

# Clearly three inversions segregating
# On chromosome 6 we see that the second PC maybe captures another structural rearrangement
# But it has as much of the PC variance as the aecond PC in the other inversions
# So it is not more strong than the rest of the geographic structure

# What does LD look like among all loci in the inversion for homokaryotypes of the major inversion?
ld_6 <- read.table("Analysis/chr6_homokaryotype_1.geno.ld",
                   header=T,stringsAsFactors=F) %>%
  filter(!is.nan(R.2))
order_dat <- data.frame(POS=unique(ld_6$POS1)) %>%
  arrange(POS) %>%
  mutate(Order=row_number()) %>%
  merge(snp_ids)
ld_6 <- merge(ld_6,order_dat,by.x="POS1",by.y="POS") %>%
  merge(.,order_dat,by.x="POS2",by.y="POS")

inv6_subinversion_plot <- ggplot() + 
  geom_tile(data=ld_6,
            aes(x=Order.y,y=Order.x,fill=R.2),colour="black") +
  theme_bw() + 
  scale_x_continuous(limits=c(0,80)) +
  scale_fill_gradient(name = expression(R^2),
                      high="darkorange",low="white") + 
  theme(
    axis.title=element_blank(),
    axis.text=element_blank(),
    axis.line=element_blank(),
    panel.grid=element_blank(),
    axis.ticks=element_blank(),
    panel.border=element_blank(),
    legend.position = "inside",
    legend.position.inside = c(0.2, 0.75),
    legend.frame=element_rect(colour="black"),
    legend.ticks = element_line(colour="black")) + 
  geom_text(data=ld_6 %>% 
               filter(Order.x %in% c(1,39,61)) %>% 
               select(POS1,ID.x,Order.x) %>% 
               unique,
             mapping=aes(y=Order.x,x=63,
                         label = paste0(scales::comma(POS1)," bp")),
             colour="black",
            hjust=0,
            size=2)

png("Figures/inv6_subinversion.png",res=300,width=6,height=4.25,units='in')
plot(inv6_subinversion_plot)
dev.off()

### Genotyping the inversions!
# We now use k-means clustering to genotype the inversions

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

# Whichever one is more common in Tralee is the beta allele
beta_allele <- pca_scores %>%
  filter(grepl("^T",Sample)) %>%
  count(Genotype) %>% filter(n==max(n)) %>% pull(Genotype)

pca_scores <- pca_scores %>% 
  mutate(Allele_Identity=case_when(
    Genotype==beta_allele ~ "Beta_Beta",
    Genotype==1 ~ "Alpha_Beta",
    .default="Alpha_Alpha"
  ))

inv9_allele_identity_plot <- 
  ggplot(pca_scores,aes(x=Axis1,y=Axis2,colour=Allele_Identity)) + 
  geom_vline(xintercept=0,linewidth=0.25) + geom_hline(yintercept=0,linewidth=0.25) +
  geom_point(size=0.8) + 
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank()) + 
  scale_colour_manual(values=c("gold","darkorange","firebrick2"),
                      labels=c(expression(alpha * alpha),
                               expression(alpha * beta),
                               expression(beta * beta))) + 
  labs(colour="Inversion\ngenotype",title="Chromosome 9",x="PC1",y="PC2")

# Extract genotypes
inv9_genotypes <- pca_scores[,c(7,9,10)] %>% mutate(Inversion="Chr9")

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

# Whichever one is more common in Tralee is the beta allele
beta_allele <- pca_scores %>%
  filter(grepl("^T",Sample)) %>%
  count(Genotype) %>% filter(n==max(n)) %>% pull(Genotype)

pca_scores <- pca_scores %>% 
  mutate(Allele_Identity=case_when(
    Genotype==beta_allele ~ "Beta_Beta",
    Genotype==1 ~ "Alpha_Beta",
    .default="Alpha_Alpha"
  ))

inv6_allele_identity_plot <- 
  ggplot(pca_scores,aes(x=Axis1,y=Axis2,colour=Allele_Identity)) + 
  geom_vline(xintercept=0,linewidth=0.25) + geom_hline(yintercept=0,linewidth=0.25) +
  geom_point(size=0.8) + 
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank()) + 
  scale_colour_manual(values=c("gold","darkorange","firebrick2"),
                      labels=c(expression(alpha * alpha),
                               expression(alpha * beta),
                               expression(beta * beta))) + 
  labs(colour="Inversion\ngenotype",title="Chromosome 6",x="PC1",y="PC2")

# Extract genotypes
inv6_genotypes <- pca_scores[,c(7,9,10)] %>% mutate(Inversion="Chr6")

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

# Whichever one is more common in Tralee is the alpha allele
alpha_allele <- pca_scores %>%
  filter(grepl("^T",Sample)) %>%
  count(Genotype) %>% filter(n==max(n)) %>% pull(Genotype)

pca_scores <- pca_scores %>% 
  mutate(Allele_Identity=case_when(
    Genotype==alpha_allele ~ "Alpha_Alpha",
    Genotype==1 ~ "Alpha_Beta",
    .default="Beta_Beta"
  ))

inv4_allele_identity_plot <- 
  ggplot(pca_scores,aes(x=Axis1,y=Axis2,colour=Allele_Identity)) + 
  geom_vline(xintercept=0,linewidth=0.25) + geom_hline(yintercept=0,linewidth=0.25) +
  geom_point(size=0.8) + 
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank()) + 
  scale_colour_manual(values=c("gold","darkorange","firebrick2"),
                      labels=c(expression(alpha * alpha),
                               expression(alpha * beta),
                               expression(beta * beta))) + 
  labs(colour="Inversion\ngenotype",title="Chromosome 4",x="PC1",y="PC2")

# Extract genotypes
inv4_genotypes <- pca_scores[,c(7,9,10)] %>% mutate(Inversion="Chr4")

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

### Plot of these too
inv_genotyping_results_plot <- 
  inv4_allele_identity_plot + 
  inv6_allele_identity_plot + 
  inv9_allele_identity_plot + 
  plot_layout(nrow=1,axes="collect",guides="collect") 

png("Figures/inversion_genoptying_results.png",res=300,width=7,height=2,units='in')
plot(inv_genotyping_results_plot)
dev.off()

### Finally, genotype the inv6 nested inversion
vcf_pca_genind <- vcfR2genind(vcf[vcf@fix[,3] %in% inv_chr6$ID])
vcf_pca_genind_re <- adegenet::tab(vcf_pca_genind, freq=TRUE, NA.method="mean",NA.rm = TRUE)
pca_all <- ade4::dudi.pca(vcf_pca_genind_re, center=TRUE, scale=FALSE,scannf = FALSE, nf = 6)
pca_scores <- pca_all$li
pca_scores$Sample <- rownames(pca_scores)

# Simply classify by eye
pca_scores <- pca_scores %>%
  mutate(Genotype=case_when(
    Axis1 > 5 ~ "Alpha_Alpha",
    Axis1 < 5 & Axis1 > 0 & Axis2 > 0 ~ "Alpha_Beta1",
    Axis1 < 5 & Axis1 > 0 & Axis2 < 0 ~ "Alpha_Beta2",
    Axis1 < 0 & Axis2 > 0.5 ~ "Beta1_Beta1",
    Axis1 < 0 & Axis2 < -0.5 ~ "Beta2_Beta2",
    .default="Beta1_Beta2"
  ))

nest_inv_plot <-
ggplot(pca_scores,aes(Axis1,Axis2,colour=Genotype)) + 
  geom_vline(xintercept=0,linewidth=0.25) + geom_hline(yintercept=0,linewidth=0.25) +
  geom_point() + 
  scale_colour_manual(values=c("gold","orange","darkorange3",
                               "red","firebrick3","firebrick4"),
                      labels=c(expression(alpha * alpha),
                               expression(alpha * beta[1]),
                               expression(alpha * beta[2]),
                               expression(beta[1] * beta[1]),
                               expression(beta[1] * beta[2]),
                               expression(beta[2] * beta[2]))) + 
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank()) + 
  labs(colour="Inversion\ngenotype",title="Chromosome 6",subtitle="Nested inversion") + 
  guides(colour=guide_legend(override.aes = list(size=3)))

png("Figures/nested_inv_plot.png",res=300,width=6,height=5,units='in')
plot(nest_inv_plot) 
dev.off()

pca_scores %>%
  select(Sample,Genotype) %>%
  write.table("Analysis/inv6_subinversion_genotypes.txt",
              quote=F,sep="\t",row.names=F,col.names=T)

# PCA of only individuals with the beta allele inside the boundaries of the inversion


### Genotype NEXAR genotyped individuals

# Several more populations were genotyped using a NEXAR array on 83 SNPs which
# were identified as the most predictive of presumed Bonamia exposure status.
# A good chunk of these are in the chromosome 9 inversion, so we can use these
# to genotype the inversion in the new individuals that were only genotyped
# at this reduced set of SNPs.

# Get inversion 9 genotypes for known samples
inv_9_genotypes <- read.table("Analysis/chr9_inv_genotypes.txt",header=T,stringsAsFactors=F)

# Get vcf of all individuals at intersection of nexar and inv9 snps
vcf <- read.vcfR("Variants/phase2_2024_2025_and_14k_inv9_snps.vcf.gz")

# Make data.frame of inversion genotypes for all individuals, including unknown
sample_d <- data.frame(Sample=colnames(vcf@gt)[-1]) %>%
  merge(.,inv_9_genotypes[,c(1,2,3)],all.x=T) %>%
  mutate(Genotype=ifelse(is.na(Allele_Identity),"Unknown",Allele_Identity))

# Perform PCA on vcf and visualise
vcf_pca_genind <- vcfR2genind(vcf)
vcf_pca_genind_re <- adegenet::tab(vcf_pca_genind, freq=TRUE, NA.method="mean",NA.rm = TRUE)
pca_all <- ade4::dudi.pca(vcf_pca_genind_re, center=TRUE, scale=FALSE,scannf = FALSE, nf = 6)
pca_scores <- pca_all$li
colnames(pca_scores) <-  c("PC1","PC2","PC3","PC4","PC5","PC6")
pca_scores$Sample <- rownames(pca_scores)
pca_scores <- merge(pca_scores,sample_d)
loadings <- (pca_all$eig[1:2]/sum(pca_all$eig)) * 100
pca_scores %>%
  ggplot(aes(x=PC1,y=PC2)) +
  geom_point(size=1.5,aes(colour=Allele_Identity)) + 
  theme_bw() +
  theme(axis.ticks=element_blank(),
        panel.grid.minor=element_blank(),
        legend.title = element_blank(),
        legend.position="left") +
  labs(x=paste0("PC1 (",round(loadings[1],2)," %)"),
       y=paste0("PC2 (",round(loadings[2],2)," %)"))

# k-means clustering, using the existing samples as starting points
center_ <- pca_scores %>% filter(Allele_Identity!="Unknown") %>%
  group_by(Genotype) %>% dplyr::summarise(Center_=mean(PC1)) %>%
  pull(Center_)
clusters <- kmeans(x=pca_scores$PC1, center_, iter.max = 500, nstart = 5,
                   algorithm = c("Lloyd"), trace=FALSE)
cluster_assignments <- pca_scores %>%
  mutate(Cluster=clusters$cluster) %>%
  group_by(Cluster) %>%
  count(Allele_Identity) %>%
  filter(n==max(n)) %>% select(-n)
pca_scores <- pca_scores %>%
  select(-Allele_Identity) %>%
  mutate(Cluster=clusters$cluster) %>%
  filter(Sample %ni% inv_9_genotypes$Sample) %>% 
  merge(.,cluster_assignments,by="Cluster")

# Visualise
pca_scores %>%
  ggplot(aes(x=PC1,y=PC2)) +
  geom_point(size=1.5,aes(colour=Allele_Identity)) + 
  theme_bw() +
  theme(axis.ticks=element_blank(),
        panel.grid.minor=element_blank(),
        legend.title = element_blank(),
        legend.position="left") +
  labs(x=paste0("PC1 (",round(loadings[1],2)," %)"),
       y=paste0("PC2 (",round(loadings[2],2)," %)"))

# Write the genotypes
nexar_inv_genotypes <- pca_scores %>%
  mutate(Genotype=case_when(
    Allele_Identity=="Alpha_Alpha" ~ 2,
    Allele_Identity=="Alpha_Beta" ~ 1,
    Allele_Identity=="Beta_Beta" ~ 0,
    .default=NA
  )) %>%
  select(Sample,Genotype,Allele_Identity) %>% mutate(Inversion="Chr9")
write.table(nexar_inv_genotypes,"Analysis/chr9_inv_genotypes_NEXAR.txt",
            col.names=T,row.names=F,sep="\t",quote=F)

# Also produce VCFs of these

# Starting with just the regular alpha and beta genotypes





tmp <- readLines("Variants/MI_2023_all_data_RECODED_SORTED_miss0.03.vcf")
tmp <- tmp[1:(which(grepl("#CHROM",tmp)) - 1)]
tmp <- tmp[!grepl("FORMAT|bcftools|INFO|source",tmp)]
header <- c(tmp,'##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')

# Format genotypes for tail of fail
tail <- rbind(inv9_genotypes %>% 
  mutate(Geno=case_when(
    Genotype == 0 ~ "0/0",
    Genotype == 1 ~ "0/1",
    Genotype == 2 ~ "1/1",
    .default="./.")) %>% 
  select(Sample,Geno) %>%
  tidyr::pivot_wider(names_from=Sample,values_from=Geno) %>%
  mutate(CHROM=9,POS=1,ID=".",REF="A",ALT="T",QUAL=999,FILTER="PASS",INFO=".",FORMAT="GT") %>%
  select(CHROM,POS,ID,REF,ALT,QUAL,FILTER,INFO,FORMAT,ends_with("CEL")),
  inv6_genotypes %>% 
    mutate(Geno=case_when(
      Genotype == 0 ~ "0/0",
      Genotype == 1 ~ "0/1",
      Genotype == 2 ~ "1/1",
      .default="./.")) %>% 
    select(Sample,Geno) %>%
    tidyr::pivot_wider(names_from=Sample,values_from=Geno) %>%
    mutate(CHROM=6,POS=1,ID=".",REF="A",ALT="T",QUAL=999,FILTER="PASS",INFO=".",FORMAT="GT") %>%
    select(CHROM,POS,ID,REF,ALT,QUAL,FILTER,INFO,FORMAT,ends_with("CEL")),
  inv4_genotypes %>% 
    mutate(Geno=case_when(
      Genotype == 0 ~ "0/0",
      Genotype == 1 ~ "0/1",
      Genotype == 2 ~ "1/1",
      .default="./.")) %>% 
    select(Sample,Geno) %>%
    tidyr::pivot_wider(names_from=Sample,values_from=Geno) %>%
    mutate(CHROM=4,POS=1,ID=".",REF="A",ALT="T",QUAL=999,FILTER="PASS",INFO=".",FORMAT="GT") %>%
    select(CHROM,POS,ID,REF,ALT,QUAL,FILTER,INFO,FORMAT,ends_with("CEL")))
colnames(tail)[1] <- "#CHROM"
  
# Write the header and the tail
cat(header,file="Variants/header_tmp1",append=F,sep="\n")
write.table(x = tail,file="Variants/tail_tmp1",quote=F,sep="\t",col.names=T,row.names=F)
system("cat Variants/header_tmp1 Variants/tail_tmp1 > Variants/inversion_genotypes.vcf ; rm Variants/*tmp1")

