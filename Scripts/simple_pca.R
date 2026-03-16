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

# Read vcf in
vcf <- read.vcfR("Variants/MI_2023_all_data_RECODED.vcf")

# Remove those not on chromosomes
vcf <- vcf[which(vcf@fix[,1] != "99")]

# Get missing data
miss <- read.table("Variants/out.imiss",header=T,stringsAsFactors=F)[,c(1,5)]
colnames(miss) <- c("Sample","Miss")

# Get the genome file
genome <- read.table("References/GCF_947568905.1_xbOstEdul1.1_genomic.fna.fai")[1:10,1:2]
colnames(genome) <- c("Contig_ID","Length")
genome$Chromosome_ID <- 1:10

# Get population information and individual assignments
pops <- read.table("Data/site_details.txt",header=T,stringsAsFactors=F)
inds <- read.table("Data/pop_assignment_14k.txt",header=T,stringsAsFactors=F)

# Conversions and pca running
vcf_pca_genind <- vcfR2genind(vcf)
vcf_pca_genind_re <- adegenet::tab(vcf_pca_genind, freq=TRUE, NA.method="mean",NA.rm = TRUE)
pca.adults <- ade4::dudi.pca(vcf_pca_genind_re, center=TRUE, scale=FALSE,scannf = FALSE, nf = 6)

# Get scores into data frame
pca_scores <- pca.adults$li
colnames(pca_scores) <-  c("PC1","PC2","PC3","PC4","PC5","PC6")
pca_scores$Sample <- rownames(pca_scores)
pca_scores <- merge(pca_scores,inds)

# Add in missing data
pca_scores <- merge(pca_scores,miss)

# Get the PC1/PC2 loadings
loadings <- (pca.adults$eig[1:2]/sum(pca.adults$eig)) * 100

# Plot PCA, colour by type
p1 <- pca_scores %>%
  ggplot(aes(x=PC1,y=PC2)) +
  geom_point(size=1.5,aes(colour=Population)) + 
  theme_bw() +
  theme(axis.ticks=element_blank(),
        panel.grid.minor=element_blank(),
        legend.title = element_blank(),
        legend.position="left") +
  labs(x=paste0("PC1 (",round(loadings[1],2)," %)"),
       y=paste0("PC2 (",round(loadings[2],2)," %)"))

# Also histograms for x and y axes
hist_1 <- pca_scores %>%
  ggplot(aes(x=PC1)) + geom_histogram(aes(fill=Population),
                                      alpha=0.75,position = 'identity',bins=50) + 
  scale_fill_discrete(guide="none") + 
  theme_void()

hist_2 <- pca_scores %>%
  ggplot(aes(y=PC2)) + geom_histogram(aes(fill=Population),
                                      alpha=0.75,position = 'identity',bins=50) + 
  scale_fill_discrete(guide="none") + 
  theme_void()

layout <- "
AAAB
CCCD
CCCD
CCCD
"

p <- hist_1 + plot_spacer() +
  p1 + hist_2 + plot_layout(design = layout)

png("Figures/all_sites_pca.png",res=300,width=7,height=7,units='in')
plot(p)
dev.off()

# Are the intermediate samples explained by missing data?
ggplot(pca_scores) + 
  geom_point(aes(x=PC1,y=PC2,colour=sqrt(Miss))) + 
  scale_colour_viridis_c()
# Mostly, yes

# How many samples would we lose by dropping certain proportions of missing data
miss_i <- seq(0.1,0,-0.005)
for(i in miss_i){
  tmp_ <- merge(miss,inds) %>% 
    group_by(Population) %>%
    dplyr::summarise(Remaining=sum(Miss <= i)/n(),
                     Max_Miss=i,
                     Dropped=sum(Miss > i))
  assign(paste0("missing_",i),tmp_)
}
miss_i <- as.data.frame(do.call(rbind,mget(ls(pattern="^missing_"))))
ggplot(miss_i) +
  geom_line(aes(x=Max_Miss,y=Remaining,
                colour=Population,group=Population))
ggplot(miss_i) +
  geom_line(aes(x=Max_Miss,y=Dropped,
                colour=Population,group=Population))
# Seems like optimal is somewhere around 3-4 % maximum missing data

### Inversion identification!

# Now the per SNP loadings
# Now look at loadings for all SNPs
# Extract SNP names (remove .0, .1, .NA)
snp_names <- sub("\\.(0|1|NA)$", "", rownames(pca.adults$c1))

# Combine per SNP loadings into squared sum of loadings
snp_loadings <- as.data.frame(pca.adults$c1) %>%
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
pca_loading_plot <- pca_df %>%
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

png("Figures/pca_loadings.png",res=300,width=12,height=10,units='in')
plot(pca_loading_plot)
dev.off()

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

fig_ <- chr9 + chr4 + chr6 + plot_layout(nrow=1)

png("Figures/pca_loadings_zoom.png",res=300,width=8,height=4,units='in')
plot(fig_)
dev.off()

# Now let's try and home in on the inversion boundary!
chr9 <- pca_df %>%
  filter(Chromosome_ID == 9) %>%
  select(CS1,Position) %>%
  ggplot(aes(x=Position/1e6,y=CS1)) + 
  geom_point(alpha=0.7,stroke=0,size=2,colour="grey20") + 
  theme_bw() + 
  theme(axis.ticks=element_blank()) + 
  ggtitle("Chromosome 9") + 
  labs(x="Position (Mb)") + 
  scale_x_continuous(limits=c(39,41))
chr4 <- pca_df %>%
  filter(Chromosome_ID == 4) %>%
  select(CS2,Position) %>%
  ggplot(aes(x=Position/1e6,y=CS2)) + 
  geom_point(alpha=0.7,stroke=0,size=2,colour="grey20") + 
  theme_bw() + 
  theme(axis.ticks=element_blank()) + 
  ggtitle("Chromosome 4") + 
  labs(x="Position (Mb)") + 
  scale_x_continuous(limits=c(18.5,20))
chr6 <- pca_df %>%
  filter(Chromosome_ID == 6) %>%
  select(CS3,Position) %>%
  ggplot(aes(x=Position/1e6,y=CS3)) + 
  geom_point(alpha=0.7,stroke=0,size=2,colour="grey20") + 
  theme_bw() + 
  theme(axis.ticks=element_blank()) + 
  ggtitle("Chromosome 6") + 
  labs(x="Position (Mb)") + 
  scale_x_continuous(limits=c(85,87))

fig_ <- chr9 + chr4 + chr6 + plot_layout(nrow=1)

png("Figures/pca_loadings_zoom_zoom.png",res=300,width=8,height=4,units='in')
plot(fig_)
dev.off()

# Based on this plot, we can get the SNPs that define the inversion boundaries in our data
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

fig_ <- chr9 + chr4 + chr6 + plot_layout(nrow=1,guides="collect",axes="collect")

png("Figures/pca_loadings_zoom_classified.png",res=300,width=10,height=6,units='in')
plot(fig_)
dev.off()

# Run PCA of each inversion locus, also global structure without inversions
# Genotype each individual using just the inversion loci (kmeans)
# Calculate heterosygosity of each individual within each inversion locus and also without
# Compare heterozygosity within and without inversion loci based on inversion genotype
  # Rationale is that 01 inversion genotypes should be more heterozygous within the inversion boundaries

# Separate the loci from the inversions into distinct objects
loci <- vcf@fix %>% as.data.frame

inv_chr9 <- loci %>% filter(CHROM==9,as.numeric(POS) < (40.25*1e6)) %>% select(CHROM,POS,ID)
inv_chr4 <- loci %>% filter(CHROM==4,as.numeric(POS) < (19.55*1e6)) %>% select(CHROM,POS,ID)
inv_chr6 <- loci %>% filter(CHROM==6,as.numeric(POS) > (85.75*1e6)) %>% select(CHROM,POS,ID)

IDS=inv_chr6$ID

# Run a PCA on just the first inversion
vcf_tmp <- vcf[vcf@fix[,3] %in% IDS]
vcf_pca_genind <- vcfR2genind(vcf_tmp)
vcf_pca_genind_re <- adegenet::tab(vcf_pca_genind, freq=TRUE, NA.method="mean",NA.rm = TRUE)
pca.adults <- ade4::dudi.pca(vcf_pca_genind_re, center=TRUE, scale=FALSE,scannf = FALSE, nf = 6)
pca_scores <- pca.adults$li
colnames(pca_scores) <-  c("PC1","PC2","PC3","PC4","PC5","PC6")
pca_scores$Sample <- rownames(pca_scores)
pca_scores$Pop <- substr(pca_scores$Sample,1,1)

# Add in missing data
pca_scores <- merge(pca_scores,miss)

# Get the PC1/PC2 loadings
loadings <- (pca.adults$eig[1:2]/sum(pca.adults$eig)) * 100

# Plot PCA, colour by type
p1 <- pca_scores %>%
  filter(Miss < 0.035) %>%
  merge(.,inds) %>%
  ggplot(aes(x=PC1,y=PC2)) +
  geom_point(size=1.5,aes(colour=Population)) + 
  theme_bw() +
  theme(axis.ticks=element_blank(),
        panel.grid.minor=element_blank(),
        legend.title = element_blank(),
        legend.position="left") + 
  labs(x=paste0("PC1 (",round(loadings[1],2)," %)"),
         y=paste0("PC2 (",round(loadings[2],2)," %)"))

png(paste0("Figures/inversion_",unique(vcf_tmp@fix[,1]),"_pca.png"),
    res=300,width=6,height=6,units="in")
plot(p1)
dev.off()

# Genotype all individuals for this inversion
# K means clustering of the three pc1
clusters <- kmeans(pca_scores$PC1, 3, iter.max = 500, nstart = 5,
                   algorithm = c("Lloyd"), trace=FALSE)

# Decide which one is homa,het,homb
homa=which.min(clusters$centers[,1])
homb=which.max(clusters$centers[,1])
het=c(1,2,3)[c(1,2,3) %ni% c(homa,homb)]

# Use these clusters assignments to genotype
pca_scores$Cluster=clusters$cluster
pca_scores <- pca_scores %>%
  mutate(Genotype=case_when(
    Cluster==homa ~ "Homozygote_A",
    Cluster==homb ~ "Homozygote_B",
    Cluster==het ~ "Heterozygote",
    .default=NA
  ),
  Genotype=factor(Genotype,
                  levels=c("Homozygote_A",
                           "Heterozygote",
                           "Homozygote_B"),
                  labels=c("Homozygote_A",
                           "Heterozygote",
                           "Homozygote_B")))


# Replot with just these
p2 <- ggplot(pca_scores %>% filter(Miss < 0.035)) + 
  geom_point(aes(x=PC1,y=PC2,colour=as.factor(Genotype)),size=1.5) +
  theme_bw() +
  theme(axis.ticks=element_blank(),
        panel.grid.minor=element_blank(),
        legend.title = element_blank(),
        legend.position="left") + 
  labs(x=paste0("PC1 (",round(loadings[1],2)," %)"),
       y=paste0("PC2 (",round(loadings[2],2)," %)")) + 
  scale_colour_manual(values=c("red","purple","blue"))

# Get the inversion genotypes, calculate frequencies per population and plot
p3 <- pca_scores %>% merge(.,inds) %>%
  group_by(Population) %>%
  count(Genotype) %>%
  ggplot(aes(fill=Genotype, y=n, x=Population)) + 
  geom_bar(position="fill", stat="identity") + 
  theme_bw() + 
  scale_fill_manual(values=c("red","purple","blue")) + 
  theme(axis.text.x=element_text(angle=45,hjust=1),
        axis.title=element_blank())

# Put it all together
layout <- "
AC
BC
"

plot_ <- p1 + p2 + p3 + 
  plot_layout(axis="collect",design=layout) + 
  plot_annotation(title=paste0("Chromosome ",unique(vcf_tmp@fix[,1]),
                               " inversion genotypes"))

png(paste0("Figures/inversion_genotype_chr",unique(vcf_tmp@fix[,1]),".png"),
    res=300,width=8,height=8,units='in')
plot(plot_)
dev.off()

### PCA without the inversions

# What about without any of the inversions
vcf_tmp <- vcf[vcf@fix[,3] %ni% c(inv_chr6$ID,inv_chr4$ID,inv_chr9$ID)]
vcf_pca_genind <- vcfR2genind(vcf_tmp)
vcf_pca_genind_re <- adegenet::tab(vcf_pca_genind, freq=TRUE, NA.method="mean",NA.rm = TRUE)
pca.adults <- ade4::dudi.pca(vcf_pca_genind_re, center=TRUE, scale=FALSE,scannf = FALSE, nf = 6)
pca_scores <- pca.adults$li
colnames(pca_scores) <-  c("PC1","PC2","PC3","PC4","PC5","PC6")
pca_scores$Sample <- rownames(pca_scores)
pca_scores <- merge(pca_scores,inds)
pca_scores <- merge(pca_scores,miss)
loadings <- (pca.adults$eig[1:6]/sum(pca.adults$eig)) * 100
p1 <- pca_scores %>%
  filter(Miss < 0.035) %>%
  ggplot(aes(x=PC1,y=PC2)) +
  geom_point(size=1.5,aes(colour=Population)) + 
  theme_bw() +
  theme(axis.ticks=element_blank(),
        panel.grid.minor=element_blank(),
        legend.title = element_blank(),
        legend.position="left") + 
  labs(x=paste0("PC1 (",round(loadings[1],2)," %)"),
       y=paste0("PC2 (",round(loadings[2],2)," %)"))

p2 <- pca_scores %>%
  filter(Miss < 0.035) %>%
  ggplot(aes(x=PC3,y=PC4)) +
  geom_point(size=1.5,aes(colour=Population)) + 
  theme_bw() +
  theme(axis.ticks=element_blank(),
        panel.grid.minor=element_blank(),
        legend.title = element_blank(),
        legend.position="left") + 
  labs(x=paste0("PC3 (",round(loadings[3],2)," %)"),
       y=paste0("PC4 (",round(loadings[4],2)," %)"))

p3 <- pca_scores %>%
  filter(Miss < 0.06) %>%
  ggplot(aes(x=PC5,y=PC6)) +
  geom_point(size=1.5,aes(colour=Population)) + 
  theme_bw() +
  theme(axis.ticks=element_blank(),
        panel.grid.minor=element_blank(),
        legend.title = element_blank(),
        legend.position="left") + 
  labs(x=paste0("PC5 (",round(loadings[5],2)," %)"),
       y=paste0("PC6 (",round(loadings[6],2)," %)"))

png("Figures/no_inv_pca.png",res=300,width=10,height=4,units='in')
p1 + p2 + p3 + plot_layout(guides="collect")
dev.off()

# Inversion allele frequencies across the sites

# Get ROI and NI county border shapefiles and combine
ROI_counties <- st_read("/Users/ollie/Documents/UCC_Sync/Projects/2024_Hybrid_SNP_Monitoring/Shapefiles/ROI_Counties/Census2011_Admin_Counties_generalised20m.shp", quiet = TRUE)
NI_counties <-  st_read("/Users/ollie/Documents/UCC_Sync/Projects/2024_Hybrid_SNP_Monitoring/Shapefiles/NI_Counties/OSNI_Open_Data_-_50K_Boundaries_-_NI_Counties.shp", quiet = TRUE)

# Now read in Shannon-aware shapefile and crop both by it
shannon_roi <- st_read("/Users/ollie/Documents/UCC_Sync/Projects/2024_Hybrid_SNP_Monitoring/Shapefiles/Isles/Ir_UK.shp")
shannon_roi <- sf::st_transform(shannon_roi,
                                crs=st_crs(ROI_counties))
Ireland <- st_intersection(ROI_counties, shannon_roi)
N_Ireland <- st_intersection(NI_counties, shannon_roi)

# Now Get site details
site_details <- read.table("Data/site_details.txt",header=T,stringsAsFactors = F)

# Now get rivers and lakes for ROI
lakes <- st_read("/Users/ollie/Documents/UCC_Sync/Projects/2024_Hybrid_SNP_Monitoring/Shapefiles/Rivers&Lakes/Shapefiles/WFD_LakeSegment.shp")
rivers <- st_read("/Users/ollie/Documents/UCC_Sync/Projects/2024_Hybrid_SNP_Monitoring/Shapefiles/Rivers&Lakes/Shapefiles/WATER_RivNetRoutes.shp")
rivers_NI <- st_read("/Users/ollie/Documents/UCC_Sync/Projects/2024_Hybrid_SNP_Monitoring/Shapefiles/Rivers_NI/ehsgis_EHS_RiverSegment.shp")
lakes_NI <- st_read("/Users/ollie/Documents/UCC_Sync/Projects/2024_Hybrid_SNP_Monitoring/Shapefiles/Lakes_of_Northern_Ireland_-1269863036628210058/Lakes_of_Northern_Ireland.shp")

# Also save a base map
base_map <- ggplot() +
  geom_sf(data=Ireland, colour=NA,fill="grey95") +
  geom_sf(data=N_Ireland, colour=NA,fill="grey82") +
  geom_sf(data=Ireland, colour="black",fill=NA) +
  geom_sf(data=N_Ireland, colour="black",fill=NA,alpha=0.2) +
  theme_bw() + 
  labs(x="Long",y="Lat") +
  annotation_scale(location = "br", width_hint = 0.4) +
  annotation_north_arrow(location = "br", which_north = "true", 
                         pad_x = unit(0.75, "in"), pad_y = unit(0.5, "in"),
                         style = north_arrow_fancy_orienteering) +
  coord_sf(xlim = c(0,390000), ylim = c(25000,450000))

# Now get all individuals genotyped at every locus

vcf_tmp <- vcf[vcf@fix[,3] %in% inv_chr6$ID]
vcf_pca_genind <- vcfR2genind(vcf_tmp)
vcf_pca_genind_re <- adegenet::tab(vcf_pca_genind, freq=TRUE, NA.method="mean",NA.rm = TRUE)
pca.adults <- ade4::dudi.pca(vcf_pca_genind_re, center=TRUE, scale=FALSE,scannf = FALSE, nf = 6)
pca_scores <- pca.adults$li
colnames(pca_scores) <-  c("PC1","PC2","PC3","PC4","PC5","PC6")
pca_scores$Sample <- rownames(pca_scores)
clusters <- kmeans(pca_scores$PC1, 3, iter.max = 500, nstart = 5,
                   algorithm = c("Lloyd"), trace=FALSE)
homa=which.min(clusters$centers[,1])
homb=which.max(clusters$centers[,1])
het=c(1,2,3)[c(1,2,3) %ni% c(homa,homb)]
pca_scores$Cluster=clusters$cluster
pca_scores <- pca_scores %>%
  mutate(Genotype=case_when(
    Cluster==homa ~ 0,
    Cluster==homb ~ 2,
    Cluster==het ~ 1,
    .default=NA
  ))
chr6_inv_genos <- pca_scores[,c(7,9)]

vcf_tmp <- vcf[vcf@fix[,3] %in% inv_chr4$ID]
vcf_pca_genind <- vcfR2genind(vcf_tmp)
vcf_pca_genind_re <- adegenet::tab(vcf_pca_genind, freq=TRUE, NA.method="mean",NA.rm = TRUE)
pca.adults <- ade4::dudi.pca(vcf_pca_genind_re, center=TRUE, scale=FALSE,scannf = FALSE, nf = 6)
pca_scores <- pca.adults$li
colnames(pca_scores) <-  c("PC1","PC2","PC3","PC4","PC5","PC6")
pca_scores$Sample <- rownames(pca_scores)
clusters <- kmeans(pca_scores$PC1, 3, iter.max = 500, nstart = 5,
                   algorithm = c("Lloyd"), trace=FALSE)
homa=which.min(clusters$centers[,1])
homb=which.max(clusters$centers[,1])
het=c(1,2,3)[c(1,2,3) %ni% c(homa,homb)]
pca_scores$Cluster=clusters$cluster
pca_scores <- pca_scores %>%
  mutate(Genotype=case_when(
    Cluster==homa ~ 0,
    Cluster==homb ~ 2,
    Cluster==het ~ 1,
    .default=NA
  ))
chr4_inv_genos <- pca_scores[,c(7,9)]

vcf_tmp <- vcf[vcf@fix[,3] %in% inv_chr9$ID]
vcf_pca_genind <- vcfR2genind(vcf_tmp)
vcf_pca_genind_re <- adegenet::tab(vcf_pca_genind, freq=TRUE, NA.method="mean",NA.rm = TRUE)
pca.adults <- ade4::dudi.pca(vcf_pca_genind_re, center=TRUE, scale=FALSE,scannf = FALSE, nf = 6)
pca_scores <- pca.adults$li
colnames(pca_scores) <-  c("PC1","PC2","PC3","PC4","PC5","PC6")
pca_scores$Sample <- rownames(pca_scores)
clusters <- kmeans(pca_scores$PC1, 3, iter.max = 500, nstart = 5,
                   algorithm = c("Lloyd"), trace=FALSE)
homa=which.min(clusters$centers[,1])
homb=which.max(clusters$centers[,1])
het=c(1,2,3)[c(1,2,3) %ni% c(homa,homb)]
pca_scores$Cluster=clusters$cluster
pca_scores <- pca_scores %>%
  mutate(Genotype=case_when(
    Cluster==homa ~ 0,
    Cluster==homb ~ 2,
    Cluster==het ~ 1,
    .default=NA
  ))
chr9_inv_genos <- pca_scores[,c(7,9)]

inversion_genotypes <-
  data.frame(Sample=chr4_inv_genos$Sample,
             Chr4_Inv=chr4_inv_genos$Genotype,
             Chr6_Inv=chr6_inv_genos$Genotype,
             Chr9_Inv=chr9_inv_genos$Genotype) %>%
  merge(inds)

inversion_alleles_frequency <-
  inversion_genotypes %>%
  group_by(Population) %>%
  dplyr::summarise(A4_AF=sum(Chr4_Inv)/(2*n()),
                   A6_AF=sum(Chr6_Inv)/(2*n()),
                   A9_AF=sum(Chr9_Inv)/(2*n()))

inversion_alleles_plot <- merge(inversion_alleles_frequency,site_details) %>%
  sf::st_as_sf(coords = c("tmp_Easting", "tmp_Northing"),
               crs=st_crs(Ireland))

i4_map <- base_map + 
  geom_sf(data=inversion_alleles_plot,
          aes(fill=A4_AF),
          size=6,pch=23,stroke=1.1) + 
  labs(subtitle="chr4 inversion") + 
  scale_fill_viridis_c()
  
i6_map <- base_map + 
  geom_sf(data=inversion_alleles_plot,
          aes(fill=A6_AF),
          size=6,pch=23,stroke=1.1) + 
  labs(subtitle="chr6 inversion") + 
  scale_fill_viridis_c()

i9_map <- base_map + 
  geom_sf(data=inversion_alleles_plot,
          aes(fill=A9_AF),
          size=6,pch=23,stroke=1.1) + 
  labs(subtitle="chr9 inversion") + 
  scale_fill_viridis_c()

i4_map + i6_map + i9_map

# In any of these, is there an excess of heterozygotes?

inversion_genotypes %>%
  tidyr::pivot_longer(cols=starts_with("Chr"),
                      values_to="Genotype",names_to="Inversion") %>%
  group_by(Population,Inversion) %>%
  dplyr::summarise(Ho=sum(Genotype==1)/n(),
                   AF=sum(Genotype)/(2*n()),
                   He=AF*(1-AF)) %>%
  tidyr::pivot_longer(cols=(starts_with("H")),
                      values_to="Heterozygosity",
                      names_to="Measure") %>%
  ggplot(aes(x=Population,y=Heterozygosity,fill=Measure)) + 
  geom_point(size=3,pch=21) + 
  facet_wrap(~Inversion,nrow=1) + 
  scale_fill_manual(values=c("purple","pink")) + 
  labs(fill="") +
  theme_bw() +
  theme(axis.text.x=element_text(angle=45,hjust=1),
        axis.title.x=element_blank(),
        axis.ticks=element_blank()) + 
  scale_y_continuous(limits=c(0,1),expand=c(0,0))

# Inv4 is as heterozygous as expected
# Inv 6 and 9 are more heterozygous than expected





# What if we only looked at one genotype and did a PCA inside the inversion
homo_inv <- inversion_genotypes %>% filter(Chr9_Inv == 1) %>% pull(Sample)
# Subset the PCA to get only these loci
vcf_tmp <- vcf[sample = homo_inv]
vcf_tmp <- vcf_tmp[vcf_tmp@fix[,3] %in% inv_chr9$ID]
vcf_pca_genind <- vcfR2genind(vcf_tmp)
vcf_pca_genind_re <- adegenet::tab(vcf_pca_genind, freq=TRUE, NA.method="mean",NA.rm = TRUE)
pca.adults <- ade4::dudi.pca(vcf_pca_genind_re, center=TRUE, scale=FALSE,scannf = FALSE, nf = 6)
pca_scores <- pca.adults$li
colnames(pca_scores) <-  c("PC1","PC2","PC3","PC4","PC5","PC6")
pca_scores$Sample <- rownames(pca_scores)
pca_scores <- merge(pca_scores,inds)
ggplot(pca_scores,aes(x=PC1,y=PC2,colour=Population)) +
  geom_point()






# What if we calculated the loadings of all SNPs when only examining Chr6 inversion
vcf_tmp <- vcf[vcf@fix[,3] %in% inv_chr6$ID]
vcf_pca_genind <- vcfR2genind(vcf_tmp)
vcf_pca_genind_re <- adegenet::tab(vcf_pca_genind, freq=TRUE, NA.method="mean",NA.rm = TRUE)
pca.adults <- ade4::dudi.pca(vcf_pca_genind_re, center=TRUE, scale=FALSE,scannf = FALSE, nf = 6)
snp_names <- sub("\\.(0|1|NA)$", "", rownames(pca.adults$c1))
snp_loadings <- as.data.frame(pca.adults$c1) %>%
  mutate(SNP = snp_names) %>%
  group_by(SNP) %>%
  summarise(across(starts_with("CS"),
                   ~ sum(.^2)))
colnames(snp_loadings)[1] <- c("ID")
positions <- vcf@fix[,1:3]
colnames(positions) <- c("Chromosome_ID","Position","ID")
snp_loadings <- merge(snp_loadings,positions)
snp_loadings$Position <- as.numeric(snp_loadings$Position)
snp_loadings$Chromosome_ID <- as.numeric(snp_loadings$Chromosome_ID)

ggplot(snp_loadings,aes(x=Position,y=CS1)) + geom_point()
ggplot(snp_loadings,aes(x=Position,y=CS2)) + geom_point()




###
### Better delineation method from Matschiner

ld <- read.table("Variants/all_samples_ld.geno.ld",header=T)
ld_summ <- ld %>% filter(R.2 > 0.8) %>%
  group_by(CHR,POS1) %>%
  dplyr::summarise(SNP_DISTANCE=sum(POS2-POS1)) %>%
  ungroup
ld_summ %>%
  filter(CHR %in% c(4,6,9)) %>%
  ggplot(aes(x=POS1,y=SNP_DISTANCE)) + 
  geom_line() + 
  facet_grid(.~CHR,scales="free_x",space="free_x")
