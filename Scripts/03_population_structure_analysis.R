# Script to analyse oyster neutral population structure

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
  library(tidybins)
  library(ggtree)
  library(ggnewscale)
  library(sf)
  library(ape)
  library(phytools)
})

# Functions

# Not in
`%ni%` <- Negate(`%in%`)

# Function to turn a vcf object into a tidy data.frame
tidy_vcf <- function(vcf){
  vcf_tidy <- vcf %>% 
    extract_gt_tidy() %>% 
    select(-gt_GT_alleles) %>% 
    mutate(gt1 = str_split_fixed(gt_GT, "/", n = 2)[,1],
           gt2 = str_split_fixed(gt_GT, "/", n = 2)[,2],
           geno_code = case_when(
             # homozygous for reference allele = 0
             gt1 == 0 & gt2 == 0 ~ 0,
             # heterozygous = 1
             gt1 == 0 & gt2 == 1 ~ 1,
             gt1 == 1 & gt2 == 0 ~ 1,
             # homozygous for alternate allele = 2
             gt1 == 1 & gt2 == 1 ~ 2,
             # missing data = 9
             gt1 == "" | gt2 == "" ~ 9
           )) %>% 
    select(-gt_GT, -gt1, -gt2)
  return(vcf_tidy)
}

# Function to take the output of snmf analysis and plot Q for the best K
plot_snmf <- function(snmf_run,k=2){
  
  # What is the best run?
  best_run <- which.min(cross.entropy(snmf_run, K = k))
  
  # Let's get those ancestry coefficients
  q_df <- as.data.frame(LEA::Q(snmf_run, K = k, run = best_run))
  colnames(q_df) <- paste0("P", 1:k)
  
  # Add sample and population in
  q_df$Sample <- colnames(vcf_geno)
  q_df <- merge(q_df,inds) %>% 
    arrange(Population,Sample) %>% 
    mutate(Order=row_number(),
           True_Pop=factor(Population,
                           levels=pops$Population,
                           labels=gsub("_"," ",pops$Population))) %>%
    select(-Population)
  
  # Transform for plotting
  q_df_long <- q_df %>% 
    pivot_longer(cols = starts_with("P"), names_to = "Anc_Pop", values_to = "q") %>%
    group_by(Sample) %>%
    mutate(likely_assignment = Anc_Pop[which.max(q)],
           assignment_prob = max(q)) %>%
    ungroup %>%
    # arrange the data set by the ancestry coefficients
    arrange(likely_assignment, assignment_prob) %>% 
    # this ensures that the factor levels for the individuals follow the ordering we just did. This is necessary for plotting
    mutate(Sample = forcats::fct_inorder(factor(Sample)))
  
  # Plot
  plot_ <- q_df_long %>% 
    ggplot() +
    geom_col(aes(x = Sample, y = q, fill = Anc_Pop),width=1) +
    scale_fill_manual(values=colours[1:k]) + 
    theme_bw() +
    theme(panel.spacing.x = unit(0, "lines"),
          axis.line = element_blank(),
          axis.text = element_blank(),
          panel.background = element_blank(),
          axis.title = element_blank(),
          panel.grid = element_blank(),
          axis.ticks=element_blank()
    ) + 
    facet_grid(.~True_Pop,scales="free_x",space="free_x") + 
    coord_cartesian(ylim=c(0,1),expand=0)
  
  return(plot_)
  
}

# Genome plots
source("Scripts/genome_plots.R")

### Data

## Genome
genome <- read.table("References/GCF_947568905.1_xbOstEdul1.1_genomic.fna.fai")[1:10,1:2]
colnames(genome) <- c("Chromosome_Number","Length")
genome$Chromosome_ID <- 1:10

## Population information
pops <- read.table("Data/site_details.txt",header=T,stringsAsFactors=F,comment.char="^")[1:6,]
pops <- pops %>% mutate(Population=factor(Population,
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
inds <- read.table("Data/pop_assignment_14k.txt",header=T,stringsAsFactors=F)
inds <- inds %>% mutate(Population=factor(Population,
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

# Additional full population set for plotting supplementary map
pops_full <- read.table("Data/site_details.txt",header=T,stringsAsFactors=F,comment.char="^") %>% 
  mutate(Population=factor(Population,
                           levels=c("Lough_Swilly",
                                    "Clew_Bay",
                                    "Beirtheach_Bui_Bay",
                                    "Kilkieran_Bay",
                                    "Galway_Bay",
                                    "Tralee_Bay",
                                    "Portmagee",
                                    "Cork_Harbour"),
                           labels=c("Lough_Swilly",
                                    "Clew_Bay",
                                    "Beirtheach_Bui_Bay",
                                    "Kilkieran_Bay",
                                    "Galway_Bay",
                                    "Tralee_Bay",
                                    "Portmagee",
                                    "Cork_Harbour"))) %>%
  arrange(Population)


## PCA results
eigenvec <- read.table("Analysis/all_inds_no_inv_pruned0.1_plink_pca.eigenvec",header=F)[,-2]
eigenval <- as.numeric(readLines("Analysis/all_inds_no_inv_pruned0.1_plink_pca.eigenval"))
colnames(eigenvec) <- c("Sample",paste0("PC",1:20))
eigenvec <- merge(eigenvec,inds) %>%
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

## Get FST data
# Define vector of population contrasts to get data from
# I lazily did all contrasts even though some are redundant
pop_pairs <- as.data.frame(t(combn(c("L","C","K","G","T","R"),2)))
colnames(pop_pairs) <- c("Pop1","Pop2")
pop_pairs$FST_Mean <- NA ; pop_pairs$FST_Weighted <- NA
for(i in 1:nrow(pop_pairs)){
  
  # Get log file for that contrast
  log_ <- readLines(paste0("Analysis/FST/",pop_pairs[i,1],"_",pop_pairs[i,2],".log"))
  # Extract mean and weighted fst
  pop_pairs$FST_Mean[i] <- as.numeric(str_split(log_[16],":")[[1]][2])
  pop_pairs$FST_Weighted[i] <- as.numeric(str_split(log_[17],":")[[1]][2])
  
}

# Attach rows of pop1==pop2 for plotting cleanly
pop_pairs <- rbind(pop_pairs,
                  data.frame(Pop1=c("L","C","K","G","T","R"),
                             Pop2=c("L","C","K","G","T","R"),
                             FST_Mean=NA,
                             FST_Weighted=NA))

# Make Pop1 and Pop2 factors for plotting purposes
pop_pairs <- pop_pairs %>%
  mutate(Pop1=factor(Pop1,level=c("L","C","K","G","T","R"),labels=c("L","C","K","G","T","R")),
         Pop2=factor(Pop2,level=c("L","C","K","G","T","R"),labels=c("L","C","K","G","T","R")))

## ROH data
for(POP in c("L","C","K","G","T","R")){
  
  # Get per individual ROH data
  roh_ind_tmp <- read.table(paste0("Analysis/PLINK_ROH_",POP,".hom.indiv"),header=T,)[,c(2,4,5)]
  colnames(roh_ind_tmp) <- c("Sample","N_ROH","L_ROH")
  roh_ind_tmp$F_ROH <- (roh_ind_tmp$L_ROH * 1000) / 825743177
  roh_ind_tmp$Code <- POP
  assign(paste0(POP,"_roh_ind_tmp"),roh_ind_tmp)
  rm(roh_ind_tmp)
  
  # Get all ROH length data
  roh_len_tmp <- read.table(paste0("Analysis/PLINK_ROH_",POP,".hom"),header=T,)[,c(2,4:10)]
  colnames(roh_len_tmp) <- c("Sample","Chromosome_ID","SNP1","SNP2","POS1","POS2","KB","NSNP")
  roh_len_tmp$Code <- POP
  assign(paste0(POP,"_roh_len_tmp"),roh_len_tmp)
  rm(roh_len_tmp)
  
  # Get all ROH coverage data
  roh_cov_tmp <- read.table(paste0("Analysis/PLINK_ROH_",POP,".hom.summary"),header=T,)[,c(1,2,3,5)]
  colnames(roh_cov_tmp) <- c("Chromosome_ID","ID","Position","COV")
  roh_cov_tmp$Code <- POP
  assign(paste0(POP,"_roh_cov_tmp"),roh_cov_tmp)
  rm(roh_cov_tmp)
  
  
}

roh_len_all <- as.data.frame(do.call(rbind,mget(ls(pattern="_roh_len_tmp$")))) %>%
  merge(.,pops) %>%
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
rm(list=ls(pattern="_roh_len_tmp$"))

roh_ind_all <- as.data.frame(do.call(rbind,mget(ls(pattern="_roh_ind_tmp$")))) %>%
  merge(.,pops) %>%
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
rm(list=ls(pattern="_roh_ind_tmp$"))

roh_cov_all <- as.data.frame(do.call(rbind,mget(ls(pattern="_roh_cov_tmp$")))) %>%
  merge(.,pops) %>%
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
rm(list=ls(pattern="_roh_cov_tmp$"))

## Get LD data
for(POP in c("L","C","K","G","T","R")){
  
  ld_tmp <- read.table(paste0("Analysis/",POP,"_LD.geno.ld"),header=T,)
  colnames(ld_tmp) <- c("Chromosome_ID","Position1","Position2","N_Samples","R2")
  ld_tmp$Distance <- abs(ld_tmp$Position2 - ld_tmp$Position1)
  ld_tmp$Code <- POP
  assign(paste0(POP,"_tmp_ld"),ld_tmp)
  rm(ld_tmp)
  
}

ld_all <- as.data.frame(do.call(rbind,mget(ls(pattern="_tmp_ld$")))) %>%
  filter(!is.nan(R2),Chromosome_ID %ni% c(4,6,9)) %>%
  merge(.,pops) %>%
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
rm(list=ls(pattern="_tmp_ld$"))

## Get Ne data
for(POP in c("L","C","K","G","T","R")){
  
  POP_ID<-pops$Population[pops$Code==POP]
  
  tmp <- readLines(paste0("Analysis/",POP_ID,"_currentNe2_OUTPUT.txt"))
  assign(paste0(POP_ID,"_tmp_ne"),
         data.frame(Code=POP,
                    Population=POP_ID,
                    Ne=as.numeric(tmp[53]),
                    Ne_Lower90=as.numeric(tmp[59]),
                    Ne_Upper90=as.numeric(tmp[61]),
                    Full_Siblings=as.numeric(tmp[63])))
  
}

ne_all <- as.data.frame(do.call(rbind,mget(ls(pattern="_tmp_ne$")))) %>%
  merge(.,pops) %>%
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
rm(list=ls(pattern="_tmp_ne$"))

### Polygon data
land <- read_sf("~/Downloads/ne_10m_land/ne_10m_land.shp")
islands <- read_sf("~/Downloads/ne_10m_minor_islands/ne_10m_minor_islands.shp")
d1000 <- read_sf("~/Downloads/ne_10m_bathymetry_J_1000/ne_10m_bathymetry_J_1000.shp")
d200 <- read_sf("~/Downloads/ne_10m_bathymetry_K_200/ne_10m_bathymetry_K_200.shp")
d0 <- read_sf("~/Downloads/ne_10m_bathymetry_L_0/ne_10m_bathymetry_L_0.shp")
base_map <- ggplot() + 
  geom_sf(data=d0,fill="lightblue1") +
  geom_sf(data=d200,fill="lightblue") +
  geom_sf(data=d1000,fill="lightblue3") + 
  geom_sf(data=land,fill="black",colour="black") + 
  geom_sf(data=islands,fill="black",colour="black") +
  coord_sf(xlim=c(-11.1,-4.9),
                  ylim=c(51.4,55.4)) + 
  theme(axis.ticks=element_blank(),
        panel.border=element_rect(colour="darkgrey",fill=NA)) + 
  labs(x="Longitude",y="Latitude") +
  annotation_north_arrow(location = "tl", which_north = "true", 
                         pad_x = unit(0.1, "in"), pad_y = unit(0.1, "in"),
                         style = north_arrow_fancy_orienteering)

# Site details as sf objects
pops_plot <- pops %>%
  select(Code,Population,tmp_Latitude,tmp_Longitude,
         Colour) %>%
  sf::st_as_sf(coords = c("tmp_Longitude", "tmp_Latitude"),
               crs=st_crs(land))
pops_full_plot <- pops_full %>%
  select(Code,Population,tmp_Latitude,tmp_Longitude,
         Colour) %>%
  sf::st_as_sf(coords = c("tmp_Longitude", "tmp_Latitude"),
               crs=st_crs(land))

### PCA visualisation

# Make scree plot
scree_plot <- ggplot(data.frame(PC=1:20,Var=eigenval),
                     aes(x=PC,y=Var/sum(Var) * 100)) + 
  geom_line() +
  geom_point() + 
  theme_bw() + 
  scale_x_continuous(breaks=seq(1,19,2)) + 
  labs(x="PC Axis",y="Variance\nexplained (%)") + 
  theme(axis.ticks=element_blank(),
        panel.grid.minor=element_blank(),
        axis.title.y=element_text(angle = 0,vjust=0.5)) + 
  scale_y_continuous(limits=c(2,15),
                     breaks=seq(3,15,3))

# Make PCA visualisation
loadings <- round(eigenval/sum(eigenval),4) * 100

p12 <- eigenvec %>%
  ggplot(aes(x=PC1,y=PC2,fill=Population)) +
  geom_vline(xintercept=0,linewidth=0.25) + geom_hline(yintercept=0,linewidth=0.25) +
  geom_point(pch=21,size=1.5) +
  theme_bw() +
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank(),
        axis.title=element_text(size=8.5),
        axis.text=element_text(size=7)) + 
  labs(x=paste0("PC1 (",loadings[1]," %)"),
       y=paste0("PC2 (",loadings[2]," %)")) + 
  scale_fill_manual(breaks=pops$Population,
                    values=pops$Colour)

p34 <- eigenvec %>%
  ggplot(aes(x=PC3,y=PC4,fill=Population)) + 
  geom_point(pch=21,size=1.5) +
  geom_vline(xintercept=0,linewidth=0.25) + geom_hline(yintercept=0,linewidth=0.25) +
  geom_point(pch=21,size=1.5) +
  theme_bw() +
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank(),
        axis.title=element_text(size=8.5),
        axis.text=element_text(size=7)) + 
  labs(x=paste0("PC3 (",loadings[3]," %)"),
       y=paste0("PC4 (",loadings[4]," %)")) + 
  scale_fill_manual(breaks=pops$Population,
                    values=pops$Colour)

p56 <- eigenvec %>%
  ggplot(aes(x=PC5,y=PC6,fill=Population)) + 
  geom_point(pch=21,size=1.5) +
  geom_vline(xintercept=0,linewidth=0.25) + geom_hline(yintercept=0,linewidth=0.25) +
  geom_point(pch=21,size=1.5) +
  theme_bw() +
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank(),
        axis.title=element_text(size=8.5),
        axis.text=element_text(size=7)) + 
  labs(x=paste0("PC5 (",loadings[5]," %)"),
       y=paste0("PC6 (",loadings[6]," %)")) + 
  scale_fill_manual(breaks=pops$Population,
                    values=pops$Colour)

p78 <-eigenvec %>%
  ggplot(aes(x=PC7,y=PC8,fill=Population)) + 
  geom_point(pch=21,size=1.5) +
  geom_vline(xintercept=0,linewidth=0.25) + geom_hline(yintercept=0,linewidth=0.25) +
  geom_point(pch=21,size=1.5) +
  theme_bw() +
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank(),
        axis.title=element_text(size=8.5),
        axis.text=element_text(size=7)) + 
  labs(x=paste0("PC5 (",loadings[7]," %)"),
       y=paste0("PC6 (",loadings[8]," %)")) + 
  scale_fill_manual(breaks=pops$Population,
                    values=pops$Colour)

png("Figures/plink_pca.png",res=300,width=9,height=9,units='in')
p12 + p34 + p56 + p78 +
  plot_layout(guides="collect",nrow=2)
dev.off()

# This gives me a few pieces of information
# (1) The main variation is the isolation of Cork Harbour
# (2) The next is between Tralee and the northern sites
# (3) There is subtle structure between some of the northern sites on PCs 3 and 4
# (4) Cork appear the most genetically diverse overall

### LD analysis
# For convenience's sake, let's just complete exclude inversion chromosomes

# Bin all values into distance bins
width_ <- 10000
ld_plot <- ld_all %>%
  bin_cols(col=Distance,
           n_bins=3e6/width_,
           bin_type="width") %>%
  mutate(Midpoint = pick(starts_with("Distance_wi"))[[1]] * width_ - (width_/2)) %>%
  group_by(Midpoint,Population) %>%
  dplyr::summarise(Mean=mean(R2)) %>%
  ggplot(aes(x=Midpoint,y=Mean)) + 
  geom_line(linewidth=0.8,
            aes(colour=Population,group=Population)) + 
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank()) + 
  labs(x="Distance (Mbp)",y=expression(r^2)) + 
  coord_cartesian(ylim=c(0,0.11),xlim=c(0,2e6),expand=F) + 
  scale_x_continuous(breaks=1e6*seq(0,3,0.5),
                     labels=c(0,0.5,1,1.5,2,2.5,3)) + 
  scale_colour_manual(breaks=pops$Population,
                      values=pops$Colour)

png("Figures/ld_plot_all.png",
    res=300,width=5,height=4,units='in')
plot(ld_plot)
dev.off()

### SNMF analysis

# VCF data
vcf <- read.vcfR("Variants/MI_2023_filtered_no_inv_pruned0.1.vcf")

# Convert the vcf object to tidy format
vcf_tidy <- tidy_vcf(vcf)

vcf_geno <- vcf_tidy %>% 
  pivot_wider(names_from = Indiv, values_from = geno_code) %>% 
  select(-Key)

# Write this object to file
write.table(vcf_geno, 
            "Analysis/oyster_geno.geno",
            col.names = FALSE,
            row.names = FALSE,
            sep = "")

# Run SNMF
if(!file.exists("Analysis/oyster_snmf.RData")){
  
  # Run SNMF
  oyster_snmf_1 <- snmf(input.file = "Analysis/oyster_geno.geno",
                        K = 1:10,
                        entropy = TRUE,
                        repetitions = 100,
                        project = "new",
                        alpha = 100,
                        CPU = 4
  )
  
  # Save the results
  save(oyster_snmf_1,file="Analysis/oyster_snmf.RData")
} else {
  
  # Otherwise load the results
  load("Analysis/oyster_snmf.RData")
}

# What does cross-entropy say is the best number of clusters
png("Figures/snmf_cross_entropy.png",res=300,width=6,height=6,units='in')
plot(oyster_snmf_1, cex = 1.2, col = "lightblue", pch = 19)
dev.off()
# Interestingly enough, 7 clusters in this dataset supported

# Plot the ancestry coefficients
# Let's pre-define a set of colours from 1 to 6
colours <- brewer.pal(6, "Set1")

k2_plot <- plot_snmf(snmf_run=oyster_snmf_1,k=2) + theme(legend.position="none")
k3_plot <- plot_snmf(snmf_run=oyster_snmf_1,k=3) + theme(legend.position="none")
k4_plot <- plot_snmf(snmf_run=oyster_snmf_1,k=4) + theme(legend.position="none")
k5_plot <- plot_snmf(snmf_run=oyster_snmf_1,k=5) + theme(legend.position="none")
k6_plot <- plot_snmf(snmf_run=oyster_snmf_1,k=6)

all_plot <- k2_plot + k3_plot + k4_plot +
  k5_plot + k6_plot +
  plot_layout(ncol=1,axes="collect",guides="collect")

png("Figures/snmf_anc_plot.png",res=300,width=7,height=6,units='in')
plot(all_plot)
dev.off()


### FST visualisation
pop_pairs <- pop_pairs %>% 
  mutate(P1_N=plyr::mapvalues(as.numeric(Pop1), from=1:6, to=6:1),
         P2_N=plyr::mapvalues(as.numeric(Pop2), from=1:6, to=6:1))

fst_plot <- pop_pairs %>%
  ggplot() + 
  geom_tile(data=pop_pairs,
            mapping=aes(x=P1_N,y=P2_N,fill=FST_Weighted),
            alpha=0) +
  geom_tile(data=pop_pairs %>% filter(P2_N!=P1_N),
            mapping=aes(x=P1_N,y=P2_N,fill=FST_Weighted),
            colour="black") + 
  theme(axis.text=element_blank(),
        axis.ticks=element_blank(),
        panel.border=element_blank(),
        panel.background=element_blank(),
        panel.grid=element_blank(),
        axis.title.y=element_blank(),
        axis.title.x=element_text(size=8)) +
  labs(x=expression(F[ST])) +
  scale_x_discrete(breaks=6:1,
                   labels=c("Lough Swilly",
                            "Clew Bay",
                            "Kilkieran Bay",
                            "Galway Bay",
                            "Tralee Bay",
                            "Cork Harbour")) +
  scale_y_discrete(breaks=6:1,
                   labels=c("Lough Swilly",
                                "Clew Bay",
                                "Kilkieran Bay",
                                "Galway Bay",
                                "Tralee Bay",
                                "Cork Harbour")) + 
  scale_fill_distiller(palette = "Greys",direction = 1,
                       na.value = "transparent") + 
  guides(fill="none") + 
  geom_label(data=pop_pairs %>% filter(P1_N!=P2_N),
             size=2,
             mapping=aes(x=P1_N,y=P2_N,
                         label=sprintf("%0.3f", round(FST_Weighted, digits = 3))),fill="white") + 
  new_scale_fill() +
  geom_point(data=data.frame(x=1:6,
                            y=1:6,
                            fill=factor(c("1","2","3","4","5","6"))),
            mapping=aes(x,y,
                        fill=fill),
            inherit.aes=F,colour="black",pch=23,size=3) +
  scale_fill_manual(values=rev(pops$Colour)) + 
  coord_cartesian(clip = 'off',
                  xlim=c(1,6),
                  ylim=c(1,6)) +
  guides(fill="none")

png("Figures/all_pop_fst.png",res=300,width=6,height=6,units='in')
plot(fst_plot)
dev.off()

### Heterozygosity analysis

# There are a few things we can do here, but we'll start with unlinked loci in non-inversion regions
vcf <- read.vcfR("Variants/MI_2023_filtered_no_inv_pruned0.1.vcf")
vcf_tidy <- tidy_vcf(vcf)
# Per individual heterozygosity
vcf_tidy_pop <- merge(vcf_tidy,inds,by.x="Indiv",by.y="Sample")
vcf_tidy_pop_ho <- vcf_tidy_pop %>%
  group_by(Indiv,Population) %>%
  filter(geno_code %in% c(0,1,2)) %>%
  dplyr::summarise(SNP_H=sum(geno_code==1)/n()) %>%
  mutate(Loc="Background")

h_plot <- vcf_tidy_pop_ho %>%
  ggplot(aes(y=forcats::fct_rev(Population),x=SNP_H,fill=Population)) + 
  geom_boxplot() + 
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank(),
        axis.title.y=element_blank()) + 
  guides(fill="none") + 
  scale_fill_manual(breaks=pops$Population,
                    values=pops$Colour) + 
  labs(x="Heterozygosity") + 
  scale_y_discrete(labels=c("Cork Harbour",
                            "Tralee Bay",
                            "Galway Bay",
                            "Kilkieran Bay",
                            "Clew Bay",
                            "Lough Swilly"))

png("Figures/unlinked_snp_neutral_heterozyosity.png",res=300,width=6,height=3,units='in')
plot(h_plot)
dev.off()

# In Cork harbour, some individuls are less heterozygous

### Ne

ne_plot <- ne_all %>%
  ggplot(aes(y=forcats::fct_rev(Population),x=Ne)) + 
  geom_errorbar(aes(xmin=Ne_Lower90,xmax=Ne_Upper90),
                width=0,linewidth=0.25) + 
  geom_point(pch=21,aes(fill=Population),size=2,stroke=0.35) + 
  scale_fill_manual(guide="none",
                    breaks=pops$Population,values=pops$Colour) + 
  scale_x_continuous(trans="log10") + 
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        axis.title.y=element_blank(),
        panel.grid=element_blank()) + 
  labs(x=expression(N[e])) + 
  scale_y_discrete(labels=c("Cork Harbour",
                            "Tralee Bay",
                            "Galway Bay",
                            "Kilkieran Bay",
                            "Clew Bay",
                            "Lough Swilly"))

png("Figures/ne_plot.png",res=300,width=3,height=1.5,units='in')
plot(ne_plot)
dev.off()

### Yon tree

treefile <- read.tree('Analysis/noinv_snp_phy.min4.phy.treefile')
tip_data <- data.frame(label=treefile$tip.label) %>%
  mutate(pop=substr(label,1,1))

treeplot <- ggtree(treefile,layout="equal_angle",
                   linewidth=0.4) %<+% tip_data
treeplot <- treeplot + 
  geom_tippoint(size=1,mapping=aes(colour=pop)) + 
  scale_colour_manual(breaks=pops$Code,
                      labels=pops$Population,
                      values=pops$Colour) + 
  guides(colour="none") + 
  theme_void()

png("Figures/snp_tree_noinv.png",res=300,width=6,height=6,units='in')
plot(treeplot)
dev.off()

### ROH!

# Calculate FROH > 1Mbp for all individuals, simple boxplot
froh_plot <- roh_ind_all %>%
  ggplot(aes(y=forcats::fct_rev(Population),x=F_ROH)) + 
  geom_boxplot(outlier.alpha=0) + 
  geom_point(data=roh_ind_all %>% filter(F_ROH > 0),
             mapping=aes(fill=forcats::fct_rev(Population)),
             pch=21,size=2,stroke=0.35,
             position=position_jitter(height=0.2)) + 
  theme_bw() + 
  scale_fill_manual(values=rev(pops$Colour)) + 
  guides(fill="none") + 
  theme(axis.title.y=element_blank(),
        axis.ticks=element_blank(),
        axis.text.y=element_blank(),
        panel.grid=element_blank()) + 
  labs(x = expression(F[paste(ROH, " > 1 Mbp")]))

# Calculate mean number of ROH > 1Mbp for each population
# Calculate mean ROH length per population
# This is a biplot
roh_lengths <- roh_ind_all %>%
  filter(L_ROH>0) %>%
  group_by(Population) %>%
  dplyr::summarise(Mean_L=mean(L_ROH) * 1000)
roh_counts <- roh_ind_all %>%
  group_by(Population) %>%
  dplyr::summarise(Mean_N=sum(N_ROH)/n())

roh_size_plot <- merge(roh_lengths,roh_counts) %>%
  ggplot(aes(Mean_N,Mean_L,fill=Population)) +
  geom_point(pch=21,size=3) + 
  ggrepel::geom_label_repel(aes(label=gsub("_"," ",Population)),
                            fill="white") +
  scale_fill_manual(values=pops$Colour) +
  scale_y_continuous(trans="log10") + 
  scale_x_continuous(trans="log10") +
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank()) + 
  labs(x="Mean ROH count",
       y="Mean ROH length (kbp)") + 
  guides(fill="none")

# Do ROH locations overlap across populations? Manhattan plot
label_df <- genome_labels(genome)
roh_location_plot <- genome_df(roh_cov_all,genome) %>%
  mutate(Population=factor(Population,
                           levels=pops$Population,
                           labels=gsub("_"," ",pops$Population))) %>%
  ggplot(aes(x=Position_Global,y=COV,colour=Chromosome_ID %% 2 == 0)) + 
  geom_point() + 
  facet_wrap(~Population,ncol=1) + 
  scale_x_continuous(breaks=label_df$Midpoint,
                     labels=label_df$Chromosome_ID) + 
  scale_colour_manual(values=c("lightgrey","darkgrey")) + 
  guides(colour="none") + 
  theme_bw() + 
  theme(panel.grid=element_blank()) +
  scale_y_continuous(limits=c(0,7)) + 
  labs(x="Chromosome",y="Per SNP ROH coverage")

# Number of individuals with ROH == 0
froh_0 <- roh_ind_all %>%
  group_by(Population) %>%
  dplyr::summarise(Prop=sum(F_ROH==0)/n()) %>%
  ggplot(aes(y=forcats::fct_rev(Population),x=Prop)) + 
  geom_col(aes(fill=Population),alpha=0.5,colour="black") + 
  theme_bw() + 
  scale_fill_manual(values=pops$Colour) + 
  guides(fill="none") + 
  theme(axis.title.y=element_blank(),
        axis.ticks=element_blank(),
        axis.text.y=element_blank(),
        panel.grid=element_blank()) + 
  labs(x = expression(Prop(F[ROH] == 0)))

png("Figures/roh_location_plot.png",res=300,width=8,height=8,units='in')
plot(roh_location_plot)
dev.off()

png("Figures/roh_size_plot.png",res=300,width=4,height=4,units='in')
plot(roh_size_plot)
dev.off()

png("Figures/froh_plot.png",res=300,width=4,height=4,units='in')
plot(froh_plot)
dev.off()

png("Figures/froh_0_plot.png",res=300,width=4,height=4,units='in')
plot(froh_0)
dev.off()


### Summary plots!

### Supp map of all sites including nexar sites

all_sites_plot <- base_map + 
  guides(fill="none") +
  new_scale_fill() +
  geom_sf(data=pops_full_plot,
          pch=23,size=4,aes(fill=Code %in% c("B","P"))) + 
  ggsflabel::geom_sf_label(data=pops_full_plot %>% filter(Code %ni% c("B","K")),
                           mapping=aes(label=gsub("_"," ",Population),geometry=geometry),
                           nudge_x = 0.16,
                           hjust=0,
                           size=3) +
  ggsflabel::geom_sf_label(data=pops_full_plot %>% filter(Code == "B"),
                           mapping=aes(label=gsub("_"," ",Population),geometry=geometry),
                           nudge_x = 0.056,
                           nudge_y = 0.1,
                           hjust=0, 
                           size=3) +
  ggsflabel::geom_sf_label(data=pops_full_plot %>% filter(Code == "K"),
                           mapping=aes(label=gsub("_"," ",Population),geometry=geometry),
                           nudge_x = 0.15,
                           nudge_y = 0.029,
                           hjust=0, 
                           size=3) +
  scale_fill_manual(values=c("orange","grey"),
                    labels=c("14K","NEXAR only")) + 
  coord_sf(xlim=c(-11.1,-4.9),
           ylim=c(51.4,55.4)) + 
  theme(axis.title=element_blank(),
        axis.text=element_text(size=6.5),
        legend.key=element_rect(fill="white")) + 
  labs(fill="Genotypes\navailable")

png("Figures/all_sites.png",res=300,width=6,height=6,units='in')
plot(all_sites_plot)
dev.off()

 ### Population structure
# Map + fst + pca + tree

map_plot <- base_map + 
  geom_sf(data=pops_plot,
          aes(fill=Population),
          pch=23,size=4) + 
  scale_fill_manual(values=pops$Colour) +
  ggsflabel::geom_sf_label(data=pops_plot %>% filter(Code %ni% c("G","K")),
                           mapping=aes(label=gsub("_"," ",Population),geometry=geometry),
                           nudge_x = 0.23,
                           hjust=0,
                           size=3) +
  ggsflabel::geom_sf_label(data=pops_plot %>% filter(Code == "K"),
                           mapping=aes(label=gsub("_"," ",Population),geometry=geometry),
                           nudge_x = 0.115,
                           nudge_y = 0.16,
                           hjust=0,
                           size=3) +
  ggsflabel::geom_sf_label(data=pops_plot %>% filter(Code == "G"),
                           mapping=aes(label=gsub("_"," ",Population),geometry=geometry),
                           nudge_x = 0.115,
                           nudge_y = -0.16,
                           hjust=0,
                           size=3) +
  coord_sf(xlim=c(-11.1,-4.9),
           ylim=c(51.4,55.4)) + 
  guides(fill="none") + 
  theme(axis.title=element_blank(),
        axis.text=element_text(size=6.5))


layout="
AAABBB
AAABBB
CCDDEE
"

structure_plot <- map_plot + treeplot +
  fst_plot + 
  (p12 + guides(fill="none")) + 
  (p34 + guides(fill="none")) + 
  plot_layout(design=layout)

png("Figures/structure_plot.png",res=300,width=8,height=6,units='in')
plot(structure_plot)
dev.off()

### Diversity
# heterozygosity + Ne + ROH

layout="
AAABBBCCDD
"

diversity_plot <- h_plot + ne_plot + froh_0 +froh_plot +
  plot_layout(design = layout,
              axes="collect")

png("Figures/diversity_plot.png",
    res=300,width=7.5,height=3,units='in')
plot(diversity_plot)
dev.off()

# Ver2, with LD
layout="
ABC
DDD
"

diversity_plot <- h_plot + ne_plot + froh_plot +
  (ld_plot + guides(colour="none")) +
  plot_layout(design = layout,
              axes="collect")

png("Figures/diversity_plot_2.png",
    res=300,width=7.5,height=5,units='in')
plot(diversity_plot)
dev.off()

# LD on its own
ld_plot_ <- ld_plot + scale_colour_manual(values=pops$Colour,
                                          labels=gsub("_", " ",pops$Population))
png("Figures/ld_plot.png",
    res=300,width=5,height=4,units='in')
plot(ld_plot_)
dev.off()



 ### Cork Fst outliers
cork_versus <- read.table("Analysis/FST/C_T.weir.fst",header=T,stringsAsFactors=F)
colnames(cork_versus) <- c("Chromosome_ID","Position","Fst")

labels_df <- genome_labels(genome)
cork_versus_genome <- genome_df(cork_versus,genome) %>%
  mutate(Fst=ifelse(Fst < 0,0,Fst))
cork_versus_genome %>%
  ggplot(aes(x=Position_Global,y=Fst,color=Chromosome_ID %% 2 ==0)) + 
  geom_point(alpha=0.5,size=2) + 
  scale_colour_manual(values=c("grey30","grey80"),
                      guide="none") + 
  geom_point(data=cork_versus_genome %>% filter(Fst > quantile(Fst,0.999,na.rm=T)),
             colour="orange") +
  theme_bw()

# Needs more work...

cork_versus_genome %>% filter(Fst > quantile(Fst,0.999,na.rm=T))


# Big outlier in Swilly versus everything: examine relative H at this locus

# Also examine LD structure on this chromosome
ld_l <- read.table("Analysis/L_LD.geno.ld",header=T,stringsAsFactors=F) %>%
  filter(!is.nan(R.2)) %>%
  mutate(Midpoint=(POS2+POS1)/2)

# Function to make LD plot directly from vcftools R2 output
# Whole chromosome?

ggplot(ld_l %>% filter(CHR==10,POS2>POS1),
       aes(x=POS1,y=POS2,colour=R.2)) + 
  geom_point()

ld_l %>% filter(CHR==10,POS2-POS1 < 1000000,R.2 > 0.1) %>%
  group_by(POS1) %>%
  dplyr::summarise(Dist_Sum=sum(POS2-POS1)) %>%
  ggplot(aes(x=POS1,y=Dist_Sum)) + 
  geom_line() + 
  geom_vline(xintercept=13339147,colour="red")

# Some evidence of elevated LD around the variant with the greatest FST

# Look into it further

### Fst of all loci versus Fst of inversions!

# Get unique pairs
fst_files <- list.files("Analysis/FST/",pattern="weir")

for(i in fst_files){
  
  assign(i,read.table(paste0("Analysis/FST/",i),
                      header=T,stringsAsFactors=F) %>%
                        mutate(Pop1=substring(i,1,1),
                               Pop2=substring(i,3,3)))
  
}

all_fst <- as.data.frame(do.call(rbind,mget(ls(pattern="weir.fst$"))))
rm(list=ls(pattern="weir.fst$"))

# Get inversion Fst
fst_files <- list.files("Analysis/Inversion_FST/",pattern="weir")

for(i in fst_files){
  
  assign(i,read.table(paste0("Analysis/Inversion_FST/",i),
                      header=T,stringsAsFactors=F) %>%
           mutate(Pop1=substring(i,1,1),
                  Pop2=substring(i,3,3)))
  
}

inv_fst <- as.data.frame(do.call(rbind,mget(ls(pattern="weir.fst$"))))
rm(list=ls(pattern="weir.fst$"))

all_fst %>% 
  ggplot(aes(x=WEIR_AND_COCKERHAM_FST)) + 
  geom_histogram(colour=NA,fill="grey78") +
  facet_grid(Pop1~Pop2) + 
#  scale_x_continuous(limits=c(-0.008,0.15),
#                     breaks=seq(0,0.1,0.05),
#                     labels=c(0,0.05,0.1)) +
  theme_bw() + 
#  theme(strip.background = element_blank(),
#        strip.text = element_blank()) + 
  geom_vline(data=inv_fst,
             aes(colour=as.factor(CHROM),xintercept=WEIR_AND_COCKERHAM_FST))

# I don't think this gives us any information that just looking at the allele frequencies doesn't
