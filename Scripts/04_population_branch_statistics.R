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
  library(RColorBrewer)
  library(tidybins)
  library(ggtree)
  library(ggnewscale)
  library(ape)
  library(phytools)
})
theme_set(theme_bw() + 
            theme(axis.ticks=element_blank(),
                  panel.grid=element_blank()))

# Functions

# Not in
`%ni%` <- Negate(`%in%`)

# Genome plots
source("Scripts/genome_plots.R")

# Get T from Fst following Cavalli-Sforza (1960)
get_T <- function(x){return(-log(1-x))}

### Data

## Genome
genome <- read.table("References/GCF_947568905.1_xbOstEdul1.1_genomic.fna.fai")[1:10,1:2]
colnames(genome) <- c("Contig_ID","Length")
genome$Chromosome_ID <- 1:10

## Genes
genes <- read.table("References/genomic.gff",sep="\t") %>%
  filter(V3=="gene")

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

## Get FST data

# Only three populations in this
# Galway Bay (C), Tralee Bay (B), Cork Harbour (A)
ab_fst <- read.table("Analysis/FST/R_T_unpruned.weir.fst",header=T,stringsAsFactors=F) %>% 
  mutate(WEIR_AND_COCKERHAM_FST=ifelse(WEIR_AND_COCKERHAM_FST<0,0,WEIR_AND_COCKERHAM_FST))
ac_fst <- read.table("Analysis/FST/R_G_unpruned.weir.fst",header=T,stringsAsFactors=F)%>% 
  mutate(WEIR_AND_COCKERHAM_FST=ifelse(WEIR_AND_COCKERHAM_FST<0,0,WEIR_AND_COCKERHAM_FST))
bc_fst <- read.table("Analysis/FST/T_G_unpruned.weir.fst",header=T,stringsAsFactors=F)%>% 
  mutate(WEIR_AND_COCKERHAM_FST=ifelse(WEIR_AND_COCKERHAM_FST<0,0,WEIR_AND_COCKERHAM_FST))

## SNP panel IDs
snp_panel_ids <- gsub("\\.","-",colnames(read.csv("Variants/MI_phase2_2024.nexar_gtypes.csv"))[-1])

## SNP locations
snp_locations <- read.table("Data/axiom_oyster02.OE.genome_xbOstEdul1.1_coords.txt",header=T) %>%
  filter(probeset_id %in% snp_panel_ids)
colnames(snp_locations) <- c("Name","Chromosome_ID","Position")

# Remove inversions 
snp_locations <- snp_locations[snp_locations$Name %ni% 
  c(read.table("Analysis/chr9_inv_loci.txt")[,3],
    read.table("Analysis/chr6_inv_loci.txt")[,3],
    read.table("Analysis/chr4_inv_loci.txt")[,3]),]

# Get locations

### Analysis

# Calculate PBE and PBSn1a
all_t <- data.frame(Chromosome_ID=ab_fst$CHROM,
                    Position=ab_fst$POS,
                    FST_AB=ab_fst$WEIR_AND_COCKERHAM_FST,
                    FST_AC=ac_fst$WEIR_AND_COCKERHAM_FST,
                    FST_BC=bc_fst$WEIR_AND_COCKERHAM_FST) %>%
  mutate(T_AB=get_T(FST_AB),
         T_AC=get_T(FST_AC),
         T_BC=get_T(FST_BC),
         PBS_A=(T_AB+T_AC-T_BC)/2,
         PBS_B=(T_AB+T_BC-T_AC)/2,
         PBS_C=(T_AC+T_BC-T_AB)/2,
         PBSn1a=PBS_A/(1+PBS_A+PBS_B+PBS_C),
         PBEa=PBS_A-((T_BC*median(PBS_A,na.rm=T))/(median(T_BC,na.rm=T))))

# Genome df
all_t_genome <- genome_df(all_t,genome)
all_t_labels <- genome_labels(genome)

# What distance do we want to use here?
all_t %>% group_by(Chromosome_ID) %>%
  mutate(Diff=abs(lead(Position)-Position)) %>%
  ungroup %>%
  filter(!is.na(Diff)) %>%
  dplyr::summarise(Median_Dist=median(Diff))

# Biggest outliers, overlapping between statistics
best_hits <- all_t_genome %>% filter(PBSn1a > quantile(PBSn1a,0.99,na.rm=T) & 
                                       PBEa > quantile(PBEa,0.99,na.rm=T)) %>%
  mutate(Lower=Position-20000,Upper=Position+20000) %>%
  merge(genome)

# Get genes
best_hits_genes <- genes %>% filter(V1==0)
for(i in 1:nrow(best_hits)){
  
  best_hits_genes <- rbind(best_hits_genes,
                           genes %>% 
                             filter(V1==best_hits$Contig_ID[i],
                                    V4 < best_hits$Upper[i],
                                    V5 > best_hits$Lower[i],
                                    grepl("protein_coding",V9)))
  
}

writeLines(sub(".*GeneID:([0-9]+).*", "\\1", unique(best_hits_genes$V9)),
           "Analysis/top_pbs_hits_IDs.txt")

# Are the metrics correlated?
cor(all_t_genome$PBSn1a,all_t_genome$PBEa,use="pairwise.complete.obs",method="kendall")
cor.test(all_t_genome$PBSn1a,all_t_genome$PBEa,use="pairwise.complete.obs",method="kendall")

# Get location of top hit to annotate with arrow
top_hit_location <- all_t_genome %>%
  filter(PBEa==max(PBEa,na.rm=T)) %>% 
  select(Position_Global,PBEa,PBSn1a,Contig_ID,Chromosome_ID,Position)

# Need to add in enriched areas from ShinyGO
pbs_plot <- ggplot(all_t_genome,
       aes(x=Position_Global,y=PBSn1a,
           colour=(Chromosome_ID %% 2) == 0)) + 
  geom_point() + 
  scale_colour_manual(values=c("grey40","grey75")) + 
  scale_x_continuous(breaks=all_t_labels$Midpoint,
                     labels=all_t_labels$Chromosome_ID) + 
  theme(legend.position="none") +
  geom_point(data=best_hits,
             mapping=aes(x=Position_Global),
             colour="firebrick3",size=2.5) + 
  scale_y_continuous(limits=c(-0.05,0.33),
                     breaks=seq(-0.05,0.3,0.05)) + 
  geom_point(data=top_hit_location,
             mapping=aes(x=Position_Global,y=PBSn1a),
             colour="darkorchid",size=3.5) + 
  labs(x="Chromosome number\n(xbOstEdul1.1)",y=expression(PBSn1["Cork Harbour"]))

pbe_plot <- ggplot(all_t_genome,
                   aes(x=Position_Global,y=PBEa,
                       colour=(Chromosome_ID %% 2) == 0)) + 
  geom_point() + 
  scale_colour_manual(values=c("grey40","grey75")) + 
  scale_x_continuous(breaks=all_t_labels$Midpoint,
                     labels=all_t_labels$Chromosome_ID) + 
  theme(legend.position="none") +
  geom_point(data=best_hits,
             mapping=aes(x=Position_Global),
             colour="firebrick3",size=2.5) + 
  scale_y_continuous(limits=c(-1,0.4),
                     breaks=seq(-1,0.4,0.2)) + 
  geom_point(data=top_hit_location,
             mapping=aes(x=Position_Global,y=PBEa),
             colour="darkorchid",size=3.5) + 
  labs(x="Chromosome number\n(xbOstEdul1.1)",y=expression(PBE["Cork Harbour"]))

png("Figures/pbs_overlap.png",res=300,width=8,height=6,units='in')
pbs_plot + 
  pbe_plot + 
  plot_layout(ncol=1,axes="collect")
dev.off()

# Who is near this top hit?
best_hits_genes %>%
  filter(V1==top_hit_location$Contig_ID) %>%
  mutate(Upstream_Dist=abs(V5-top_hit_location$Position),
         Downstream_Dist=abs(V4-top_hit_location$Position)) %>%
  filter(Upstream_Dist == min(Upstream_Dist) | 
           Downstream_Dist == min(Downstream_Dist))

# Are any of these hits near the SNP panel markers?

snp_locations_genome <- genome_df(snp_locations,genome)

(pbs_plot + 
    geom_vline(data=snp_locations_genome,
               aes(xintercept=Position_Global)))
(pbe_plot + 
    geom_vline(data=snp_locations_genome,
               aes(xintercept=Position_Global)))

# Hard to tell...
# Find nearest PBS hit SNP for each

vec <- c()
for(i in 1:nrow(snp_locations_genome)){
  
  dists <- abs(best_hits$Position_Global-snp_locations_genome$Position_Global[i])
  vec[i] <- dists[which.min(dists)]
  
}

snp_locations_genome$Nearest_PBS_Hit <- vec
ggplot(snp_locations_genome,
       aes(x=Nearest_PBS_Hit)) + 
  geom_histogram(colour="black",fill="lightgrey") + 
  scale_x_continuous(trans="log10")

# Mostly not much overlap

