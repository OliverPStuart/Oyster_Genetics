# Script to analyse oyster inversion heterozygosity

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
  library(scatterpie)
  library(PieGlyph)
  library(hierfstat)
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
    dplyr::select(-gt_GT_alleles) %>% 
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
    dplyr::select(-gt_GT, -gt1, -gt2) %>%
    merge(.,snp_IDs)
  return(vcf_tidy)
  
}

# Function to calculate from a vcf, mean_h in overlapping SNP windows
windowed_h <-  function(vcf,window_size=10,window_step=5,minimum=10){
  
  # Subfunction to calculate H from a vector of 0/0, 0/1 and 1/1 and NA
  h_calc <- function(x){
    x <- x[!is.na(x)]
    return(sum(x=="0/1")/length(x))
  }
  
  # Get unique chromosome IDs
  chroms_ <- unique(vcf@fix[,1])
  
  # Loop over chromosomes
  for(i in chroms_){
    
    #print(i)
    
    # Extract genotypes
    gt_ <- vcf@gt[vcf@fix[,1] == i,-1]
    
    # Get metadata for positions
    fix_ <- as.data.frame(vcf@fix)
    fix_ <- fix_[fix_$CHROM == i,]
    fix_$POS <- as.numeric(fix_$POS)
    
    # Use length of index vector to create windows
    for(j in seq(1,nrow(fix_),window_step)){
      
      #print(j)
      
      # Initialise vectors
      if(j == 1){
        start_pos_vec <- c()
        end_pos_vec <- c()
        midpoint_vec <- c()
        mean_h_vec <- c()
      }
      
      # Get actual positions indicated by indices
      start_pos=fix_$POS[j]
      end_pos=fix_$POS[j+(window_size-1)]
      
      # Have we gone beyond the bounds?
      if(end_pos < start_pos | is.na(end_pos)){
        end_pos=max(fix_$POS[fix_$CHROM==i])
      }
      
      # Get range of indices over which to extract GTs and calculate mean H
      range_ <- which(fix_$POS==start_pos):which(fix_$POS==end_pos)
      
      # Check how many SNPs we're including, if it's less than 5 we just forget about this window
      if(length(range_) < minimum){
        next
      }
      
      # Here, there may be only one individual, in which case gt_ is a vector
      if(is.vector(gt_)){
        mean_h <- sum(gt_[range_] == "0/1",na.rm=T) / sum(!is.na(gt_[range_]))
      } else {
        # Otherwise it is a matrix and we treat it as such
        mean_h <- mean(apply(gt_[range_,],MARGIN=1,FUN=h_calc))
      }
      
      start_pos_vec <- c(start_pos_vec,start_pos)
      end_pos_vec <- c(end_pos_vec,end_pos)
      midpoint_vec <- c(midpoint_vec,mean(c(start_pos,end_pos)))
      mean_h_vec <- c(mean_h_vec,mean_h)
      
    }
    
    final_ <- data.frame(Start_Pos=start_pos_vec,
                         End_Pos=end_pos_vec,
                         Midpoint=midpoint_vec,
                         Mean_H=mean_h_vec,
                         Chrom=i)
    
    assign(paste0("tmp_chr",i),
           final_)
    
  }
  
  return(as.data.frame(do.call(rbind,mget(ls(pattern="^tmp_chr")))))
  
}

### Data

# Population information
pops <- read.table("Data/site_details.txt",header=T,stringsAsFactors=F,
                   comment.char="^") %>%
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

inds_nexar <- read.table("Data/pop_assignment_nexar.txt",header=T,stringsAsFactors=F)
inds_nexar <- inds_nexar %>% mutate(Population=factor(Population,
                                          levels=c("Clew_Bay",
                                                   "Beirtheach_Bui_Bay",
                                                   "Galway_Bay",
                                                   "Tralee_Bay",
                                                   "Portmagee"),
                                          labels=c("Clew_Bay",
                                                   "Beirtheach_Bui_Bay",
                                                   "Galway_Bay",
                                                   "Tralee_Bay",
                                                   "Portmagee")))

# Get inversion genotypes
all_inv_genos <- rbind(
  read.table("Analysis/chr4_inv_genotypes.txt",header=T,stringsAsFactors = F),
  read.table("Analysis/chr6_inv_genotypes.txt",header=T,stringsAsFactors = F),
  read.table("Analysis/chr9_inv_genotypes.txt",header=T,stringsAsFactors = F)
)

# Get Chr6 nested inversion genotypes
chr6_inv <- read.table("Analysis/inv6_subinversion_genotypes.txt",
                       header=T,stringsAsFactors=F)

# Get NEXAR genotypes
nexar_9 <- read.table("Analysis/chr9_inv_genotypes_NEXAR.txt",
                      header=T,stringsAsFactors = F)

# Get SNPs
vcf <- read.vcfR("Variants/MI_2023_all_data_RECODED_SORTED_miss0.03.vcf")
vcf <- vcf[vcf@fix[,1] != 99] # Remove unplaced SNPs

# Get SNP locations
inv_snp_ids <- rbind(
read.table("Analysis/non_inv_loci.txt") %>% mutate(Locus="Background"),
read.table("Analysis/chr4_inv_loci.txt") %>% mutate(Locus="Chr4_Inversion"),
read.table("Analysis/chr6_inv_loci.txt") %>% mutate(Locus="Chr6_Inversion"),
read.table("Analysis/chr9_inv_loci.txt") %>% mutate(Locus="Chr9_Inversion")
)

# Genome info
genome <- read.table("References/GCF_947568905.1_xbOstEdul1.1_genomic.fna.fai")[1:10,1:2]
colnames(genome) <- c("Contig_Name","Length")
genome <- genome %>%
  mutate(Chromosome_ID=1:n(),
         Length=as.numeric(Length))

### Map data
# Get ROI and NI county border shapefiles and combine
ROI_counties <- st_read("/Users/ollie/Documents/UCC_Sync/Projects/2024_Hybrid_SNP_Monitoring/Shapefiles/ROI_Counties/Census2011_Admin_Counties_generalised20m.shp", quiet = TRUE)
NI_counties <-  st_read("/Users/ollie/Documents/UCC_Sync/Projects/2024_Hybrid_SNP_Monitoring/Shapefiles/NI_Counties/OSNI_Open_Data_-_50K_Boundaries_-_NI_Counties.shp", quiet = TRUE)

# Now read in Shannon-aware shapefile and crop both by it
shannon_roi <- st_read("/Users/ollie/Documents/UCC_Sync/Projects/2024_Hybrid_SNP_Monitoring/Shapefiles/Isles/Ir_UK.shp")
shannon_roi <- sf::st_transform(shannon_roi,
                                crs=st_crs(ROI_counties))
Ireland <- st_intersection(ROI_counties, shannon_roi)
N_Ireland <- st_intersection(NI_counties, shannon_roi)

# Merge into single shapefile, no borders
All_Ireland <- st_union(Ireland,N_Ireland)

base_map <- ggplot(All_Ireland) + 
  geom_sf(colour="black",fill="black") + 
  theme_void()

# Site details as sf objects
pops_plot <- pops %>%
  dplyr::select(Code,Population,tmp_Easting,tmp_Northing,
         Colour) %>%
  sf::st_as_sf(coords = c("tmp_Easting", "tmp_Northing"),
               crs=st_crs(All_Ireland))

### Now we analyse excess heterozygosity of the inversions themselves!
for(chr in paste0("Chr",c(4,6,9))){
  for(pop in pops$Population){
    
    if(chr!="Chr9" & pop %in% c("Beirtheach_Bui_Bay","Portmagee")){
      next
    }
    
    print(paste0(pop,": ",chr))
    
    # Get population specific genotype frequencies
    obs <- rbind(merge(all_inv_genos,inds),
                 merge(nexar_9,inds_nexar)) %>%
      filter(Population==pop,Inversion==chr) %>%
      count(Genotype) %>% 
      pull(n)
    
    # Get inversion allele frequencies
    f0 <- (2*obs[1] + obs[2])/ (2*sum(obs))
    f1 <- 1 - f0
    
    # Calculate exp
    exp <- c((f0^2)*sum(obs),
             (2*f0*f1)*sum(obs),
             (f1^2)*sum(obs))
    
    # Test manually
    chisq_ <- ((obs[1] - exp[1])^2)/exp[1] +
      ((obs[2] - exp[2])^2)/exp[2] +
      ((obs[3] - exp[3])^2)/exp[3]
    
    # Calculate excess
    excess <- obs[2]-exp[2]
    
    # Print result
    print(paste0("CHISQ = ",chisq_,", P = ",
                 round(pchisq(chisq_, 1, lower.tail = FALSE),3),
                 ", residual of H excess = ",
                 round(excess,3),
                 ", ",
                 round(100 * (excess/sum(obs)),3),
                 " %"))
    
  }
}

# No evidence for heterokaryotype excess
# Make a plot showing this
inv_h_excess <- rbind(merge(all_inv_genos,inds),
                        merge(nexar_9,inds_nexar)) %>%
    group_by(Population,Inversion) %>%
    dplyr::summarise(N1=sum(Genotype==1),
                     N0=sum(Genotype==0),
                     N2=sum(Genotype==2),
                     F0=(2*N0 + N1) / (2*n()),
                     F2=(2*N2 + N1) / (2*n()),
                     Obs_H=N1/(N0+N1+N2),
                     Exp_H=2*F0*F2) %>%
    dplyr::select(Population,Inversion,Obs_H,Exp_H) %>%
    tidyr::pivot_longer(cols=ends_with("_H"),names_to="Value",values_to="Heterozygosity") %>%
    mutate(Significant=case_when(
      (Population %in% c("Galway_Bay","Clew_Bay") & Inversion == "Chr9") | 
        (Population == "Cork_Harbour" & Inversion == "Chr6") ~ T,
      .default=F
    ),
    Population=factor(Population,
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
    ggplot(aes(x=Population,y=Heterozygosity,fill=Value)) + 
    geom_line(aes(group=Population)) +
    geom_point(size=2,aes(shape=Significant)) + 
    facet_wrap(~Inversion,nrow=3,scales="free_y") + 
    scale_fill_manual(values=c("cornflowerblue","lavender"),
                      labels=c("Expected","Observed")) +
    scale_shape_manual(values=c(21,24),
                      labels=c("Not significant","Significant")) +
    theme_bw() + 
    theme(panel.grid.minor=element_blank(),
          axis.text.x=element_text(angle=45,hjust=1),
          axis.title.x=element_blank(),
          legend.title = element_blank()) + 
    scale_x_discrete(labels=gsub("_"," ",pops$Population)) + 
    guides(shape=guide_legend(override.aes=list(fill="grey")),
           fill=guide_legend(override.aes=list(shape=21)))

png("Figures/inv_h_excess.png",res=300,width=4,height=7,units='in')
plot(inv_h_excess)
dev.off()

# Do this for everyone at once!
for(chr in paste0("Chr",c(4,6,9))){
    
  print(chr)
  
  # Get population specific genotype frequencies
  obs <- rbind(merge(all_inv_genos,inds),
               merge(nexar_9,inds_nexar)) %>%
    filter(Inversion==chr) %>%
    count(Genotype) %>% 
    pull(n)
  
  # Get inversion allele frequencies
  f0 <- (2*obs[1] + obs[2])/ (2*sum(obs))
  f1 <- 1 - f0
  
  # Calculate exp
  exp <- c((f0^2)*sum(obs),
           (2*f0*f1)*sum(obs),
           (f1^2)*sum(obs))
  
  # Test manually
  chisq_ <- ((obs[1] - exp[1])^2)/exp[1] +
    ((obs[2] - exp[2])^2)/exp[2] +
    ((obs[3] - exp[3])^2)/exp[3]
  
  # Calculate excess
  excess <- obs[2]-exp[2]
  
  # Print result
  print(paste0("CHISQ = ",chisq_,", P = ",
               round(pchisq(chisq_, 1, lower.tail = FALSE),4),
               ", residual of H excess = ",
               round(excess,3),
               ", ",
               round(100 * (excess/sum(obs)),3),
               " %"))
  
  }

inv_h_excess_all <- all_inv_genos %>%
  merge(.,inds) %>%
  group_by(Inversion) %>%
  dplyr::summarise(N1=sum(Genotype==1),
                   N0=sum(Genotype==0),
                   N2=sum(Genotype==2),
                   F0=(2*N0 + N1) / (2*n()),
                   F2=(2*N2 + N1) / (2*n()),
                   Obs_H=N1/(N0+N1+N2),
                   Exp_H=2*F0*F2) %>%
  dplyr::select(Inversion,Obs_H,Exp_H) %>%
  tidyr::pivot_longer(cols=ends_with("_H"),names_to="Value",values_to="Heterozygosity") %>%
  mutate(Significant=case_when(
    (Inversion == "Chr6") ~ T,
    .default=F
  )) %>%
  ggplot(aes(x=Inversion,y=Heterozygosity,fill=Value)) + 
  geom_line(aes(group=Inversion)) +
  geom_point(size=2,aes(shape=Significant)) + 
  scale_fill_manual(values=c("cornflowerblue","lavender"),
                    labels=c("Expected","Observed")) +
  scale_shape_manual(values=c(21,24),
                     labels=c("Not significant","Significant")) +
  theme_bw() + 
  theme(panel.grid.minor=element_blank(),
        axis.text.x=element_text(angle=45,hjust=1),
        axis.title.x=element_blank(),
        legend.title = element_blank()) + 
  scale_x_discrete(labels=c("Chr4","Chr6","Chr9")) + 
  guides(shape=guide_legend(override.aes=list(fill="grey")),
         fill=guide_legend(override.aes=list(shape=21))) + 
  labs(title="All Ireland")


layout<-"
A#
AB
AB
AB
A#
"

final_inv_h_excess_plot <- inv_h_excess + inv_h_excess_all +
  plot_layout(design=layout,guides = "collect",axes="collect",
              widths=c(3,1))

png("Figures/inv_h_excess_all.png",res=300,width=7,height=7,units='in')
plot(final_inv_h_excess_plot)
dev.off()

# Let's do the same for the two beta allele of inversion 6
obs <- chr6_inv %>%
  count(Genotype) %>% pull(n)
# Order goes aa, ab1, ab2, b1b1, b1b2, b2b2

a_f <- (2*obs[1] + obs[2] + obs[3]) / (2*sum(obs))
b1_f <- (2*obs[4] + obs[2] + obs[5]) / (2*sum(obs))
b2_f <- (2*obs[6] + obs[3] + obs[5]) / (2*sum(obs))

# Get exp
exp <- c(a_f*a_f * sum(obs),
         2*a_f*b1_f * sum(obs),
         2*a_f*b2_f * sum(obs),
         b1_f*b1_f * sum(obs),
         2*b1_f*b2_f * sum(obs),
         b2_f*b2_f * sum(obs))

# Compute chi squared
chisq_ <- ((obs[1] - exp[1])^2)/exp[1] +
  ((obs[2] - exp[2])^2)/exp[2] +
  ((obs[3] - exp[3])^2)/exp[3] +
  ((obs[4] - exp[4])^2)/exp[4] +
  ((obs[5] - exp[5])^2)/exp[5] +
  ((obs[6] - exp[6])^2)/exp[6]
  

# Calculate excess
excess <- (obs-exp)[c(2,3,5)]

# Print result
print(paste0("CHISQ = ",chisq_, ", P = ",
             round(pchisq(chisq_, 2, lower.tail = FALSE),3)))
print(paste0("Residual H excess = ",
             paste0(round(excess,3),collapse = ", ")))
print(paste0("As percentage = ",
             paste0(round(100 * (excess/sum(obs)),3),collapse = ", "),
      " %"))

# Now do it for all populations
for(pop in unique(pops$Code)[-c(3,7)]){
  
  print(paste0("Pop ",pop))
  
  # Let's do the same for the two beta allele of inversion 6
  obs <- chr6_inv %>%
    filter(grepl(paste0("^", "\\Q", pop, "\\E"), Sample, perl = TRUE)) %>%
    count(Genotype) %>% pull(n)
  # Order goes aa, ab1, ab2, b1b1, b1b2, b2b2
  
  a_f <- (2*obs[1] + obs[2] + obs[3]) / (2*sum(obs))
  b1_f <- (2*obs[4] + obs[2] + obs[5]) / (2*sum(obs))
  b2_f <- (2*obs[6] + obs[3] + obs[5]) / (2*sum(obs))
  
  # Get exp
  exp <- c(a_f*a_f * sum(obs),
           2*a_f*b1_f * sum(obs),
           2*a_f*b2_f * sum(obs),
           b1_f*b1_f * sum(obs),
           2*b1_f*b2_f * sum(obs),
           b2_f*b2_f * sum(obs))
  
  # Compute chi squared
  chisq_ <- ((obs[1] - exp[1])^2)/exp[1] +
    ((obs[2] - exp[2])^2)/exp[2] +
    ((obs[3] - exp[3])^2)/exp[3] +
    ((obs[4] - exp[4])^2)/exp[4] +
    ((obs[5] - exp[5])^2)/exp[5] +
    ((obs[6] - exp[6])^2)/exp[6]
  
  
  # Calculate excess
  excess <- (obs-exp)[c(2,3,5)]
  
  # Print result
  print(paste0("CHISQ = ",chisq_,", P = ",
               round(pchisq(chisq_, 2, lower.tail = FALSE),3)))
  print(paste0("Residual H excess = ",
               paste0(round(excess,3),collapse = ", ")))
  print(paste0("As percentage = ",
               paste0(round(100 * (excess/sum(obs)),3),collapse = ", "),
               " %"))
  
}

### Maybe a figure of chr6 inversion frequencies? 
# Facet by population, genotype on x axis
# Then have a separate figure on the right for all populations pooled

### Make maps of all inversion frequencies

## Chr 4
chr4_plot <- all_inv_genos %>% filter(Inversion=="Chr4") %>%
  merge(.,inds) %>%
  group_by(Population) %>%
  dplyr::summarise(Beta=sum(Genotype)/(2*n()),
                   Alpha=1-Beta) %>% merge(pops)

chr4_plot <- base_map + 
  geom_pie_glyph(data=chr4_plot,
                 slices = c('Alpha','Beta'),
                 mapping=aes(x=tmp_Easting,y=tmp_Northing),
                 radius = 0.3,colour="black") +
  scale_fill_manual(values = c("gold","firebrick3"),
                    labels=c(expression(alpha),expression(beta))) + 
  theme(legend.title=element_blank(),
        plot.title = element_text(hjust=0.5,size=10),
        plot.subtitle = element_text(hjust=0.5,size=8)) +
  labs(title="Chromosome 4",subtitle="NC_079167.1")

## Chr 6, with nested inversion
chr6_plot <- chr6_inv %>%
  merge(.,inds) %>%
  group_by(Population) %>%
  dplyr::summarise(Alleles=2*n(),
                   Alpha=((2*sum(Genotype=="Alpha_Alpha"))+sum(Genotype=="Alpha_Beta1")+sum(Genotype=="Alpha_Beta2"))/Alleles,
                   Beta1=((2*sum(Genotype=="Beta1_Beta1"))+sum(Genotype=="Alpha_Beta1")+sum(Genotype=="Beta1_Beta2"))/Alleles,
                   Beta2=((2*sum(Genotype=="Beta2_Beta2"))+sum(Genotype=="Alpha_Beta2")+sum(Genotype=="Beta1_Beta2"))/Alleles) %>%
  merge(pops)

chr6_plot_nest <- base_map + 
  geom_pie_glyph(data=chr6_plot,
                 slices = c('Alpha','Beta1','Beta2'),
                 mapping=aes(x=tmp_Easting,y=tmp_Northing),
                 radius = 0.3,colour="black") +
  scale_fill_manual(values = c("gold","red","firebrick4"),
                    labels=c(expression(alpha),expression(beta[1]),expression(beta[2]))) + 
  theme(legend.title=element_blank(),
        plot.title = element_text(hjust=0.5,size=10),
        plot.subtitle = element_text(hjust=0.5,size=8)) +
  labs(title="Chromosome 6",subtitle="NC_079169.1")

## Chr 6, without nested inversion
chr6_plot <- all_inv_genos %>% filter(Inversion=="Chr6") %>%
  merge(.,inds) %>%
  group_by(Population) %>%
  dplyr::summarise(Beta=sum(Genotype)/(2*n()),
                   Alpha=1-Beta) %>% merge(pops)

chr6_plot <- base_map + 
  geom_pie_glyph(data=chr6_plot,
                 slices = c('Alpha','Beta'),
                 mapping=aes(x=tmp_Easting,y=tmp_Northing),
                 radius = 0.3,colour="black") +
  scale_fill_manual(values = c("gold","firebrick3"),
                    labels=c(expression(alpha),expression(beta))) + 
  theme(legend.title=element_blank(),
        plot.title = element_text(hjust=0.5,size=10),
        plot.subtitle = element_text(hjust=0.5,size=8)) +
  labs(title="Chromosome 6",subtitle="NC_079169.1")

## Chr 9
chr9_plot <- rbind(merge(all_inv_genos,inds),
                   merge(nexar_9,inds_nexar)) %>% 
  filter(Inversion=="Chr9") %>%
  group_by(Population) %>%
  dplyr::summarise(Beta=sum(Genotype)/(2*n()),
                   Alpha=1-Beta) %>% merge(pops)

chr9_plot <- base_map + 
  geom_pie_glyph(data=chr9_plot,
                 slices = c('Alpha','Beta'),
                 mapping=aes(x=tmp_Easting,y=tmp_Northing),
                 radius = 0.3,colour="black") +
  scale_fill_manual(values = c("gold","firebrick3"),
                    labels=c(expression(alpha),expression(beta))) + 
  theme(legend.title=element_blank(),
        plot.title = element_text(hjust=0.5,size=10),
        plot.subtitle = element_text(hjust=0.5,size=8)) +
  labs(title="Chromosome 9",subtitle="NC_079172.1")

all_maps <- chr4_plot + chr6_plot_nest + chr9_plot + 
  plot_layout(ncol=1)

png("Figures/all_inv_maps.png",res=300,width=3,height=9,units='in')
plot(all_maps)
dev.off()

# Plot without nested inversion

all_maps <- chr4_plot + chr6_plot + chr9_plot + 
  plot_layout(nrow=1,guides="collect")

png("Figures/all_inv_maps_nonest.png",res=300,width=9,height=3,units='in')
plot(all_maps)
dev.off()


### Analyse windowed H for all populations and combined

# Now loop over populations and make a plot of heterozygosity across the inversion chromosomes

# Loop over inversions
for(chr in c(4,9)){
    
    # Loop over genotypes
    for(geno in c("Alpha_Alpha","Alpha_Beta","Beta_Beta")){
      
      assign(paste0("inv",geno),
             merge(all_inv_genos,inds) %>%
               filter(Inversion==paste0("Chr",chr),
                      Allele_Identity==geno,
                      Sample %in% colnames(vcf@gt)) %>% 
               pull(Sample))
    }
    
    # Subset vcf to just chromosome 9
    vcf_sub <- vcf[which(vcf@fix[,1]==chr)]
    
    # Make three separate data.frames for each inversion genotype
    tmp_dat <- rbind(
      windowed_h(vcf_sub[samples = invAlpha_Alpha],20,10,5) %>% mutate(Inv_Geno="Alpha_Alpha"),
      windowed_h(vcf_sub[samples = invAlpha_Beta],20,10,5) %>% mutate(Inv_Geno="Alpha_Beta"),
      windowed_h(vcf_sub[samples = invBeta_Beta],20,10,5) %>% mutate(Inv_Geno="Beta_Beta")
    ) %>%
      mutate(Inv_Geno=factor(Inv_Geno,
                             levels=c("Alpha_Alpha","Alpha_Beta","Beta_Beta"),
                             labels=c("Alpha_Alpha","Alpha_Beta","Beta_Beta")),
             Chr=paste0("Chr",chr))
    
    assign(paste0("mean_h_",chr),
           tmp_dat)
    
  }
  
rm(invAlpha_Alpha,invAlpha_Beta,invBeta_Beta,tmp_dat)


# Do this for chr6, more complicated
# Loop over genotypes
for(geno in c("Alpha_Alpha","Alpha_Beta1","Alpha_Beta2","Beta1_Beta1","Beta2_Beta2","Beta1_Beta2")){
  
  assign(paste0("inv",geno),
         merge(chr6_inv,inds) %>%
           filter(Genotype==geno,
                  Sample %in% colnames(vcf@gt)) %>% 
           pull(Sample))
}

# Subset vcf to just chromosome 9
vcf_sub <- vcf[which(vcf@fix[,1]==6)]

# Make three separate data.frames for each inversion genotype
mean_h_6 <- rbind(
  windowed_h(vcf_sub[samples = invAlpha_Alpha],20,10,5) %>% mutate(Inv_Geno="Alpha_Alpha"),
  windowed_h(vcf_sub[samples = invAlpha_Beta1],20,10,5) %>% mutate(Inv_Geno="Alpha_Beta1"),
  windowed_h(vcf_sub[samples = invAlpha_Beta2],20,10,5) %>% mutate(Inv_Geno="Alpha_Beta2"),
  windowed_h(vcf_sub[samples = invBeta1_Beta1],20,10,5) %>% mutate(Inv_Geno="Beta1_Beta1"),
  windowed_h(vcf_sub[samples = invBeta1_Beta2],20,10,5) %>% mutate(Inv_Geno="Beta1_Beta2"),
  windowed_h(vcf_sub[samples = invBeta2_Beta2],20,10,5) %>% mutate(Inv_Geno="Beta2_Beta2")
) %>%
  mutate(Inv_Geno=factor(Inv_Geno,
                         levels=c("Alpha_Alpha","Alpha_Beta1","Alpha_Beta2","Beta1_Beta1","Beta1_Beta2","Beta2_Beta2"),
                         labels=c("Alpha_Alpha","Alpha_Beta1","Alpha_Beta2","Beta1_Beta1","Beta1_Beta2","Beta2_Beta2")))

rm(invAlpha_Alpha,invAlpha_Beta1,invAlpha_Beta2,invBeta1_Beta1,invBeta1_Beta2,invBeta2_Beta2)

# Now plot each of these individually, shading regions as you go

# Positions of boundary SNPs for each inversion are
# Chromosome 4: 18527911 (end of inversion)
# Chromosome 6: 85810659 (beginning of inversion)
# Chromosome 9: 40951382 (end of inversion)

chr4_h_plot <- mean_h_4 %>%
  ggplot(aes(x=Midpoint/1e6,y=Mean_H,colour=Inv_Geno)) + 
  geom_rect(ymin=-Inf,ymax=Inf,xmin=0,xmax=18527911/1e6,
            fill="grey95",colour=NA,alpha=0.5) + 
  geom_line(linewidth = 1.5) + 
  scale_colour_manual(values=c("gold","darkorange","firebrick2"),
                      breaks=c("Alpha_Alpha","Alpha_Beta","Beta_Beta"),
                      labels=c(expression(alpha * alpha),
                               expression(alpha * beta),
                               expression(beta * beta))) +
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank(),
        legend.title=element_blank()) + 
  labs(x="SNP window midpoint (Mbp)",
       colour="Inversion\ngenotype",
       y="Mean SNP H") + 
  coord_cartesian(xlim=c(min(mean_h_9$Midpoint/1e6),max(mean_h_9$Midpoint/1e6)),
                  ylim=c(0,0.75),
                  expand=F) + 
  annotate("text",x=I(0.71),y=I(0.835),label="Chromosome 4\nNC_079167.1")

chr6_h_plot <- mean_h_6 %>%
  ggplot(aes(x=Midpoint/1e6,y=Mean_H,colour=Inv_Geno)) + 
  geom_rect(ymin=-Inf,ymax=Inf,xmin=85810659/1e6,xmax=max(mean_h_6$Midpoint/1e6),
            fill="grey95",colour=NA,alpha=0.25) + 
  geom_rect(ymin=-Inf,ymax=Inf,xmin=92265238/1e6,xmax=max(mean_h_6$Midpoint/1e6),
            fill="grey90",colour=NA,alpha=0.5) +
  geom_line(linewidth = 1.5) + 
  theme_bw() +
  scale_colour_manual(values=c("gold","orange","darkorange3",
                               "red","firebrick3","firebrick4"),
                      breaks=c("Alpha_Alpha","Alpha_Beta1","Alpha_Beta2",
                               "Beta1_Beta1","Beta1_Beta2","Beta2_Beta2"),
                      labels=c(expression(alpha * alpha),
                               expression(alpha * beta[1]),
                               expression(alpha * beta[2]),
                               expression(beta[1] * beta[1]),
                               expression(beta[1] * beta[2]),
                               expression(beta[2] * beta[2]))) +
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank(),
        legend.title=element_blank()) + 
  labs(x="SNP window midpoint (Mbp)",
       colour="Inversion\ngenotype",
       y="Mean SNP H") + 
  coord_cartesian(xlim=c(min(mean_h_6$Midpoint/1e6),max(mean_h_6$Midpoint/1e6)),
                  ylim=c(0,0.75),
                  expand=F) + 
  annotate("text",x=I(0.71),y=I(0.835),label="Chromosome 6\nNC_079169.1")

chr9_h_plot <- mean_h_9 %>%
  ggplot(aes(x=Midpoint/1e6,y=Mean_H,colour=Inv_Geno)) + 
  geom_rect(ymin=-Inf,ymax=Inf,xmin=0,xmax=40951382/1e6,
            fill="grey95",colour=NA,alpha=0.5) + 
  geom_line(linewidth = 1.5) + 
  scale_colour_manual(values=c("gold","darkorange","firebrick2"),
                      breaks=c("Alpha_Alpha","Alpha_Beta","Beta_Beta"),
                      labels=c(expression(alpha * alpha),
                               expression(alpha * beta),
                               expression(beta * beta))) +
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank(),
        legend.title=element_blank()) + 
  labs(x="SNP window midpoint (Mbp)",
       colour="Inversion\ngenotype",
       y="Mean SNP H") + 
  coord_cartesian(xlim=c(min(mean_h_9$Midpoint/1e6),max(mean_h_9$Midpoint/1e6)),
                  ylim=c(0,0.75),
                  expand=F) + 
  annotate("text",x=I(0.71),y=I(0.835),label="Chromosome 9\nNC_079172.1")

# Let's make another smaller one for Chr6 in the nested inversion location
chr6_nested_h_plot <- mean_h_6 %>%
  filter(Inv_Geno %ni% c("Alpha_Beta1","Alpha_Beta2","Alpha_Alpha")) %>%
  ggplot(aes(x=Midpoint/1e6,y=Mean_H,colour=Inv_Geno)) + 
  geom_rect(ymin=-Inf,ymax=Inf,xmin=85810659/1e6,xmax=max(mean_h_6$Midpoint/1e6),
            fill="grey95",colour=NA,alpha=0.5) + 
  geom_rect(ymin=-Inf,ymax=Inf,xmin=92265238/1e6,xmax=max(mean_h_6$Midpoint/1e6),
            fill="grey90",colour=NA,alpha=0.25) +
  geom_line(linewidth=1.5) + 
  theme_bw() +
  scale_colour_manual(values=c("red","firebrick3","firebrick4"),
                      breaks=c("Beta1_Beta1","Beta1_Beta2","Beta2_Beta2"),
                      labels=c(expression(beta[1] * beta[1]),
                               expression(beta[1] * beta[2]),
                               expression(beta[2] * beta[2]))) +
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank(),
        legend.title=element_blank()) + 
  labs(x="SNP window midpoint (Mbp)",
       colour="Inversion\ngenotype",
       y="Mean SNP H") + 
  coord_cartesian(xlim=c(min((85810659-1000)/1e6),max(mean_h_6$Midpoint/1e6)),
                  ylim=c(0,0.24),
                  expand=F) + 
  annotate("text",x=I(0.45),y=I(0.925),label="Chromosome 6: 85.81 - 93.12 Mbp") +
  annotate("text",x=I(0.45),y=I(0.875),
           label=expression(paste("Nested inversion ",beta, " alleles"))) + 
  geom_segment(x = 90.5, y = 0.17, xend = 92, yend = 0.17,
               arrow = arrow(length = unit(0.5, "cm")),
               colour="black",linewidth=1) + 
  annotate("text",x=90,y=0.17,label=expression(beta[1]*beta[2]))

layout="
A#
A#
AD
BD
BD
BD
CD
C#
C#
"

all_inv_h_plot <- chr4_h_plot + chr6_h_plot + chr9_h_plot +
  (chr6_nested_h_plot + guides(colour="none")) + 
  plot_layout(design=layout,axes="collect")

png("Figures/all_inv_h_plot.png",res=300,width=9,height=7.5,units='in')
plot(all_inv_h_plot)
dev.off()

### Are inversions correlated, i.e. in LD with one another
# Make a fake VCF
tmp <- readLines("Variants/MI_2023_filtered_no_inv.vcf")
tmp <- tmp[1:(which(grepl("#CHROM",tmp)) - 1)]
tmp <- tmp[!grepl("FORMAT|bcftools|INFO|source",tmp)]
header <- c(tmp,'##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')

left_info <- data.frame(`#CHROM`=c(1,1,1),
                        POS=1,
                        ID=".",REF="A",ALT="T",QUAL=999,FILTER="PASS",INFO=".",FORMAT="GT")
colnames(left_info)[1] <- "#CHROM"

right_info <- all_inv_genos %>%
  select(-Genotype) %>%
  mutate(Genotype=case_when(
    Allele_Identity=="Alpha_Alpha" ~ "0/0",
    Allele_Identity=="Alpha_Beta" ~ "0/1",
    Allele_Identity=="Beta_Beta" ~ "1/1",
    .default="./."
  ),
  CHROM=gsub("CHR","",Inversion)) %>%
  select(-Allele_Identity,-Inversion,Sample,CHROM,Genotype) %>%
  tidyr::pivot_wider(names_from="Sample",values_from=Genotype)

tail <- cbind(left_info,right_info) %>%
  arrange(`#CHROM`)

cat(header,file="Variants/header_tmp1",append=F,sep="\n")
write.table(x = tail,file="Variants/tail_tmp1",quote=F,sep="\t",col.names=T,row.names=F)
system("cat Variants/header_tmp1 Variants/tail_tmp1 > Variants/inversion_tmp.vcf ; rm Variants/*tmp1")

# I ran vcftools --geno-r2 and all are in linkage equilibrium

### Analyse mutation load
# We have a list of synonymous and nonsynonymous SNPs in the genome
# Pi_nonsyn / Pi_syn can be a measure of mutation load
# Do inversion homozygotes have more nonsynonymous variation than background?

vcf_tidy <- tidy_vcf(vcf)

# Get annotations
classified <- read.table("Variants/vars_classified.vcf",
                         header=F,stringsAsFactors=F,comment.char="#")[,c(1,2,3,4,5,8)]
colnames(classified) <- c("Contig_Name","Position","ID","REF","ALT","Annotation")
classified <- classified %>% 
  filter(grepl("SYNONYMOUS",Annotation)) %>%
  mutate(Type=ifelse(grepl("NON_SYN",Annotation),"Nonsyn","Syn")) %>%
  dplyr::select(-Annotation)

# Get inversion locations for plotting
invs <- data.frame(Chromosome_ID=c(4,6,9),
                   Start=c(vcf_tidy %>% filter(CHROM==4) %>% filter(POS==min(POS)) %>% pull(POS) %>% unique,
                           85810659,
                           vcf_tidy %>% filter(CHROM==9) %>% filter(POS==min(POS)) %>% pull(POS) %>% unique),
                   End=c(18527911,
                         vcf_tidy %>% filter(CHROM==6) %>% filter(POS==max(POS)) %>% pull(POS) %>% unique,
                         40951382))

# How many synonymous and nonsynonymous are inside inversions
# Get positions
marker_positions <- classified %>% merge(genome)

# How many are inside the inversion?
marker_positions <- marker_positions %>%
  mutate(Inside_Inv=case_when(
    Chromosome_ID == 9 & Position <= invs[3,3] & Position >= invs[3,2] ~ 9,
    Chromosome_ID == 6 & Position <= invs[2,3] & Position >= invs[2,2] ~ 6,
    Chromosome_ID == 1 & Position <= invs[1,3] & Position >= invs[1,2] ~ 4,
    .default=0
  ))
marker_positions %>%
  count(Inside_Inv,Type)
# Very slightly more nonsynonymous than synonymous, compared to background
# Probably not statistically significant though

# Maybe we don't have the data for this, but I want to calculate Pi for all of these
# For a collection of SNPs, it should simply be H / nsnps.

# Outside inversions
snps_noinv <- vcf_tidy %>% filter(ID %in% (marker_positions %>%
                                             filter(Inside_Inv==0) %>%
                                             pull(ID))) %>%
  group_by(ID) %>%
  dplyr::summarise(H=sum(geno_code==1)/n()) %>% merge(.,marker_positions)

# Get inversion genotype sample lists
inv9_homoA <- all_inv_genos %>% filter(Inversion=="Chr9",Allele_Identity=="Alpha_Alpha") %>% pull(Sample)
inv9_homoB <- all_inv_genos %>% filter(Inversion=="Chr9",Allele_Identity=="Beta_Beta") %>% pull(Sample)
inv4_homoA <- all_inv_genos %>% filter(Inversion=="Chr4",Allele_Identity=="Alpha_Alpha") %>% pull(Sample)
inv4_homoB <- all_inv_genos %>% filter(Inversion=="Chr4",Allele_Identity=="Beta_Beta") %>% pull(Sample)
inv6_homoA <- chr6_inv %>% filter(Genotype=="Alpha_Alpha") %>% pull(Sample)
inv6_homoB1 <- chr6_inv %>% filter(Genotype=="Beta1_Beta1") %>% pull(Sample)
inv6_homoB2 <- chr6_inv %>% filter(Genotype=="Beta2_Beta2") %>% pull(Sample)
inv6_homoB <- all_inv_genos %>% filter(Inversion=="Chr6",Allele_Identity=="Beta_Beta") %>% pull(Sample)

# Function to take tidy_vcf input and calculate PiN/PiS ratio for those sites and those individuals
pi_tidy_vcf <- function(x){
  x %>%
    merge(.,marker_positions) %>%
    filter(geno_code != -9) %>%
    group_by(ID) %>%
    dplyr::summarise(p0=((2*sum(geno_code==0))+sum(geno_code==1))/(2*n()),
                     p1=((2*sum(geno_code==2))+sum(geno_code==1))/(2*n()),Type=dplyr::first(Type)) %>%
    mutate(EH=2*p0*p1) %>%
    group_by(Type) %>%
    dplyr::summarise(Pi=sum(EH)/n()) %>%
    tidyr::pivot_wider(names_from="Type",values_from="Pi") %>% mutate(Ratio=Nonsyn/Syn)
}

# Let's bootstrap this to see if background and inversions are different
# Calculate pin/pis for inversions and background pooling populations

# Get ten vcfs, one of inv9_homoA, inv9_homoB, and one for background

vcf_inv9_homoA <- vcf_tidy %>% filter(ID %in% (marker_positions %>%
                                             filter(Inside_Inv==9) %>%
                                             pull(ID)),
                                  Indiv %in% inv9_homoA)
vcf_inv9_homoB <- vcf_tidy %>% filter(ID %in% (marker_positions %>%
                                             filter(Inside_Inv==9) %>%
                                             pull(ID)),
                                  Indiv %in% inv9_homoB)
vcf_inv4_homoA <- vcf_tidy %>% filter(ID %in% (marker_positions %>%
                                             filter(Inside_Inv==4) %>%
                                             pull(ID)),
                                  Indiv %in% inv4_homoA)
vcf_inv4_homoB <- vcf_tidy %>% filter(ID %in% (marker_positions %>%
                                             filter(Inside_Inv==4) %>%
                                             pull(ID)),
                                  Indiv %in% inv4_homoB)
vcf_inv6_homoA <- vcf_tidy %>% filter(ID %in% (marker_positions %>%
                                             filter(Inside_Inv==6) %>%
                                             pull(ID)),
                                  Indiv %in% inv6_homoA)
vcf_inv6_homoB1 <- vcf_tidy %>% filter(ID %in% (marker_positions %>%
                                             filter(Inside_Inv==6) %>%
                                             pull(ID)),
                                  Indiv %in% inv6_homoB1)
vcf_inv6_homoB2 <- vcf_tidy %>% filter(ID %in% (marker_positions %>%
                                                  filter(Inside_Inv==6) %>%
                                                  pull(ID)),
                                       Indiv %in% inv6_homoB2)
vcf_bg <- vcf_tidy %>% filter(ID %in% (marker_positions %>%
                                          filter(Inside_Inv==0) %>%
                                          pull(ID)))

# Function to generate individual bootstrap from tidy_vcf
tidy_vcf_ind_bootstrap <- function(vcf){
  # Sample individuals with replacement
  bootstrap_inds <- sample(unique(vcf$Indiv),
                           size = length(unique(vcf$Indiv)),
                           replace = TRUE)
  # Build bootstrap sample
  bootstrap_sample <- dplyr::bind_rows(
    lapply(bootstrap_inds, function(ind) {
      dplyr::filter(vcf, Indiv == ind)
    })
  )  
  
  return(bootstrap_sample)
}

# Vector for genome background, which we put in a separate data.frame

for(i in 1:100){
  
  print(i)
  
  # Bootstrap resample and calculate ratios
  assign(paste0("pnps_tmp_",i),
         value=data.frame(Inversion=c("9","9","4","4","6","6","6","Background"),
             Genotype=c("Alpha_Alpha","Beta_Beta",
                        "Alpha_Alpha","Beta_Beta",
                        "Alpha_Alpha","Beta1_Beta1","Beta2_Beta2",
                        "All"),
             PnPs=c(tidy_vcf_ind_bootstrap(vcf_inv9_homoA) %>% pi_tidy_vcf %>% pull(Ratio),
                    tidy_vcf_ind_bootstrap(vcf_inv9_homoB) %>% pi_tidy_vcf %>% pull(Ratio),
                    tidy_vcf_ind_bootstrap(vcf_inv4_homoA) %>% pi_tidy_vcf %>% pull(Ratio),
                    tidy_vcf_ind_bootstrap(vcf_inv4_homoB) %>% pi_tidy_vcf %>% pull(Ratio),
                    tidy_vcf_ind_bootstrap(vcf_inv6_homoA) %>% pi_tidy_vcf %>% pull(Ratio),
                    tidy_vcf_ind_bootstrap(vcf_inv6_homoB1) %>% pi_tidy_vcf %>% pull(Ratio),
                    tidy_vcf_ind_bootstrap(vcf_inv6_homoB2) %>% pi_tidy_vcf %>% pull(Ratio),
                    tidy_vcf_ind_bootstrap(vcf_bg) %>% pi_tidy_vcf %>% pull(Ratio)),
             Rep=i)
  )
    
}

all_pnps <- as.data.frame(do.call(rbind,mget(ls(pattern="^pnps_tmp_"))))
rm(list=ls(pattern="^pnps_tmp_"))

# Get mean in background for standardising
bg_pnps <- all_pnps %>% filter(Inversion=="Background") %>% dplyr::summarise(Mean=mean(PnPs)) %>% pull(Mean)

all_pnps_summ <- all_pnps %>%
  filter(Inversion != "Background") %>%
  mutate(PnPs=PnPs/bg_pnps) %>%
  group_by(Inversion,Genotype) %>%
  dplyr::summarise(Mean=mean(PnPs),
                   SE=sd(PnPs)) %>%
  ungroup %>%
  mutate(Inversion=factor(Inversion,
                          levels=c("4","6","9")))

all_pops_pnps_plot <- all_pnps_summ %>%
  mutate(Genotype=factor(Genotype,
                         levels=c("Alpha_Alpha","Beta_Beta",
                                  "Beta1_Beta1","Beta2_Beta2"),
                         labels = c("alpha", "beta", "beta[1]", "beta[2]")),
         Inversion=plyr::mapvalues(Inversion,
                             from=c(4,6,9),
                             to=c("Chromosome 4","Chromosome 6","Chromsome 9"))) %>%
  ggplot(aes(x=Genotype,y=Mean)) + 
  geom_errorbar(aes(ymin=Mean-(SE*2),ymax=Mean+(SE*2)),width=0,
                position=position_dodge(width=0.2)) + 
  geom_point(position=position_dodge(width=0.2),
             size=2.5,
             aes(fill=Genotype),
             pch=21) + 
  guides(fill="none",
         shape=guide_legend(override.aes=list(fill="grey"))) + 
  labs(x="Inversion genotype",
       y="Deleterious mutation load") + 
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank()) + 
  facet_grid(.~Inversion,scales="free_x",space="free_x") +
  scale_x_discrete(labels = scales::label_parse()) + 
  geom_hline(yintercept=1,linetype="dashed") + 
  scale_fill_manual(values=c("gold","firebrick2","red","firebrick4"))

png("Figures/all_pops_pnps_plot.png",res=300,width=6,height=2.5,units='in')
plot(all_pops_pnps_plot)
dev.off()

### Run this for each population separately
if(!file.exists("Analysis/pn_ps_pop_bootstrapping.txt")){
for(code in c("C","K","L","T","G","R")){

for(i in 1:100){
  
  print(i)
  
  # Bootstrap resample and calculate ratios
  assign(paste0("pnps_tmp_",i),
         value=data.frame(Inversion=c("9","9","4","4","6","6","6","Background"),
                          Genotype=c("Alpha_Alpha","Beta_Beta",
                                     "Alpha_Alpha","Beta_Beta",
                                     "Alpha_Alpha","Beta1_Beta1","Beta2_Beta2",
                                     "All"),
                          PnPs=c(tidy_vcf_ind_bootstrap(vcf_inv9_homoA %>% 
                                                          filter(grepl(paste0("^", "\\Q", code, "\\E"), Indiv, perl = TRUE))) %>% 
                                   pi_tidy_vcf %>% pull(Ratio),
                                 tidy_vcf_ind_bootstrap(vcf_inv9_homoB %>% 
                                                          filter(grepl(paste0("^", "\\Q", code, "\\E"), Indiv, perl = TRUE))) %>% 
                                   pi_tidy_vcf %>% pull(Ratio),
                                 tidy_vcf_ind_bootstrap(vcf_inv4_homoA %>% 
                                                          filter(grepl(paste0("^", "\\Q", code, "\\E"), Indiv, perl = TRUE))) %>% 
                                   pi_tidy_vcf %>% pull(Ratio),
                                 tidy_vcf_ind_bootstrap(vcf_inv4_homoB %>% 
                                                          filter(grepl(paste0("^", "\\Q", code, "\\E"), Indiv, perl = TRUE))) %>% 
                                   pi_tidy_vcf %>% pull(Ratio),
                                 tidy_vcf_ind_bootstrap(vcf_inv6_homoA %>% 
                                                          filter(grepl(paste0("^", "\\Q", code, "\\E"), Indiv, perl = TRUE))) %>% 
                                   pi_tidy_vcf %>% pull(Ratio),
                                 tidy_vcf_ind_bootstrap(vcf_inv6_homoB1 %>% 
                                                          filter(grepl(paste0("^", "\\Q", code, "\\E"), Indiv, perl = TRUE))) %>% 
                                   pi_tidy_vcf %>% pull(Ratio),
                                 tidy_vcf_ind_bootstrap(vcf_inv6_homoB2 %>% 
                                                          filter(grepl(paste0("^", "\\Q", code, "\\E"), Indiv, perl = TRUE))) %>% 
                                   pi_tidy_vcf %>% pull(Ratio),
                                 tidy_vcf_ind_bootstrap(vcf_bg) %>% pi_tidy_vcf %>% pull(Ratio)),
                          Rep=i) %>% mutate(Code=code)
  )
  
}

  assign(paste0("tmp_all_pn_ps_",code),
         as.data.frame(do.call(rbind,mget(ls(pattern="^pnps_tmp_")))))
rm(list=ls(pattern="^pnps_tmp_"))

}

pop_pn_ps <- as.data.frame(do.call(rbind,mget(ls(pattern="^tmp_all_pn_ps_")))) %>%
  merge(pops[,c("Code","Population")])
rm(list=ls(pattern="^tmp_all_pn_ps_"))

write.table(pop_pn_ps,"Analysis/pn_ps_pop_bootstrapping.txt",
            quote=F,sep="\t",row.names=F,col.names=T)

} else {
  
    pop_pn_ps <- read.table("Analysis/pn_ps_pop_bootstrapping.txt",
                            header=T,stringsAsFactors=F)
  
}

# Check for any INF, caused by a case where there was no synonymous diversity in the sample
# Rare but possible
pop_pn_ps <- pop_pn_ps %>% filter(!is.infinite(PnPs),
                                  !is.nan(PnPs),
                                  !is.na(PnPs))

# Plot
bg_pnps <- pop_pn_ps %>% 
  filter(Inversion=="Background") %>% 
  group_by(Population) %>%
  dplyr::summarise(BG=mean(PnPs))

pop_pnps_summ <- pop_pn_ps %>%
  filter(Inversion != "Background") %>%
  merge(bg_pnps) %>%
  mutate(PnPs=PnPs/BG) %>%
  group_by(Inversion,Genotype,Population) %>%
  dplyr::summarise(Mean=mean(PnPs),
                   SE=sd(PnPs)) %>%
  ungroup %>%
  mutate(Inversion=factor(Inversion,
                          levels=c("4","6","9")))

tmp_plot_function <- function(x,chr=4){

plot_ <- x %>%
  filter(Inversion==chr) %>%
  mutate(Genotype=factor(Genotype,
                         levels=c("Alpha_Alpha","Beta_Beta",
                                  "Beta1_Beta1","Beta2_Beta2"),
                         labels = c("alpha", "beta", "beta[1]", "beta[2]"))) %>%
  mutate(Population=factor(Population,
                           levels=pops$Population,
                           labels=gsub("_"," ",pops$Population))) %>%
  ggplot(aes(x=Genotype,y=Mean)) + 
  geom_errorbar(aes(ymin=Mean-(SE*2),ymax=Mean+(SE*2)),width=0,
                position=position_dodge(width=0.2)) + 
  geom_hline(yintercept=1,linetype="dashed") +
  geom_point(position=position_dodge(width=0.2),
             size=2.5,
             pch=21,
             aes(fill=Genotype)) + 
  guides(fill="none") + 
  labs(x="Genotype",
       y="Deleterious mutation load") + 
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank()) + 
  facet_wrap(.~Population,nrow=1) +
  scale_x_discrete(labels = scales::label_parse())

return(plot_)

}

pn_ps_all_plot <- (tmp_plot_function(x=pop_pnps_summ,4) + labs(subtitle="Chromosome 4") + scale_fill_manual(values=c("gold","firebrick2"))) +
(tmp_plot_function(x=pop_pnps_summ,6) + labs(subtitle="Chromosome 6") + scale_fill_manual(values=c("gold","red","firebrick4"))) +
(tmp_plot_function(x=pop_pnps_summ,9) + labs(subtitle="Chromosome 9") + scale_fill_manual(values=c("gold","firebrick2"))) + 
  plot_layout(ncol=1,axes="collect")

png("Figures/pn_ps_all.png",res=300,width=7,height=7,units='in')
plot(pn_ps_all_plot)
dev.off()

# Does per population relative mutation load explain an inversion allele's frequency?

# The effect of the relative mutation load of 
plot_data <- pop_pnps_summ %>% 
  filter(Inversion==9) %>% 
  dplyr::select(-SE) %>%
  tidyr::pivot_wider(names_from="Genotype",values_from="Mean") %>%
  mutate(Beta_Alpha=Beta_Beta/Alpha_Alpha) %>%
  merge(.,all_inv_genos %>% filter(Inversion=="Chr9") %>%
          merge(.,inds) %>%
          group_by(Population) %>%
          dplyr::summarise(Beta=sum(Genotype)/(2*n()),
                           Alpha=1-Beta,
                           N=2*n()) %>% merge(pops))

fit <- glm(
  Beta ~ Beta_Alpha,
  family = binomial,
  weights = N,
  data = plot_data
)

summary(fit)

chr9_load_v_f <- plot_data %>%
  ggplot(aes(x = Beta_Alpha, y = Beta)) +
  geom_smooth(
    method = "glm",
    method.args = list(family = binomial),
    aes(weight = N),
    colour="black") + 
  geom_point(pch=21,fill="firebrick2",size=2) +
  labs(y=expression(f(beta)),
       x=expression(paste("Relative mutation load ",beta, ":",alpha)),
       subtitle="Chromosome 9") + 
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank()) + 
  geom_text(
    data = data.frame(
      label = c("p < 0.001")
    ),
    aes(x = Inf, y = Inf, label = label),
    hjust = 1.1, vjust = 1.7,
    inherit.aes = FALSE
  )

plot_data <- pop_pnps_summ %>% 
  filter(Inversion==4) %>% 
  dplyr::select(-SE) %>%
  tidyr::pivot_wider(names_from="Genotype",values_from="Mean") %>%
  mutate(Beta_Alpha=Beta_Beta/Alpha_Alpha) %>%
  merge(.,all_inv_genos %>% filter(Inversion=="Chr4") %>%
          merge(.,inds) %>%
          group_by(Population) %>%
          dplyr::summarise(Beta=sum(Genotype)/(2*n()),
                           Alpha=1-Beta,
                           N=2*n()) %>% merge(pops))

fit <- glm(
  Beta ~ Beta_Alpha,
  family = binomial,
  weights = N,
  data = plot_data
)

summary(fit)

chr4_load_v_f <- plot_data %>%
  ggplot(aes(x = Beta_Alpha, y = Beta)) +
  geom_smooth(
    method = "glm",
    method.args = list(family = binomial),
    aes(weight = N),
    colour="black") + 
  geom_point(pch=21,fill="firebrick2",size=2) +
  labs(y=expression(f(beta)),
       x=expression(paste("Relative mutation load ",beta, ":",alpha)),
       subtitle="Chromosome 4") + 
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank()) + 
  geom_text(
    data = data.frame(
      label = c("p < 0.001")
    ),
    aes(x = Inf, y = Inf, label = label),
    hjust = 1.1, vjust = 1.7,
    inherit.aes = FALSE
  )

plot_data <- pop_pnps_summ %>% 
  filter(Inversion==6) %>% 
  dplyr::select(-SE) %>%
  tidyr::pivot_wider(names_from="Genotype",values_from="Mean") %>%
  mutate(Beta1_Alpha=Beta1_Beta1/Alpha_Alpha,
         Beta2_Alpha=Beta2_Beta2/Alpha_Alpha) %>%
  merge(.,chr6_inv %>%
          merge(.,inds) %>%
          group_by(Population) %>%
          dplyr::summarise(N=2*n(),
                           Beta1=(sum(Genotype=="Alpha_Beta1")+sum(Genotype=="Beta1_Beta2")+(2*sum(Genotype=="Beta1_Beta1")))/(2*n()),
                           Beta2=(sum(Genotype=="Alpha_Beta2")+sum(Genotype=="Beta1_Beta2")+(2*sum(Genotype=="Beta2_Beta2")))/(2*n()),
                           Alpha=1-Beta1-Beta2) %>% 
          merge(.,pops)) %>%
  dplyr::select(Population,N,Beta1,Beta2,Beta1_Alpha,Beta2_Alpha)

fit <- glm(
  Beta1 ~ Beta1_Alpha,
  family = binomial,
  weights = N,
  data = plot_data
)

summary(fit)

fit <- glm(
  Beta2 ~ Beta2_Alpha,
  family = binomial,
  weights = N,
  data = plot_data
)

summary(fit)

chr6_load_v_f <- rbind(data.frame(Population=plot_data$Population,
                 N=plot_data$N,
                 Allele="Beta1",
                 Frequency=plot_data$Beta1,
                 Load=plot_data$Beta1_Alpha),
      data.frame(Population=plot_data$Population,
                 N=plot_data$N,
                 Allele="Beta2",
                 Frequency=plot_data$Beta2,
                 Load=plot_data$Beta2_Alpha)) %>%
  ggplot(aes(x = Load, y = Frequency)) +
  geom_smooth(
    method = "glm",
    method.args = list(family = binomial),
    aes(weight = N),
    colour="black") + 
  geom_point(pch=21,size=2,aes(fill=Allele)) +
  guides(fill="none") + 
  scale_fill_manual(values=c("red","firebrick4")) +
  facet_wrap(~Allele,ncol=1) +
  labs(y=expression(f(beta)),
       x=expression(paste("Relative mutation load ",beta, ":",alpha)),
       subtitle="Chromosome 6") + 
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank(),
        strip.background = element_blank(),
        strip.text=element_blank()) + 
  geom_text(
    data = data.frame(
      Allele = c("Beta1", "Beta2"),
      label = c("p = 0.84","p = 0.04")
    ),
    aes(x = Inf, y = Inf, label = label),
    hjust = 1.1, vjust = 1.7,
    inherit.aes = FALSE
  ) +
  geom_text(
    data = data.frame(
      Allele = c("Beta1", "Beta2"),
      label = c("beta[1]","beta[2]")
    ),
    aes(x = Inf, y = Inf, label = label),
    hjust = 12, vjust = 1.7,
    parse = TRUE,
    inherit.aes = FALSE
  )


layout="
#B#
ABC
ABC
#B#
"

all_chrs_load_freqs <- chr4_load_v_f + 
  chr6_load_v_f + 
  chr9_load_v_f +
  plot_layout(design=layout,
              axes="collect",guides="collect")

png("Figures/all_chr_load_plot.png",res=300,width=7,height=5,units='in')
plot(all_chrs_load_freqs)
dev.off()

# Also did this with the relative loads of b1 and b2, no significant relationship

### Also plot this against heterozygosity, should show the same thing, I suppose?

all_inv_h <- all_inv_genos %>%
  mutate(Code=substring(Sample,1,1),
         Het=ifelse(Allele_Identity %in% c("Alpha_Beta",
                                           "Alpha_Beta1",
                                           "Alpha_Beta2",
                                           "Beta1_Beta2"),T,F)) %>%
  group_by(Code,Inversion) %>%
  dplyr::summarise(Het=sum(Het)/n()) %>%
  merge(.,pops[,c("Code","Population")])

all_inv_h %>% filter(Inversion != "Chr6") %>%
  merge(pop_pnps_summ %>% 
          filter(Genotype=="Beta_Beta") %>%
          select(Inversion,Population,Mean) %>%
          mutate(Inversion=paste0("Chr",Inversion))) %>%
  ggplot(aes(x=Mean,y=Het)) + 
  geom_point() + 
  facet_wrap(~Inversion,scales="free_x")

# Not really...

### Finally, find the genes which are inside the borders of the little inversion

# Get genes
genes <-  read.delim("References/genomic.gff",comment.char="#",
                     header=F,stringsAsFactors=F)[,c(1,3,4,5,9)]
colnames(genes) <- c("Contig_Name","Type","Start","End","Ann_String")
genes <- genes %>% filter(Type=="gene") %>% dplyr::select(-Type)

# Filter to just within 50000 of the putative nested inversion boundaries
mini_genes <- genes %>%
  filter(Contig_Name=="NC_079169.1",
         Start > (92265238-5e5),End < (93290445+5e5))

# Extract geneIDs as column
mini_genes$GeneID <- sub(".*GeneID:([0-9]+).*", "\\1", mini_genes$Ann_String)

# Now get the ontologies
mini_onts <- read.delim("References/ontologies.gaf",comment.char="!",
                            header=F,stringsAsFactors=F)[,c(2:5,9,10)] %>%
  filter(V2 %in% mini_genes$GeneID)
colnames(mini_onts) <- c("GeneID","Symbol","Qualifier","GO_ID","Aspect","Gene_Name")

# Some more formatting
mini_onts <- mini_onts %>% 
  mutate(Aspect=plyr::mapvalues(Aspect,
                                from=c("C","F","P"),
                                to=c("Cellular_component",
                                     "Molecular_function",
                                     "Biological_process")))

# Get plain text interpretations of GO terms
library(GO.db)
library(AnnotationDbi)
mini_onts <- merge(mini_onts,
                   AnnotationDbi::select(
  GO.db,
  keys = mini_onts$GO_ID,
  columns = c("TERM", "DEFINITION"),
  keytype = "GOID"),by.x="GO_ID",by.y="GOID")

# And merge together
merge(mini_genes,mini_onts) %>% dplyr::select(-Ann_String) %>%
  write.table("Analysis/nested_inv_genes.txt",sep="\t",quote=F,
              col.names=T,row.names=F)

### Analyse GC content inside inversions

gc_ <- read.table("References/gc_out.txt",header=T,stringsAsFactors = F)
gc_$GC <- (gc_$G + gc_$C) / (gc_$G + gc_$C + gc_$A + gc_$T)
inv_bounds <- data.frame(Chromosome_ID=c(4,6,9),
                         ymin=Inf,ymax=Inf,
                         xmin=c(0,85810659,0),
                         xmax=c(18527911,
                                genome$Length[genome$Chromosome_ID==6],
                                40951382))


# Plot windowed GC content across the three chromosomes with shades for inversion
gc_4 <- gc_ %>% 
  merge(.,genome,by.x="chr",by.y="Contig_Name") %>%
  filter(Chromosome_ID==4) %>%
  ggplot(aes(x=start,y=GC)) + 
  geom_line(colour="orange",linewidth=1.1) +
  geom_vline(xintercept=18527911,
             linetype="dashed") + 
  coord_cartesian(xlim=c(18527911-5e5,
                         18527911+5e5),
                  ylim=c(0.27,0.45)) + 
  theme_bw() + labs(subtitle="Chromosome 4")

gc_6 <- gc_ %>% 
  merge(.,genome,by.x="chr",by.y="Contig_Name") %>%
  filter(Chromosome_ID==6) %>%
  ggplot(aes(x=start,y=GC)) + 
  geom_line(colour="orange",linewidth=1.1) +
  geom_vline(xintercept=85810659,
             linetype="dashed") + 
  coord_cartesian(xlim=c(85810659-5e5,
                         85810659+5e5),
                  ylim=c(0.27,0.45)) + 
  theme_bw() + labs(subtitle="Chromosome 6")

gc_9 <- gc_ %>% 
  merge(.,genome,by.x="chr",by.y="Contig_Name") %>%
  filter(Chromosome_ID==9) %>%
  ggplot(aes(x=start,y=GC)) + 
  geom_line(colour="orange",linewidth=1.1) +
  geom_vline(xintercept=40951382,
             linetype="dashed") + 
  coord_cartesian(xlim=c(40951382-5e5,
                         40951382+5e5),
                  ylim=c(0.27,0.45)) + 
  theme_bw() + labs(subtitle="Chromosome 9")

gc_4 + gc_6 + gc_9 + 
  plot_layout(nrow=3)

# Nothing in this, AT is not elevated at breakpoints,
# which would be consistent with TEs facilitating inversions

# GC inside and outside inversions

# Positions of boundary SNPs for each inversion are
# Chromosome 4: 18527911 (end of inversion)
# Chromosome 6: 85810659 (beginning of inversion)
# Chromosome 9: 40951382 (end of inversion)


gc_ %>%
  merge(.,genome,by.x="chr",by.y="Contig_Name") %>%
  mutate(Location=case_when(
    Chromosome_ID==4 & end < 18527911 ~ "Inside",
    Chromosome_ID==6 & start > 85810659 ~ "Inside",
    Chromosome_ID==9 & end < 40951382 ~ "Inside",
    .default="Outside"
  )) %>%
  filter(Chromosome_ID %in% c(4,6,9),
         !is.na(Location)) %>%
  ggplot(aes(x=GC,fill=Location)) + 
  geom_density(alpha=0.5) + 
  facet_wrap(~Chromosome_ID,nrow=3) + 
  coord_cartesian(xlim=c(0.275,0.425))

gc_ %>%
  merge(.,genome,by.x="chr",by.y="Contig_Name") %>%
  mutate(Location=case_when(
    Chromosome_ID==4 & end < 18527911 ~ "Inside",
    Chromosome_ID==6 & start > 85810659 ~ "Inside",
    Chromosome_ID==9 & end < 40951382 ~ "Inside",
    .default="Outside"
  )) %>%
  filter(Chromosome_ID %in% c(4,6,9),
         !is.na(Location)) %>%
  ggplot(aes(x=GC,fill=Location,y=factor(Chromosome_ID))) + 
  geom_boxplot(outlier.alpha=0) +
  coord_cartesian(xlim=c(0.275,0.425)) + 
  theme_bw()

# Ever so slightly different, higher in 4 and 9, lower in 6
# Inconclusive, but who says the same mechanisms drive each one?

# Types of mutation in each one
vcf@fix %>%
  as.data.frame %>%
  mutate(Mutation=paste0(REF,ALT),
         Location=case_when(
           CHROM==4 & POS <= 18527911 ~ "Inside4",
           CHROM==6 & POS >= 85810659 ~ "Inside6",
           CHROM==9 & POS <= 40951382 ~ "Inside9",
           .default="Outside")) %>%
  group_by(Location,Mutation) %>%
  dplyr::summarise(Count=n()) %>%
  ungroup %>%
  group_by(Location) %>%
  mutate(Prop=Count/sum(Count)) %>%
  ggplot(aes(x=Mutation,fill=Location,group=Location,y=Prop)) + 
  geom_col(position = "dodge")

# Not very different... discard this hypothesis
