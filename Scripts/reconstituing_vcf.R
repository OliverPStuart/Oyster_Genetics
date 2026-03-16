
# Directory
setwd("/Volumes/Synclair/Oyster_Genetics/")

# Packages
suppressPackageStartupMessages({
  library(vcfR)
  library(tidyverse)
})

# Functions
`%ni%` <- Negate(`%in%`)

# Function to get the original data.frame transformed to easily plot over chromosomes
#   dat = data.frame. Requires columns "Chromosome_ID", "Position", and {name}
#   genome = data.frame. Requires columns "Chromosome_ID", "Length"
genome_df <- function(dat,genome){
  
  # Get cumulative beginning positions of genome
  genome$Position_Cumu <- c(0,cumsum(as.numeric(genome$Length))+1)[-(nrow(genome)+1)]
  
  # Get chromosome midpoints for plotting
  genome$Label_Midpoint <- genome$Position_Cumu + genome$Length/2
  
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

# Bring in data
blast_results <- read.table("Data/axiom_oyster02.OE.genome_xbOstEdul1.1_coords.txt",
                            header = T,stringsAsFactors = F)
vcf <- read.vcfR("Variants/MI_2023_all_data.vcf")
all_blast <- read.csv("Data/axiom_oyster02.OE.genome_xbOstEdul1.1.matches.csv")
# All SNPs were blasted on 71 bp contigs and are aty position 36, so 35 bp on either side

# Genome faidx
genome <- read.table("References/GCF_947568905.1_xbOstEdul1.1_genomic.fna.fai")[c(1:10),c(1,2)]
colnames(genome) <- c("refseq_chrom","Length")
genome$Chromosome_ID <- 1:10
genome <- genome %>% select(Chromosome_ID,Length)

# Isolate the fix section of the vcf, this is what we modify
fix <- vcf@fix

# Loop over the fix, find those SNPs in the blast results, and replace
for(i in 1:nrow(fix)){
  
  if(i %% 1000==0){print(i)}
  
  # Get SNP ID
  id_i <- fix[i,3]
  
  # Is this SNP identifiable in the genome?
  if(id_i %in% blast_results$probeset_id){
    
    # Get the final coordinate of the contig
    coords <- blast_results %>% filter(probeset_id == id_i) %>% select(chr_no,s_start)
    
    # Get raw blast output
    blast_raw <- all_blast %>% filter(probeset_id == id_i)
    
    # Now if it was on the +ve strand, we use the qstart to modify coordinates
    if(blast_raw$strand == "plus"){
      subtraction <- blast_raw$q_start - 1
      # If it was on the -ve strand we use the qend to modify coordinates
    } else if(blast_raw$strand == "minus"){
      subtraction <- blast_raw$q_end - 71
    }
    
    # Now modify the coordinates for the sstart to account for this
    coords$s_start <- coords$s_start + 35 - subtraction
    
    # Now modify this row of fix with these new coordinates
    fix[i,1] <- coords$chr_no
    fix[i,2] <- coords$s_start
    
    # Otherwise set to chromosome==99 and position==0
  } else if(fix[i,3] %ni% blast_results$probeset_id){
    fix[i,1] <- 99
    fix[i,2] <- 0
  }
  
}

# Now let's plot the distribution of SNPs to see how many we're getting
fix_df <- as.data.frame(fix)
fix_df$CHROM <- as.numeric(fix_df$CHROM)
fix_df$POS <- as.numeric(fix_df$POS)

# Generate a data.frame of megabase regions
for(i in 1:nrow(genome)){
  
  # Get last position
  max_pos <- genome$Length[i]
  
  # Window length
  window <- 10e6
  
  # Make start positions up until the window containing the last position
  regions <- data.frame(Start=seq(0, floor(max_pos / window) * window , by = window)+1,
                        Chromosome_ID=genome$Chromosome_ID[i])
  
  # Define end position with window length
  regions$End <- (regions$Start-1) + window
  
  # Set the upper bound of the final window to the final position
  regions$End[regions$End == max(regions$End)] <- max_pos
  
  # Assign to tmp variable
  assign(paste0("chrdf_",genome$Chromosome_ID[i]),regions)
  
}

# Bind all together on the last iteration
mb_regions <- do.call(rbind,mget(ls(pattern = "^chrdf_"))) %>% arrange(Chromosome_ID,Start)
rm(regions) ; rm(list=ls(pattern = "^chrdf_"))

# Add some extra stuff
mb_regions$SNPs <- NA

# Count all variants in the region
for(i in 1:nrow(mb_regions)){
  mb_regions$SNPs[i] <- fix_df %>% filter(CHROM == mb_regions$Chromosome_ID[i],
                    POS <= mb_regions$End[i],
                    POS >= mb_regions$Start[i]) %>% count() %>% pull(n)
}

mb_regions <- mb_regions %>% filter(SNPs > 0)
mb_regions$Position <- 1:nrow(mb_regions)

# Get maximum position for placing labels
labels <- genome_labels(mb_regions %>%
                          group_by(Chromosome_ID) %>%
                          dplyr::summarise(Length=n()))

# Plot 
snp_distribution <- ggplot(data=mb_regions,
       aes(x=Position,y=SNPs,fill=Chromosome_ID %% 2 == 0)) + 
  geom_col(colour="black",linewidth=0.2) + 
  scale_fill_manual(values=c("lightgrey","grey45"),guide="none") + 
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        axis.title.y=element_text(angle=0,vjust=0.5)) + 
  scale_x_continuous(breaks=labels$Midpoint,
                     labels=labels$Chromosome_ID) + 
  scale_y_continuous(limits=c(0,max(mb_regions$SNPs)+10),expand=c(0,0)) + 
  labs(x="Chromosome")

png("Figures/snp_distribution.png",res=300,
    width=6,height=5,units='in')
plot(snp_distribution)
dev.off()

# Add new meta lines for the chromosomes
meta <- c(vcf@meta,paste0("##contig=<ID=",unique(fix_df$CHROM),">"))

# Update vcf obbject
vcf@fix <- fix
vcf@meta <- meta

# vcfR writing is busted, so we do it manually
cat(vcf@meta,file="Variants/tmp1",sep="\n",append=F)

# Get fix and gt
fix_ <- vcf@fix
gt_ <- vcf@gt

# Get rid of NAs
fix_[is.na(fix_)] <- "."
gt_[is.na(gt_)] <- "./."

# Bind together and add the pound sign for formatting requirements 
tail <- cbind(fix_,gt_)
colnames(tail)[1] <- "#CHROM"

write.table(x = tail,file="Variants/tmp2",quote=F,sep="\t",col.names=T,row.names=F)
system("cat Variants/tmp1 Variants/tmp2 > Variants/MI_2023_all_data_RECODED.vcf ; rm Variants/tmp*")

