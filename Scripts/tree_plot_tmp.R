
setwd("/Volumes/Synclair/Oyster_Genetics/")

library(ggplot2)
library(ggtree)
library(magrittr)
library(dplyr)

for(inv in c(4,6,9)){

treefile <- read.tree(paste0('Analysis/trees/inv',inv,'_snp_phy.min4.phy.treefile'))
tip_data <- data.frame(label=treefile$tip.label) %>%
  mutate(pop=substr(label,1,1))

inv_geno <- read.table(paste0('Analysis/chr',inv,'_inv_genotypes.txt'),
                       header=T)
colnames(inv_geno) <- c("label","geno","inv")
tip_data <- merge(inv_geno,tip_data)

treeplot <- ggtree(treefile,layout="equal_angle") %<+% tip_data
treeplot <- treeplot + geom_tippoint(size=1,mapping=aes(colour=factor(pop)))

png(paste0("Figures/snp_tree_inv",inv,".png"),res=300,width=6,height=6,units='in')
plot(treeplot)
dev.off()

}

treefile <- read.tree('Analysis/trees/noinv_snp_phy.min4.phy.treefile')
tip_data <- data.frame(label=treefile$tip.label) %>%
  mutate(pop=substr(label,1,1))

treeplot <- ggtree(treefile,layout="equal_angle") %<+% tip_data
treeplot <- treeplot + geom_tippoint(size=1,mapping=aes(colour=factor(pop)))

png("Figures/snp_tree_noinv.png",res=300,width=6,height=6,units='in')
plot(treeplot)
dev.off()
