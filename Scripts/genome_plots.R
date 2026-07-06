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
