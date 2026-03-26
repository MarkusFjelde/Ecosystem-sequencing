################################################################################
#This script contains the code used for creating Fig2d. It involves creating a
#new fasta file from the centroid VSEARCH fasta output. Here we generate the
#set of unique OTUs per substrate, maintaining only 1 representative sequence
#per OTUId per substrate. When the new fasta file is created, this is used as
#input to a standard blast search. The blast result is then read and the 
#percent identity distribution of each substrate is plotted with ggplot2. 
################################################################################:
#Reshape the OTU table into long format:
otu_niche <- otu_data %>% 
  filter(Abundance > 0) %>% 
  select(OTUId, Sample, Abundance, Substrate)

# Read the sequences from the centroid fasta file: 
fasta_file <- "~/data/Centroid_mumu_curated_vsearch.fas"
fasta_lines <- readLines(fasta_file)

# Create a named list to hold sequences by OTUId
otu_sequence_map <- setNames(vector("list", nrow(otu_niche)), otu_niche$OTUId)

# Populate the mapping of OTUId to sequence
for (i in seq(1, length(fasta_lines), by = 2)) {
  header <- fasta_lines[i]
  sequence <- fasta_lines[i + 1]
  otu_id <- sub(">", "", header)  # Strip the ">" from the header
  
  # Store the sequence in the list
  otu_sequence_map[[otu_id]] <- sequence
}

# Create a new fasta content while ensuring unique OTUId + Substrate pairs
new_fasta_lines <- c()

# Iterate through each unique OTUId and Substrate combination
for (row in 1:nrow(otu_niche)) {
  otu_id <- otu_niche$OTUId[row]
  substrate <- otu_niche$Substrate[row]
  
  # Get the corresponding sequence
  sequence <- otu_sequence_map[[otu_id]]
  
  # Create the new header
  new_header <- paste0(otu_id, "_", substrate)
  
  # Append to output fasta lines
  new_fasta_lines <- c(new_fasta_lines, paste0(">", new_header), sequence)
}

# Write the new fasta file [This file is used as an input to a 
#standard local blastn search against the UNITE database]:
writeLines(new_fasta_lines, "/data/input_fasta_with_headers.fasta")
################################################################################

# When the blast procedure finishes, 
#Read the blast results and curate the data into R friendly data frames: 
blast_results <- read.table("/data/blast_hits_substrates.txt", header = FALSE, sep = "\t")
colnames(blast_results) <- c("OTUId", "sseqid", "percent_identity", "query_coverage", 
                             "evalue", "bitscore", "length", "mismatch", "gapopen", 
                             "qstart", "qend", "sstart", "send")

#Split the OTUId into two new columns: OTUId and Substrate, only at the first "_":
blast_results <- blast_results %>%
  separate(OTUId, into = c("OTUId", "Substrate"), sep = "_", extra = "merge")

#Create a factor for Substrate variable: 
blast_results <- blast_results %>%
  mutate(Substrate = factor(Substrate, levels = sort(unique(Substrate))))

#Generate a boxplot with the distribution of percent identity blast hits
#for each substrate:
blast_results %>% 
  mutate(Substrate = factor(Substrate, levels = rev(final_order))) %>% 
  ggplot(aes(x = percent_identity, y = Substrate, fill = Substrate)) +
  geom_boxplot(outlier.shape = NA) +
  labs(x = "Percent Identity BLAST",
       y = "Substrate") +
  theme_gray() + 
  geom_vline(xintercept=95, lty = 2, lwd = 1.2, color = "gray50") +
  scale_fill_manual(values = substrate_colors) +
  theme(legend.position = "none") +
  theme(axis.text.x = element_blank(), axis.text.y = element_blank(), legend.position = "none") +
  labs(x = "", y = "")
