################################################################################
#This R script reads the raw OTU table from the bioinformatic steps described 
#in the main text and supplementary methods of the paper: Briefly,
#demultiplexing with cutadapt, denoising and error modelling with DADA2, 
#filtering with ITSx, clustering with VSEARCH, accounting for oversplitting with 
#MUMU, and taxonomic annotation with SINTAX. 
################################################################################
#Read OTU table: 
OTU <- read.delim("data/OTU_table_raw.txt", header = TRUE)
#================================METADATA======================================#.
#Read sample metadata file containing the link between bioinformatic (S001-S00n)
#and the Identifier sample names on the form site_foresttype_substrate_running#_R#:
sample_metadata <- read_excel("data/sample_metadata.xlsx", sheet = 1)

#Read in mapping file (for substrate annotation):
mapping_df <- read_excel("data/sample_type_mapping.xlsx", sheet = 2)

#Add forest-type information to new column based on string presence of 'NN' or 'CC'
#in "ID":
sample_metadata <- sample_metadata %>%
  mutate(site = case_when(
    str_detect(ID, "CC") ~ "CC",
    str_detect(ID, "NN") ~ "NN",
    TRUE ~ NA_character_
  ))

#Add locality information to new columns based on the starting string letter of ID:
sample_metadata <- sample_metadata %>%
  mutate(loc = case_when(
    str_starts(ID, "S") ~ "SKO",
    str_starts(ID, "T") ~ "TRE",
    str_starts(ID, "B") ~ "BLA",
    TRUE ~ NA_character_
  ))

#Add the substrate information of each sample:
sample_metadata <- sample_metadata %>%
  mutate(
    Substrate = map_chr(ID, function(id) {
      matches <- str_detect(id, mapping_df$String)
      if (any(matches)) {
        mapping_df$Substrate[which.max(matches)]
      } else {
        NA
      }
    })
  )

#Create new column for substrate categories 
#[SOIL, GROUND VEGETATION, TREES, AERIAL-AQUATIC]:
sample_metadata$Category <- 
  with(sample_metadata, 
       ifelse(Substrate %in% c("Soil_litter", "Soil_organic", "Roots", "Fauna"), "SOIL", 
              ifelse(Substrate %in% c("Pschreberi_A", "Pschreberi_B", 
                                      "Hsplendens_A", "Hsplendens_B", 
                                      "Vmyrtillus_A", "Vmyrtillus_B", 
                                      "Afelxuosa_A", "Afelxuosa_B"), "GROUND VEGETATION", 
                     ifelse(Substrate %in% c("Cone", "Surface", "Bark", "Living_core", 
                                             "Needles", "Deadwood", "Fpinicola", "Tabietinum", 
                                             "Hphysodes", "Udasopoga"), "TREES",
                            ifelse(Substrate %in% c("Moose_drops"), "FECES",
                                   ifelse(Substrate %in% c("Pond", "Stream", "Aerial_spores"), 
                                          "AERIAL-AQUATIC", NA))))))

#=================================CURATION=====================================#
#This part of the script preform a series of clean-up and curation steps:

#Removes S193-S200 (contaminated samples)
#Removes non-fungal sequences.
#Removes Negatives, Positives, PCR replicates, NS_ samples (Non-sterilized)
#Filters samples with OTU Richness below 2
#Filters samples with Total_reads below minimum read treshold

#Start with filtering specific samples: 
# Identify samples to remove based on their IDs
samples_to_exclude <- sample_metadata %>%
  filter(grepl("neg", ID, ignore.case = TRUE) |
           grepl("mock_", ID, ignore.case = TRUE) |
           grepl("_REP", ID, ignore.case = TRUE) |
           grepl("NS_", ID, ignore.case = TRUE)) %>%
  pull(Sample)

# Combine samples to contaminants as IDs
contaminant_ids <- paste0("S", 193:200)
samples_to_exclude <- union(samples_to_exclude, contaminant_ids)

#Check how many samples are included in the set to be removed:
length(samples_to_exclude)

#Filter the OTU matrix, excluding samples defined above.
#In addition, removing OTUs that are not classified as Fungi:
curated_otu_data <- OTU %>%
  dplyr::select(-one_of(samples_to_exclude)) %>%
  filter(Kingdom == "Fungi")

#Remove the possible lab contaminant G. taxicola:
curated_otu_data <- curated_otu_data %>% filter(!Species == "Gloeoporus_taxicola")

#Removing ambiguous taxa (Tax_above_threshold == "") from SINTAX annotation:
curated_otu_data <-  curated_otu_data %>% filter(!Tax_above_threshold == "")

#Remove unwanted columns: "Centroid_mumu_curated", 
#"Tax_above_treshold", "multisubs_forestservice", "Strand", 
#"multisubs_forestservice_1f_representatives":
curated_otu_data <- 
  curated_otu_data %>% 
  dplyr::select(-c(Centroid_mumu_curated, Tax_above_threshold, 
                   multisubs_forestservice, Strand, 
                   multisubs_forestservice_1f_representatives))

#Manually remove all the occurences of host sequences in the respective substrates; 
#Tabietinum, Fpinicola, Hphysodes, Udasopoga:

#Get the samples ID's for each substrate:
samples_tabietinum <- sample_metadata %>% filter(Substrate == "Tabietinum") %>% pull(Sample)
samples_tabietinum <- samples_tabietinum[!samples_tabietinum %in% c("S700","S701","S702", "S405")]

samples_fpinicola <- sample_metadata %>% filter(Substrate == "Fpinicola") %>% pull(Sample)

samples_hphysodes <- sample_metadata %>% filter(Substrate == "Hphysodes") %>% pull(Sample)
samples_hphysodes <- samples_hphysodes[!samples_hphysodes %in% c("S271","S367","S463","S559","S655", "S751")]

samples_udaspoga <- sample_metadata %>% filter(Substrate == "Udasopoga") %>% pull(Sample)

sample_columns_pre <- grep("^S\\d+", names(curated_otu_data), value = TRUE)

#Set Host species occurences to 0 for each substrate:
curated_otu_data <- curated_otu_data %>%
  rowwise() %>%
  mutate(across(all_of(samples_tabietinum), ~ if_else(Species %in% c("Trichaptum_abietinum", "Trichaptum_fuscoviolaceum"), 0, .))) %>%
  ungroup()

curated_otu_data <- curated_otu_data %>%
  rowwise() %>%
  mutate(across(all_of(samples_fpinicola), ~ if_else(Species %in% "Fomitopsis_pinicola", 0, .))) %>%
  ungroup()

curated_otu_data <- curated_otu_data %>%
  rowwise() %>%
  mutate(across(all_of(samples_hphysodes), ~ if_else(Species %in% "Hypogymnia_physodes", 0, .))) %>%
  ungroup()

curated_otu_data <- curated_otu_data %>%
  rowwise() %>%
  mutate(across(all_of(samples_udaspoga), ~ if_else(Species %in% c("Usnea_dasopoga", "Usnea_intermedia"), 0, .))) %>%
  ungroup()
################################################################################

#Remove samples with low number reads and low OTU richness:
#Get sample column strings:
sample_columns_pre <- grep("^S\\d+", names(curated_otu_data), value = TRUE)

#Calculate total OTU counts for these sample columns
otu_per_sample <- specnumber(t(curated_otu_data[, sample_columns_pre]))

#Build df:
otu_per_sample_df <- data.frame(
  Sample = names(otu_per_sample),
  TotalOTU = otu_per_sample
)

#Samples with only 0 or 1 OTU:
single_otus <- otu_per_sample_df %>% arrange(TotalOTU) %>% head(20) %>% pull(Sample)

# Calculate total reads for these sample columns
reads_per_sample <- colSums(curated_otu_data[, sample_columns_pre], na.rm = TRUE)

# Build a df:
reads_per_sample_df <- data.frame(
  Sample = names(reads_per_sample),
  TotalReads = reads_per_sample
)

#Samples with below wanted minimum read count (for rarefaction):
low_read <- reads_per_sample_df %>% arrange(TotalReads) %>% head(59) %>% pull(Sample)

#Combine low read and low OTU count samples:
discard_low <- c(low_read, single_otus)

#Remove these samples from the OTU-matrix:
curated_otu_data <- curated_otu_data %>%
  dplyr::select(-one_of(discard_low))

#Verify the minimum read sample:
min(rowSums(t(curated_otu_data[,2:687])))
#Caluclate total reads after curation:
sum(rowSums(curated_otu_data[, 2:687]))

#Write curated OTU-table:
write_excel_csv(curated_otu_data, "~/Desktop/wd/curated_OTU_table.csv")
################################################################################
################################################################################
################################################################################
#================================RAREFACTION===================================#

#This part of the script performs a rarefaction procedure of the data using the
#package vegan.

#Read the curated OTU-table:
curated_otu_data <- read.csv("~/Desktop/wd/curated_OTU_table.csv")

#Get the sample column strings:
sample_columns_rar <- grep("^S\\d+", names(curated_otu_data), value = TRUE)

#Subset OTU matrix to only include Samples x OTUs:
otu_rar <- curated_otu_data[, c(sample_columns_rar, "OTUId"), drop = FALSE]
otu_rar <- as.data.frame(otu_rar)

#Maintain the OTUId as rownames instead of independent column:
rownames(otu_rar) <- otu_rar$OTUId

#Remove column: 
otu_rar <- otu_rar %>% dplyr::select(-OTUId)

# Transpose the matrix so that rows are samples and columns are OTUs:
S_rar <- specnumber(t(otu_rar)) # observed number of OTUs
raremax_rar <- min(rowSums(t(otu_rar))) # minimum read count (993)

#Perform rarefaction with rrarefy:
rarefied_data <- rrarefy(t(otu_rar), raremax_rar)
rarefied_data <- t(rarefied_data)
otu_rarified_df <- as.data.frame(rarefied_data)

sum(rowSums(otu_rarified_df[, 1:686]))

#Check OTU count distribution:
hist(specnumber(t(otu_rarified_df)))

#####################################################

#Calculate the rarefaction / accumulation curves for each substrate
#And plot using ggplot2. This is for Supplementary Fig 3. 
rarecurve_data <- rarecurve(t(otu_rar), step = 1000) 

################################################################################
#===========================Make Rarefied OTU table============================#
#Get OTUId as a column: 
otu_rarified_df$OTUId <- rownames(otu_rarified_df)

# Select relevant columns for merging in curated_otu_data:
curated_otu_data_selected <- curated_otu_data %>%
  dplyr::select(OTUId, Kingdom, Phylum, Class, Order, Family, Genus, Species)

#Merge only on OTUId, and ensure selected taxonomic columns are included
otu_rarified_df <- otu_rarified_df %>%
  left_join(curated_otu_data_selected, by = "OTUId")

#Pivot curated OTU data to a long format so Sample becomes a column
otu_rarified_long <- otu_rarified_df %>%
  pivot_longer(cols = -c(OTUId, Kingdom, Phylum, Class, Order, Family, Genus, Species), 
               names_to = "Sample", values_to = "Abundance")

# Join with sample metadata to enrich data with sample names
otu_rarified_long <- otu_rarified_long %>%
  left_join(sample_metadata, by = "Sample")

# Update the site variable for rows with Substrate "Pond" (is not dependent on 
#forest-type - water samples [pond, stream], only sampled once):
otu_rarified_long <- otu_rarified_long %>%
  mutate(site = ifelse(Substrate == "Pond" & site == "CC", "NN", site))

#Get strings of all Samples:
SampleNN <- otu_rarified_long %>% dplyr::distinct(Sample)

#NN metadata:
NN_meta <- sample_metadata %>% 
  mutate(site = ifelse(Substrate == "Pond" & site == "CC", "NN", site)) %>% 
  filter(Sample %in% pull(SampleNN, Sample) & site == "NN")

#Filter only NN samples
otu_rarified_df_NN <- otu_rarified_df %>%
  dplyr::select(OTUId, all_of(unique(NN_meta$Sample)))

# Merge only on OTUId, and ensure selected taxonomic columns are included
otu_rarified_df_NN <- otu_rarified_df_NN %>%
  left_join(curated_otu_data_selected, by = "OTUId")

#Remove redudant rows that equals zero:
otu_rarified_df_NN <- otu_rarified_df_NN[rowSums(otu_rarified_df_NN[,2:356]) != 0, ]

# Pivot curated OTU data to a long format so Sample becomes a column
otu_rarified_long_NN <- otu_rarified_df_NN %>%
  pivot_longer(cols = -c(OTUId, Kingdom, Phylum, Class, Order, Family, Genus, Species), 
               names_to = "Sample", values_to = "Abundance")

# Join with sample metadata to enrich data with sample names
otu_rarified_long_NN <- otu_rarified_long_NN %>%
  left_join(NN_meta, by = "Sample")

#All is NN:
otu_rarified_long_NN <- otu_rarified_long_NN %>% mutate(site = "NN")
NN_meta <- NN_meta %>% mutate(site = "NN")

################################################################################
#Accumulation curves per substrate plots. 
# Prepare the plotting data using map_dfr:
plot_data <- map_dfr(rarecurve_data, bind_rows) %>% 
  bind_cols(Sample = rownames(t(otu_rar)), .) %>% 
  pivot_longer(-Sample) %>% 
  drop_na() %>% 
  mutate(n_seqs = as.numeric(str_replace(name, "N", ""))) %>% 
  select(-name) %>% 
  left_join(., NN_meta, by = "Sample") %>% 
  filter(!Substrate == "NA") 

# Set the factor levels for Substrate based on final_order
plot_data$Substrate <- factor(plot_data$Substrate, levels = final_order)

# Generate plot accumulation curves per substrate:
ggplot(plot_data, aes(x = n_seqs, y = value, group = Sample, color = Substrate)) +
  geom_line() +
  facet_wrap(~Substrate, scales = "free", ncol = 4) +
  scale_color_manual(values = substrate_colors) +
  theme(legend.position = "none")
################################################################################
#Write metadata, OTU-table, and long format:
write_csv(NN_meta, "data/NN_metadata.csv")
write_csv(otu_rarified_df_NN, "data/NN_rarefied_OTU_table.csv")
write_csv(otu_rarified_long_NN, "data/NN_long_OTU.csv")
write.csv(curated_otu_data, "data/OTU_table_no_normalization.csv")

