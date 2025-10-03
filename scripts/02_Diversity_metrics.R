################################################################################
#This script contains all the steps involved in creating Fig. 2 and 3 of the 
#manuscript expect from the BLAST identities (see 07_blast script).
#It generally handles the calculation of different types of ecological 
#diversity metrics using vegan. 
################################################################################
#Read the data: 
otu_data <- read.csv("~/data/NN_long_OTU.csv")
otu_data_sq <- read.csv("~/data/NN_rarefied_OTU_table.csv")

#Get the species column and make OTU table
sample_columns_div <- grep("^S\\d+", names(otu_data_sq), value = TRUE)

#Ensure to only keep Sample x OTU colmumns in matix:
otu_div <- otu_data_sq[, c(sample_columns_div, "OTUId"), drop = FALSE]

#Keep OTUId information as rownames:
rownames(otu_div) <- otu_div$OTUId

#Remove OTUId column
otu_div <- otu_div %>% dplyr::select(-OTUId)
#==============================DIVERSITY METRICS===============================#
#OTU richness:
S <- specnumber(t(otu_div))

#Simpson's Index 
simp <- vegan::diversity(t(otu_div), "simpson")

#Shannon Index
shan <- vegan::diversity(t(otu_div), "shannon")

#Pielou's Evenness
evenness <- shan/log(S)

#Extract sample names from S
sample_div <- names(S)  

#Annotate data with substrate type and CC/NN, substrate etc:
# Filter sample_names based on presence in sample_div
sample_div <- NN_meta %>%
  filter(Sample %in% sample_div)

# Combine diversity metrics into a df:
diversity_df <- data.frame(Sample = names(S),
                           SpeciesRichness = S,
                           Evennes = evenness)

# Merge with "mapping_df" to include metadata:
complete_diversity_df <- diversity_df %>%
  left_join(sample_div, by = "Sample")

#Need to check the correlation between richness and sequencing depth:
#Calculate the sequencing depths for each sample:
seq_depth <- colSums(curated_otu_data[,2:686])
seq_depth <- as.data.frame(seq_depth)
seq_depth$Sample <- rownames(seq_depth)

#Comnbine sequencing depth into the diversity metrics df:
complete_diversity_df <- complete_diversity_df %>%
  inner_join(., seq_depth, by = "Sample")

#Correlation test (depth), iterate for each variable,
#(See Supplementary Table 4):
cor.test(complete_diversity_df$SpeciesRichness, 
         complete_diversity_df$Evennes, method = "k")

# Pivot longer to create a tidy dataframe for plotting
complete_diversity_long <- complete_diversity_df %>%
  pivot_longer(cols = c(SpeciesRichness, Evennes),
               names_to = "DiversityMetric",
               values_to = "Value")

#Write the dataframe for analyses in script 05_differential abundance:
write_csv(complete_diversity_df, "~/Desktop/wd/data/complete_diversity_df.csv")

##Calculate the beta diversity for all sample comparisons 
#(in dissimilarity matrix)
#Convert OTU table to matrix, excluding OTUId column:
otu_matrix <- otu_div %>% as.matrix()

#Calculate Bray-Curtis dissimilarity matrix:
bray_curtis <- vegdist(t(otu_matrix), method = "bray")

#Convert dissimilarity matrix to dataframe:
bray_df <- as.data.frame(as.matrix(bray_curtis))

#Pivot dissimilarity matrix to long format:
bray_long <- bray_df %>%
  tibble::rownames_to_column(var = "Sample") %>%
  pivot_longer(cols = -Sample, names_to = "SampleID2", values_to = "BetaDiversity") %>%
  mutate(BetaDiversity = as.numeric(BetaDiversity)) 

#Ensure the correct column names:
correct_sample_id_col <- "Sample"  
correct_substrate_col <- "Substrate"

#Combine and merge metadata with beta diversity estimates 
#for comparisons within same substrate:
merged_data <- bray_long %>% 
  inner_join(NN_meta %>% select(SampleID = !!sym(correct_sample_id_col), Substrate), by = c("Sample" = "SampleID")) %>%
  inner_join(NN_meta %>% select(SampleID2 = !!sym(correct_sample_id_col), Substrate_2 = !!sym(correct_substrate_col)), by = c("SampleID2")) %>%
  filter(Substrate == Substrate_2) %>%
  select(Sample, SampleID2, BetaDiversity, Substrate)

#Calculate the mean of each metric: 
#Richness:
Mrich <- complete_diversity_long %>% filter(DiversityMetric == "SpeciesRichness") %>% 
  group_by(Substrate) %>% 
  summarise(meanrichness = mean(Value))

#Evenness:
Meven <- complete_diversity_long %>% filter(DiversityMetric == "Evennes") %>% 
  group_by(Substrate) %>% 
  summarise(meanevenness = mean(Value))

#Beta diversity:
Mbeta <- merged_data %>% group_by(Substrate) %>% 
  summarise(meanbeta = mean(BetaDiversity))

#Sequencing depth:
Mdepth <- complete_diversity_df %>% group_by(Substrate) %>% 
  summarise(meanDepth = mean(seq_depth))

#Create a dataframe with the mean values:
div_met_mean <- data.frame(
  Substrate = Mrich$Substrate,
  R = Mrich$meanrichness,
  E = Meven$meanevenness,
  B = Mbeta$meanbeta,
  D = Mdepth$meanDepth
)

#Test for Beta diversity correlations with the other variables:
#Iterate for each variable (See Supplementary Table 4).
cor.test(div_met_mean$E, div_met_mean$D, method = "k")

#Join with stats to get total OTUs etc:
mean_df <- 
  div_met_mean %>% left_join(stats_OTU, by = "Substrate") 

#Test for Total OTUs correlations with the other variables:
#Iterate for each variable (See Supplementary Table 4).
cor.test(mean_df$OTUs, mean_df$D, method = "k")

#=======================PLOTTING OF: DIVERSITY METRICS=========================#
#This section plots the distribution of OTU Richness, OTU Evenness, and 
#Beta diversity on a per substrate level: (For Fig. 2):
#Boxplot Richness:
OTUrichness <- complete_diversity_long %>% 
  filter(DiversityMetric == "SpeciesRichness") %>%
  mutate(Substrate = factor(Substrate, levels = rev(final_order))) %>% 
  ggplot(aes(x = Substrate, y = Value, fill = Substrate)) +
  geom_boxplot(alpha = 0.8) +
  theme_gray() +
  coord_flip() +
  scale_fill_manual(values = substrate_colors) +
  #facet_wrap(~DiversityMetric, scales = "free") +
  labs(x = "", y = "") +
  theme(axis.text.x = element_blank(), axis.text.y = element_blank(), legend.position = "none")

#Boxplot Evenness:
OTUevenness <- complete_diversity_long %>% 
  filter(DiversityMetric == "Evennes") %>%
  mutate(Substrate = factor(Substrate, levels = rev(final_order))) %>% 
  ggplot(aes(x = Substrate, y = Value, fill = Substrate)) +
  geom_boxplot(alpha = 0.8) +
  theme_gray() +
  coord_flip() +
  scale_fill_manual(values = substrate_colors) +
  #facet_wrap(~DiversityMetric, scales = "free") +
  labs(x = "", y = "") +
  theme(axis.text.x = element_blank(), axis.text.y = element_blank(), legend.position = "none")

#Boxplot beta diversity:
betadivplot <- merged_data %>% 
  filter(BetaDiversity > 0) %>%
  filter(Sample < SampleID2) %>% 
  mutate(Substrate = factor(Substrate, levels = rev(final_order))) %>% 
  ggplot(aes(x = Substrate, y = BetaDiversity, fill = Substrate)) +
  geom_boxplot(alpha = 0.8) +
  coord_flip() +
  theme_gray() +
  scale_fill_manual(values = substrate_colors) +
  theme(legend.position = "none") +
  labs(x = "", y = "") +
  theme(axis.text.x = element_blank(), axis.text.y = element_blank(), legend.position = "none")

#Arrange the three plots with patchwork:
OTUrichness + OTUevenness + betadivplot

################################################################################
#Calculate the total number of OTUs per substrate:
total_otus <- otu_data %>%
  filter(Abundance > 0) %>% 
  group_by(Substrate) %>%
  dplyr::summarize(OTUs = n_distinct(OTUId), .groups = 'drop')

#Calculate the  number of unique (exclusive) OTUs per substrate:
unique_per_substrate <- otu_data %>%
  filter(Abundance > 0) %>%
  distinct(OTUId, Substrate) %>%
  add_count(OTUId, name = "n_substrates") %>%
  filter(n_substrates == 1) %>%
  count(Substrate, name = "n_exclusive_otus")

#Calculate the  number of core OTUs per substrate:
#Using a desired treshold value:
thresh <- 0.33

core_otus <- otu_data %>%
  filter(Abundance > 0) %>%
  distinct(Substrate, Sample, OTUId) %>%                 # one row per presence
  group_by(Substrate) %>%
  mutate(n_samples = n_distinct(Sample)) %>%             # total samples per substrate
  count(Substrate, OTUId, n_samples, name = "n_present") %>%  # samples where OTU is present
  filter(n_present >= ceiling(thresh * n_samples)) %>%   # core criterion
  count(Substrate, name = "Counts") %>%
  ungroup()

#Cobmine the descriptives into a dataframe:
s_OTU <- total_otus %>% 
  left_join(unique_per_substrate, by = "Substrate") %>% 
  left_join(core_otus, by = "Substrate") %>% 
  mutate(coreOTU = Counts, uniqeOTU = n_exclusive_otus) %>% 
  select(-c(n_exclusive_otus,Counts)) %>% 
  mutate(p_core = coreOTU/OTUs, p_unique = uniqeOTU/OTUs)

#Then plot these (For Fig 2.e-g).
s_OTU %>% 
  select(Substrate, OTUs, p_unique, p_core) %>% 
  pivot_longer(cols = c(OTUs, p_unique, p_core), names_to = "metric", values_to = "value") %>%
  mutate(Substrate = factor(Substrate, levels = rev(final_order))) %>% 
  ggplot(aes(x = Substrate, y = value, color = Substrate)) +
  geom_point(size = 5, alpha = 0.8) +
  geom_segment(aes(xend=Substrate, yend=0)) +
  scale_color_manual(values = substrate_colors) +
  facet_wrap(~metric, scales = "free") + 
  theme_gray() +
  labs(y = "", x = "") +
  theme(legend.position = "none", axis.text.y=element_blank()) +
  coord_flip()

################################################################################
#The last section of this script calculates and plots the relative abundances 
#for fungal phyla and fungal classes on a per substrate level (For Fig. 3).

###Phylum level###
#Calculate relative abundance and categorize low-abundance phyla as "Other":
taxonomic_summary <- otu_data %>%
  group_by( Substrate, Phylum) %>%
  summarize(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
  ungroup() %>%
  group_by(Substrate) %>%
  mutate(RelativeAbundance = TotalAbundance / sum(TotalAbundance)) %>%
  ungroup()

#Define threshold for low abundance (phylum):
threshold <- 0.0095

#Modify the phylum names and aggregate low-abundance categories:
taxonomic_summary <- taxonomic_summary %>%
  mutate(Phylum = ifelse(RelativeAbundance < threshold, "Other", Phylum)) %>%
  group_by(Substrate, Phylum) %>%
  summarize(RelativeAbundance = sum(RelativeAbundance))


#Plot with aggregated "Other" category
a <- taxonomic_summary %>% 
  mutate(Substrate = factor(Substrate, levels = rev(final_order)),
         Phylum = factor(Phylum, levels = phylum_order)) %>%
  ggplot(aes(x = Substrate, y = RelativeAbundance, fill = Phylum)) +
  geom_bar(stat = "identity") +
  theme_gray() +
  scale_fill_manual(values = phylum_colors) +
  theme(axis.text.x = element_blank(), axis.text.y = element_blank(), legend.position = "none") +
  labs(x = "", y = "") +
  coord_flip()

###Class level:###
#Class composition:
taxonomic_summary <- otu_rarified_long_NN %>%
  group_by(Substrate, Class) %>%
  # Change specific Class values
  mutate(Class = ifelse(Class %in% c("GS26", "GS14","GS37", "GS27", "GS25", "GS18", 
                                     "GS01_phy_Incertae_sedis_cls_Incertae_sedis",
                                     "Pezizomycotina_cls_Incertae_sedis", 
                                     "Chytridiomycota_cls_Incertae_sedis",
                                     "Rozellomycotina_cls_Incertae_sedis", 
                                     "Aphelidiomycota_cls_Incertae_sedis",
                                     "Mortierellomycota_cls_Incertae_sedis",
                                     "Olpidiomycota_cls_Incertae_sedis",
                                     "Mucoromycota_cls_Incertae_sedis",
                                     "Glomeromycota_cls_Incertae_sedis",
                                     "Rozellomycota_cls_Incertae_sedis",
                                     "Basidiomycota_cls_Incertae_sedis",
                                     "Ascomycota_cls_Incertae_sedis",
                                     "Fungi_cls_Incertae_sedis"),
                        "Unclassified", Class)) %>%
  ungroup() %>%  # Ungroup to not carry the grouping into further operations
  group_by(Substrate, Class) %>%  # Group again by Substrate and mutated Class
  summarize(TotalAbundance = sum(Abundance, na.rm = TRUE), .groups = 'drop') %>%  # Summarize Total Abundance
  group_by(Substrate) %>%  # Group by Substrate for next calculation
  mutate(RelativeAbundance = TotalAbundance / sum(TotalAbundance))  # Calculate Relative Abundance

#Define threshold for low abundance (class):
threshold <- 0.05

# Modify the phylum names and aggregate low-abundance categories
taxonomic_summary <- taxonomic_summary %>%
  mutate(Class = ifelse(RelativeAbundance < threshold, "Other", Class)) %>%
  group_by(Substrate, Class) %>%
  summarize(RelativeAbundance = sum(RelativeAbundance))

b <- taxonomic_summary %>% 
  drop_na() %>% 
  mutate(Substrate = factor(Substrate, levels = rev(final_order)),
         Class = factor(Class, levels = class_order)) %>%  # Set Class order
  ggplot(aes(x = Substrate, y = RelativeAbundance, fill = Class)) +
  geom_bar(stat = "identity") +
  theme_gray() +
  scale_fill_manual(values = class_colors) +  # Use the custom colors
  theme(axis.text.x = element_blank(), 
        axis.text.y = element_blank(), legend.position = "none") + 
  labs(x = "", y = "") +
  coord_flip() 

#Arrange plots:
a + b