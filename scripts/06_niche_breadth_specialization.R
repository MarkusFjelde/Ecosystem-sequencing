################################################################################
#This script (1) performs niche breadth analyses using the R package MicroNiche
#These analyses are performed on two different data sets (i) all OTUs, and
#(ii) across-site OTUs (OTUs present in all three sites). 
#and (2) performs generalized linear mixed models (with glmmTMB) for 
#modelling "ecological specialization", and #The code within this script is 
#used to generate Fig. 5 (Main) and Supplementary Fig. 7-8. In addition, multiple 
#summaries are produced: number of singleton OTUs, frequency distributions of
#number of OTUs per substrate, ranked OTUs against number of substrates, heat maps
#of shared OTUs across substrate categories for (i) and (ii), as well as 
#the two different categorical definitions of specialists and generalists (see Methods).
#Lastly,(3) we preform a random allocation of substrate categories to OTUs, and 
#calculate Bn under a this null model. We compare this against the observed Bn
#values for data sets (i) and (ii), and test if the proportion of "strict"
#specialists differ (proportion Bn = 0). 
################################################################################
#Read the data: 
NN_meta <- read.csv("/data/NN_metadata.csv")
otu_data <- read.csv("data/NN_long_OTU.csv")
otu_data_sq <- read.csv("data/NN_rarefied_OTU_table.csv")
otu_tax <- read.csv("data/OTU_table_no_normalization.csv")

#Separate rownames to keep OTUId:
rownames(otu_data_sq) <- otu_data_sq$OTUId

#Filter the needed variables from metadata:
glmm_meta <- NN_meta %>% select(Sample, Category, Substrate)

#Prepare the data for long format Count-based for GLMMs:
otu_long <- otu_data_sq[, 2:356] %>% # Exclude OTUId from the numerical data
  rownames_to_column("OTUId") %>%
  pivot_longer(-OTUId, names_to = "Sample", values_to = "Abundance") %>% # Pivoting to long format
  mutate(Presence = ifelse(Abundance > 0, 1, 0))

#Join with metadata: 
otu_long <- otu_long %>%
  left_join(glmm_meta, by = "Sample")

#Group data by substrate, category, OTUId to get a formatted version summarizing
#number of counts in the specified groups:
otu_summary <- otu_long %>%
  group_by(Category, Substrate, OTUId) %>%
  summarise(Count = sum(Presence)) %>%
  ungroup() %>% 
  mutate(Category = recode(Category,
                           `ENVIRONMENT` = "AERIAL-AQUATIC",
                           Feaces = "FECES")) 

#Set as variables to factor:
otu_summary$Category <- as.factor(otu_summary$Category)
otu_summary$Substrate <- as.factor(otu_summary$Substrate)

#Get taxonomy from annotated OTU-table: 
tax_glmm <- otu_data_sq %>% select(OTUId, Phylum, Species)

#Final join to include phylum level taxonomy for OTUs:
otu_summary <- otu_summary %>%
  inner_join(tax_glmm, by = "OTUId")

#Below we prepare OTU table's excluding singleton OTUs:
#Fetch singleton OTUId's:
singleton_OTUs <- otu_total_abund %>% filter(total_abundance == 1) %>% pull(OTUId)

#Identify non-singleton OTUs
non_singletons <- otu_data %>%
  group_by(OTUId) %>%
  summarise(total_abundance = sum(Abundance), .groups = "drop") %>%
  filter(total_abundance > 1)

#Keep only non-singletons
otu_data_ns <- otu_data %>%
  semi_join(non_singletons, by = "OTUId")

#Create long format excluding taxonomy: 
otu_sample <- otu_data %>%
  group_by(OTUId, Sample) %>%
  summarise(
    Abundance = sum(Abundance),
    Substrate = first(Substrate),
    loc = first(loc),
    .groups = "drop"
  )

#Make dataframe of OTUId and total abundance:
otu_total_abund <- otu_sample %>%
  group_by(OTUId) %>%
  summarise(total_abundance = sum(Abundance), .groups = "drop")
################################################################################
#Prepare data and run levins.Bn to calculate each OTUs niche breadth proxy:
# Create a vector for substrate identification of samples: s
niche_meta <- NN_meta %>% select(Sample, Substrate, loc, Category)

#Only OTU table:
niche_otu <- otu_data_sq %>%
  select(-c(Kingdom, Phylum, Class, Order, Family, Genus, Species))

#Sample columns from OTU table:
sample_columns <- grep("^S\\d+", names(otu_data_sq), value = TRUE)

#Calculate total abundance per OTU across all samples:
otu_totals <- niche_otu %>%
  mutate(total_abundance = rowSums(across(all_of(sample_cols)), na.rm = TRUE))

#Keep OTUs with total abundance > 10:
keep_ids_100 <- otu_totals %>%
  filter(total_abundance > 10) %>%
  pull(OTUId)

#Subset OTU table:
niche_otu <- niche_otu %>%
  filter(OTUId %in% keep_ids_100)

#Remove singletons:
niche_otu <- niche_otu %>% filter(!OTUId %in% singleton_OTUs)

# Make sure sampleInfo matches the sample column order:
niche_meta <- NN_meta %>%
  filter(Sample %in% sample_cols) %>%
  select(Sample, Substrate, loc, Category)

#Match sample columns, ensure correct order:
niche_meta <- niche_meta[match(sample_cols, niche_meta$Sample), ]
stopifnot(all(niche_meta$Sample == sample_cols))

#Sample info rel to substrate:
sampleInfo <- niche_meta$Substrate

#Run levins.Bn with MicroNiche, R = 5 and default settings: 
levinsB_dat <- levins.Bn(niche_otu, R = length(unique(sampleInfo)), sampleInfo, q = 1.65)

#Plot histogram of Bn values:
levinsB_dat %>% filter(Below.LOQ == "N") %>% ggplot(aes(x = Bn)) + geom_histogram(bins = 50) 

################################################################################
#Here we expand on the Levin´s Bn dataframe to include more descriptive niche
#related stats:

#Calculate the sum of occurrences for each OTU across all samples
otu_sum <- rowSums(niche_otu[,2:355])

occ_otu <- rowSums(ifelse(niche_otu[, 2:355] > 0, 1, 0))

# Convert the sum to a data frame
otu_sum_df <- data.frame(OTUId = niche_otu$OTUId, 
                         Abundance = otu_sum, 
                         Occurence = occ_otu)

#Maniupluate the OTUId column of the levins.Bn resulting dataframe:
levinsB_dat$OTUId <- rownames(levinsB_dat)

#Merging the sums of Occurence and Abundance into levins BN df:
niche_stats <- left_join(levinsB_dat, otu_sum_df, by = "OTUId")

#Count unique substrates for each OTUId
otu_counts <- otu_data %>%
  group_by(OTUId) %>%
  filter(Abundance > 0) %>% 
  summarise(n_substrates = n_distinct(Substrate), .groups = 'drop') 

#Count unique substrate categories for each OTUId:
otu_cats <- otu_data %>%
  group_by(OTUId) %>%
  filter(Abundance > 0) %>% 
  summarise(n_cats = n_distinct(Category), .groups = 'drop')

#Combine the substrate counts into niche_stats data: 
niche_stats <- niche_stats %>%
  left_join(otu_counts, by = "OTUId")

#Combine the category counts into niche_stats data: 
niche_stats <- niche_stats %>%
  left_join(otu_cats, by = "OTUId")

#Convert to tibble: 
niche_stats <- as_tibble(niche_stats) 

################################################################################
#Here we rerun niche breadth analysis for OTUs present across all sites. 
#Create a new dataframe consisting of only the OTUs occuring across all three 
#sites / localities:
otus_all_locs <- otu_data %>%
  filter(Abundance > 1) %>%              # presence only
  distinct(OTUId, loc) %>%               # unique OTU × locality
  count(OTUId, name = "n_locs") %>%
  filter(n_locs == 3)   

#vector of OTU IDs to keep
keep_ids <- otus_all_locs$OTUId

#subset rows by OTUId (rownames)
niche_otu_all3 <- niche_otu %>% filter(OTUId %in% keep_ids)

#identify numeric sample columns (everything except OTUId)
sample_cols <- setdiff(names(niche_otu_all3), "OTUId")

#compute colSums only on numeric sample columns
keep_samples <- colSums(niche_otu_all3[, sample_cols]) > 0

# subset OTU table columns: keep OTUId + nonzero samples
niche_otu_all3 <- niche_otu_all3 %>%
  select(OTUId, all_of(sample_cols[keep_samples]))

# subset sampleInfo in the same way (must align to the OTU table columns)
sampleInfo_all3 <- sampleInfo[keep_samples]

#re-run Levins for across-site OTUs:
levinsB_all3 <- levins.Bn(niche_otu_all3, R = length(unique(sampleInfo_all3)), sampleInfo_all3, q = 1.65)

#Make histogram of Bn values:
levinsB_all3 %>% filter(Below.LOQ == "N") %>% ggplot(aes(x = Bn)) + geom_histogram(bins = 50)
################################################################################
################################################################################
#Here we fit the GLMM models, first with NB (negative binomial link), then 
#poisson, and compare. OTU counts modeled by substrate category, 
#with random effects on OTUId: 
fit_ziS <- glmmTMB(Count ~ Category + (1 | OTUId),
                   zi=~1,
                   family=nbinom1,
                   data=otu_summary)

#Update model to family poisson:
fit_p <- update(fit_ziS, family = poisson)

#Compare AIC/BIC scores:
AIC(fit_ziS, fit_p); BIC(fit_ziS, fit_p)

#summary table for GLMMs:
summary(fit_ziS); summary(fit_p)

#Model diagnostics:
resid_Zi <- simulateResiduals(fit_ziS, quantreg=T, n = 500)
plot(resid_Zi)

resid_p <- simulateResiduals(fit_p, quantreg=T, n = 500)
plot(resid_p)

#Testing outliers with type bootstrap:
testOutliers(fit_ziS, type = 'bootstrap')

#re-run testOutliers with type = 'bootstrap':
testDispersion(fit_ziS)

#Residuals for predictor levels:
plotResiduals(fit_ziS, form = otu_summary$Category)

#We use ggpredict to calculate model predictions and plot to see coefficient 
#estimates for all groups (circumventing reference level):
#plot coefficient plot for fixed effects
pred_Zi <- ggpredict(fit_ziS, terms = "Category", bias_correction = TRUE)

#get correct order:
pred_Zi$x <- factor(pred_Zi$x, levels = c("SOIL", "GROUND VEGETATION", "TREES", "AERIAL-AQUATIC", "FECES"))

ggplot(pred_Zi, aes(x = x, y = predicted, color = x)) +
  geom_point(size = 5, alpha = 0.8) +
  geom_errorbar(aes(ymin = conf.low, ymax = conf.high, color = x), alpha = .8, width=.2) +
  theme_bw() +
  scale_color_manual(values = category_colors) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
################################################################################
################################################################################
#In this next section of the script we define generalists and specialists in 
#a simple categorical manner using unweighted counts of occurences in either
#specialists (less than or equal to 5 substratas), and generalists the 
#opposite.
################################################################################

#Generalists categorical definition:
generalists_res <- niche_stats %>%
  filter(n_substrates > 5) %>%
  pull(OTUId)
#---------------------#
#---------------------#

#Specialists categorical definition: 
specialists_res <- niche_stats %>%
  filter(n_substrates <= 5) %>%
  pull(OTUId)
#---------------------#
#---------------------#

#per-Substrate summaries (read abundance specialists (spec_reads) total OTUs (n_spec) 
#speciailsts, total reads (total_reads), total OTUs (n_present), proportion of 
#specialists (prop_spec).

summ_sub <- otu_data %>%
  group_by(Substrate, Category) %>%
  summarise(
    total_reads = sum(Abundance, na.rm = TRUE),
    spec_reads  = sum(Abundance[OTUId %in% specialists_res], na.rm = TRUE),
    n_present   = n_distinct(OTUId[Abundance > 0]),
    n_spec      = n_distinct(OTUId[Abundance > 0 & OTUId %in% specialists_res]),
    .groups = "drop"
  ) %>%
  mutate(
    prop_spec = if_else(total_reads > 0, spec_reads / total_reads, NA_real_)
  )

#Order the factor variable "Substrates" into correct order:
summ_sub$Substrate <- if (exists("final_order")) {
  factor(summ_sub$Substrate, levels = rev(final_order))
} else {
  fct_reorder(summ_sub$Substrate, summ_sub$prop_spec, .desc = FALSE)
}
#---------------------#

#Create lollipop plots of specialists
#Relative read abundance of OTU specialists:
p_reads <- ggplot(summ_sub, aes(y = Substrate, color = Substrate)) +
  geom_segment(aes(x = 0, xend = prop_spec, yend = Substrate), linewidth = 0.8) +
  geom_point(aes(x = prop_spec), size = 4) +
  scale_color_manual(values = substrate_colors) +
  coord_cartesian(xlim = c(0, 1.05)) +
  labs(x = NULL, y = NULL) +
  theme(legend.position = "none")
#---------------------#

#Create lollipop plots of proportion of specialist OTUs:
#(n_spec / n_present)
p_ratio <- ggplot(summ_sub, aes(y = Substrate, color = Substrate)) +
  geom_segment(aes(x = 0, xend = (n_spec/n_present), yend = Substrate), linewidth = 0.8) +
  geom_point(aes(x = (n_spec/n_present), size = 4)) +
  scale_color_manual(values = substrate_colors) +
  coord_cartesian(xlim = c(0, 1.05)) +
  labs(x = NULL, y = NULL) +
  theme(legend.position = "none")
#---------------------#

#Combine plots used for Fig 5c, d: 
p_ratio + p_reads
#---------------------#
#Caclulate the per-sample specialist proportion in each susbstrate category:
sample_spec_cat <- otu_data %>%
  filter(Abundance > 0) %>%
  group_by(Sample, Category) %>%
  summarise(
    n_present = n_distinct(OTUId),
    n_spec = n_distinct(OTUId[OTUId %in% specialists_res]),
    prop_spec = n_spec / n_present,
    .groups = "drop"
  )

#Plot the boxplot of sample based proportions of specialists OTUs per 
#category:
sample_spec_cat %>% 
  mutate(Category = factor(Category, levels = rev(names(category_colors)))) %>%
  ggplot(aes(x = Category, y = prop_spec, color = Category)) +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1.2) +
  scale_color_manual(values = category_colors) +
  coord_flip() +
  labs(x = NULL, y = "Per-sample proportion of specialist OTUs") +
  theme(legend.position = "none")
#---------------------#
#---------------------#


#Here we visualize the patchiness of top generalists and specialists:
#Fetch top 1% most widespread OTUs
#top_generalists <- niche_stats %>%
#  top_n(0.02 * n(), n_substrates) %>%
#  pull(OTUId)

#Define reliable generalists: 
top_generalists <- 
  c("Mycena_galopus", 
    "Mycena_metata", 
    "Malassezia_restricta",
    "Cladosporium_herbarum", 
    "Hypogymnia_physodes")

top_species <- otu_data %>%
  filter(Species %in% top_generalists) %>%
  group_by(Species) %>%
  summarise(tot_ab = sum(Abundance), .groups = "drop") %>%
  slice_max(tot_ab, n = 40) %>%
  pull(Species)

top_gen_plot <- otu_data %>%
  filter(Species %in% top_species) %>%
  group_by(Species, Substrate) %>%
  summarise(tot_ab = sum(Abundance), .groups = "drop") %>%
  mutate(Substrate = factor(Substrate, levels = rev(final_order)))

gen_dot <- ggplot(top_gen_plot, aes(x = Species, y = Substrate, size = tot_ab)) +
  geom_point(data = subset(top_gen_plot, tot_ab < 100), alpha = 0.2, color = "black") +
  geom_point(data = subset(top_gen_plot, tot_ab > 100), alpha = 0.8, color = "black") +
  labs(x = NULL, y = NULL, size = "Total abundance") +
  theme_gray(base_size = 8) +
  theme(
    #legend.position = "none",
    #axis.text.x = element_blank(), axis.text.y = element_blank()
  )

#Specialists
#Fetch most abundant specialists:
#top_specialists <- niche_stats %>%
#  filter(n_substrates <= 2) %>%   # or <=3 depending on your threshold
#  slice_max(Abundance, n = 5) %>%
#  pull(OTUId)

#Define reliable specialists:
top_specialists <- 
  c("Cystostereum_murrayi", 
    "Naohidemyces_vaccinii", 
    "Uromyces_dactylidis",
    "Tremella_dirinariae", 
    "Dermea_piceina")

top_spec_species <- otu_data %>%
  filter(Species %in% top_specialists) %>%
  group_by(Species) %>%
  summarise(tot_ab = sum(Abundance), .groups = "drop") %>%
  slice_max(tot_ab, n = 100) %>%
  pull(Species)

top_spec_plot <- otu_data %>%
  filter(Species %in% top_spec_species) %>%
  group_by(Species, Substrate) %>%
  summarise(tot_ab = sum(Abundance), .groups = "drop") %>%
  mutate(Substrate = factor(Substrate, levels = rev(final_order)))

spec_dot <- ggplot(top_spec_plot, aes(x = Species, y = Substrate, size = tot_ab)) +
  geom_point(data = subset(top_spec_plot, tot_ab < 100), alpha = 0.2, color = "gray") +
  geom_point(data = subset(top_spec_plot, tot_ab > 100), alpha = 0.8, color = "black") +
  labs(x = NULL, y = NULL, size = "Total abundance") +
  theme_gray(base_size = 8) +
  theme(
    #legend.position = "none",
    #axis.text.x = element_blank(), axis.text.y = element_blank()
  )
#---------------------#
gen_dot + spec_dot
#---------------------#

################################################################################
#In this section we generate summaries of number of and proportions generalist vs.
#specialists at the substrate level. Used for Fig. 5c-d.
#per-Substrate summaries (read abundance specialists (spec_reads) total OTUs (n_spec) 
#speciailsts, total reads (total_reads), total OTUs (n_present), proportion of 
#specialists (prop_spec).

summ_sub <- otu_data %>%
  group_by(Substrate, Category) %>%
  summarise(
    total_reads = sum(Abundance, na.rm = TRUE),
    spec_reads  = sum(Abundance[OTUId %in% specialists_res], na.rm = TRUE),
    n_present   = n_distinct(OTUId[Abundance > 0]),
    n_spec      = n_distinct(OTUId[Abundance > 0 & OTUId %in% specialists_res]),
    .groups = "drop"
  ) %>%
  mutate(
    prop_spec = if_else(total_reads > 0, spec_reads / total_reads, NA_real_)
  )

#Order the factor variable "Substrates" into correct order:
summ_sub$Substrate <- if (exists("final_order")) {
  factor(summ_sub$Substrate, levels = rev(final_order))
} else {
  fct_reorder(summ_sub$Substrate, summ_sub$prop_spec, .desc = FALSE)
}

#---------------------#
#Create lollipop plots of restrictive specialists
#Relative read abundance of specialists:
p_reads <- ggplot(summ_sub, aes(y = Substrate, color = Substrate)) +
  geom_segment(aes(x = 0, xend = prop_spec, yend = Substrate), linewidth = 0.8) +
  geom_point(aes(x = prop_spec), size = 4) +
  scale_color_manual(values = substrate_colors) +
  coord_cartesian(xlim = c(0, 1.05)) +
  labs(x = "", y ="") +
  theme(legend.position = "none", axis.text.x = element_blank(), axis.text.y = element_blank())
#---------------------#

##Create lollipop plots of relative read abundance of specialists (category):
p_reads_c <- ggplot(summ_sub, aes(y = Category, color = Category)) +
  geom_segment(aes(x = 0, xend = prop_spec, yend = Category), linewidth = 0.8) +
  geom_point(aes(x = prop_spec), size = 4) +
  scale_color_manual(values = category_colors) +
  coord_cartesian(xlim = c(0, 1.05)) +
  labs(x = "", y ="") +
  theme(legend.position = "none", axis.text.x = element_blank(), axis.text.y = element_blank())
#---------------------#

#Create lollipop plots of proportion of specialist OTUs:
#(n_spec / n_present)
p_ratio <- ggplot(summ_sub, aes(y = Substrate, color = Substrate)) +
  geom_segment(aes(x = 0, xend = (n_spec/n_present), yend = Substrate), linewidth = 0.8) +
  geom_point(aes(x = (n_spec/n_present), size = 4)) +
  scale_color_manual(values = substrate_colors) +
  coord_cartesian(xlim = c(0, 1.05)) +
  labs(x = "", y ="") +
  theme(legend.position = "none", axis.text.x = element_blank(), axis.text.y = element_blank())
#---------------------#

##Create lollipop plots of proportion of specialist OTUs (category):
p_ratio_c <- ggplot(summ_sub, aes(y = Category, color = Category)) +
  geom_segment(aes(x = 0, xend = (n_spec/n_present), yend = Category), linewidth = 0.8) +
  geom_point(aes(x = (n_spec/n_present), size = 4)) +
  scale_color_manual(values = category_colors) +
  coord_cartesian(xlim = c(0, 1.05)) +
  labs(x = "", y ="") +
  theme(legend.position = "none", axis.text.x = element_blank(), axis.text.y = element_blank())
#---------------------#

#Combine plots used for Fig 5c, d: 
p_ratio + p_reads

#Combine plots used for Supplementary Fig 7a, b (not quite): 
p_ratio_c + p_reads_c

################################################################################
#In this next part of the script we create the plot for Fig. 5A. Here, we exclude
#singleton OTUs and rank each OTU based on the number of substrates they occur in.
################################################################################

#Here we rank each OTU based on how many substrates they occur in:
otu_niche <- otu_data_ns %>%
  filter(Abundance > 0) %>%
  group_by(OTUId) %>%
  summarise(n_substrates = n_distinct(Substrate), .groups = "drop") %>%
  arrange(desc(n_substrates)) %>%
  mutate(rank = row_number())

#Create the descending (inverse cumulative) plot for ranked OTUs against 
#n substrates. 
ggplot(otu_niche, aes(x = rank, y = n_substrates)) +
  geom_line(linewidth = 1) +
  geom_hline(yintercept = 5, linetype = "dashed") +
  labs(x = "OTUs ranked by niche breadth",
       y = "Number of substrates per OTU") +
  coord_flip()

################################################################################
################################################################################
#The last part of the script performs a simple Monte Carlo null model testing, where
#substrate identity is randomly allocated while OTU abundances and site affinity
#is retained. The test is performed on both the full data set and the data set
#restricted to OTUs occurring across all three sites.

#Create OTU-matric with all samples:
otu_mat <- otu_data_sq %>%
  select(OTUId, all_of(sample_columns)) %>%
  tibble::column_to_rownames("OTUId") %>%
  as.matrix()

#Fetch relevant metadata: Sample ID, locality, and substrate category:
meta_df <- NN_meta %>%
  filter(Sample %in% colnames(otu_mat)) %>%
  select(Sample, loc, Substrate)

#Make sure metadata order matches matrix columns
meta_df <- meta_df[match(colnames(otu_mat), meta_df$Sample), ]
stopifnot(all(meta_df$Sample == colnames(otu_mat)))

#Function for performing calculation of levin's Bn metric:
calc_bn_from_categories <- function(mat, category_vec) {
  cats <- unique(category_vec)
  
  #Collapse sample-level abundances to category-level 
  #Sum abundances across all samples belonging to specific category
  cat_abund <- sapply(cats, function(cat) {
    cols <- which(category_vec == cat)
    rowSums(mat[, cols, drop = FALSE])
  })
  
  #Remove OTUs with zero total abundance across all categories
  row_tot <- rowSums(cat_abund)
  keep <- row_tot > 0
  cat_abund <- cat_abund[keep, , drop = FALSE]
  row_tot <- row_tot[keep]
  
  #Convert abundances to proportions within each OTU
  #(relative distribution of each OTU across categories)
  p <- cat_abund / row_tot
  #Calculate Levins' niche breadth
  B <- 1 / rowSums(p^2)
  
  #Standardize niche breadth to range [0, 1]
  #Bn = (B - 1) / (S - 1), where S = number of categories
  S_total <- ncol(cat_abund)
  Bn <- (B - 1) / (S_total - 1)
  
  #Dataframe linking OTUId with Bn values
  data.frame(
    OTUId = rownames(cat_abund),
    Bn = Bn
  )
}

#Calculate the observed Bn values for all OTUs in the full data set:
obs_bn_full <- calc_bn_from_categories(otu_mat, meta_df$Substrate)

#Filter OTU-table to get only across-site OTUs within the matrix:
otu_mat_all3 <- otu_mat[rownames(otu_mat) %in% otus_all_locs$OTUId, , drop = FALSE]

#Calculate observed Bn values for OTUs present across all three sites:
obs_bn_all3 <- calc_bn_from_categories(otu_mat_all3, meta_df$Substrate)

#Function for shuffling categories:
permute_categories_within_site <- function(meta_df) {
  meta_df %>%
    group_by(loc) %>%
    mutate(Category_perm = sample(Substrate, size = n(), replace = FALSE)) %>%
    ungroup() %>%
    pull(Category_perm)
}

#Set seed and define number of permutations:
set.seed(1)
nsim <- 999

#Simulate the null for full data set:
sim_bn_full <- replicate(nsim, {
  cat_perm <- permute_categories_within_site(meta_df)
  calc_bn_from_categories(otu_mat, cat_perm)$Bn
}, simplify = FALSE)

#Simulate the null for restricted data set:
sim_bn_all3 <- replicate(nsim, {
  cat_perm <- permute_categories_within_site(meta_df)
  calc_bn_from_categories(otu_mat_all3, cat_perm)$Bn
}, simplify = FALSE)

#Make dataframe containing simulated Bn values under null model as well as 
#observed Bn values.
df_bn_plot <- bind_rows(
  #All OTUs
  data.frame(Bn = obs_bn_full$Bn,
             Type = "Observed",
             Dataset = "All OTUs"),
  data.frame(Bn = unlist(sim_bn_full),
             Type = "Null",
             Dataset = "All OTUs"),
  
  #Across-site OTUs
  data.frame(Bn = obs_bn_all3$Bn,
             Type = "Observed",
             Dataset = "Across-site OTUs"),
  data.frame(Bn = unlist(sim_bn_all3),
             Type = "Null",
             Dataset = "Across-site OTUs")
)

#Normalize sample sizes between null and observed:
set.seed(1)

null_sample <- df_bn_plot %>%
  filter(Type == "Null") %>%
  sample_n(size = sum(df_bn_plot$Type == "Observed"))

df_plot_bal <- bind_rows(
  df_bn_plot %>% filter(Type == "Observed"),
  null_sample
)

#Generate density plots for the two data sets displaying null-model
#distributions and the observed distribution.
ggplot(df_plot_bal, aes(x = Bn, color = Type)) +
  geom_density(alpha = 0.25, linewidth = 0.8, adjust = 5) +
  facet_wrap(~Dataset, nrow = 1, scales = "free") +
  labs(x = "Levins' niche breadth (Bn)",
       y = "Density") +
  scale_color_manual(values = c(paircols[1], paircols[5]))
#==============================================================================#
#(i) Full data (All OTUs):
#Caluculate the observed mean of levin's Bn = 0. These are the
#"strict" specialists.
prop_obs_full <- mean(obs_bn_full$Bn == 0, na.rm = TRUE)

#Calculate mean of Bn for all simulated Bn values (Bn = 0):
sim_prop_full <- sapply(sim_bn_full, function(x) mean(x == 0, na.rm = TRUE))

#Calculate the mean value of all values (999): 
mean_null_full <- mean(sim_prop_full, na.rm = TRUE)

#Calculate empirical p-value for the difference in observed vs. null:
p_emp_full <- (sum(sim_prop_full >= prop_obs_full) + 1) / (length(sim_prop_full) + 1)

#==============================================================================#
#(ii) Across-site OTUs (Repeat calculations for OTUs occuring in all three sites):
#Caluculate the observed mean of levin's Bn = 0 for across-site OTUs.
prop_obs_all3 <- mean(obs_bn_all3$Bn == 0, na.rm = TRUE)

#Calculate mean of Bn for all simulated Bn values (Bn = 0):
sim_prop_all3 <- sapply(sim_bn_all3, function(x) mean(x == 0, na.rm = TRUE))

#Calculate the mean value of all values (999): 
mean_null_all3 <- mean(sim_prop_all3, na.rm = TRUE)

#Calculate empirical p-value for the difference in observed vs. null:
p_emp_all3 <- (sum(sim_prop_all3 >= prop_obs_all3) + 1) / (length(sim_prop_all3) + 1)
#==============================================================================#
#==============================================================================#
#Here we generate Supplementary Fig 7c. We add taxonomic annotation to the niche
#stats dataframe and summarize the OTU occurence across the five substrate
#categories for the most abundant fungal phyla.
#==============================================================================#

#Annotate the taxonomy to each OTU:
niche_stats <- niche_stats %>%
  inner_join(otu_tax %>% select(OTUId, Kingdom, Phylum, Class, Order, Family, Genus, Species), 
             by = "OTUId")

#Calculate the mean and standard error for each of the six most abundant phyla
#Occurrence (prevalence) calculation: 
#For Supplementary Fig. 7c
summary_df <- niche_stats %>%
  filter(!is.na(Bn) & !is.infinite(Bn) & Phylum %in% c("Ascomycota", "Basidiomycota",
                                                       "Chytridiomycota", "Mortierellomycota", 
                                                       "Mucoromycota", "Rozellomycota")) %>%
  group_by(n_cats, Phylum) %>%
  dplyr::summarize(
    mean_occurrence = mean(log(Occurence), na.rm = TRUE),
    se = sd(log(Occurence), na.rm = TRUE) / sqrt(n()), # Standard error
    .groups = 'drop'
  )

#Create plot: 
ggplot(summary_df, aes(x = factor(n_cats), y = mean_occurrence)) + 
  geom_errorbar(aes(ymin = mean_occurrence - se, ymax = mean_occurrence + se), size=0.5, alpha = 0.8, width = 0.1) + 
  geom_line(aes(group = Phylum, linetype = Phylum), size = 0.5) + 
  geom_point(size = 5, alpha = 0.8, aes(shape = Phylum, color = Phylum)) +
  scale_color_manual(values = c("#00A08A", "#F98400", "#E6A0C4","#C6CDF7", "#CCBA72", "#550370")) +
  theme(legend.position = "none") + 
  labs(x = "Number of Categories (n_cats)", y = "Mean Log of Occurrence")

#==============================================================================#
#In this part of the script we plot the frequency distributions of OTUs across
#number of substrates for (i) all OTUs and (ii) across-site OTUs (Suppl. Fig. 8). 
#And quantify the exact number of singleton OTUs. 
#==============================================================================#
#Summarise the number of singleton OTUs (total_abundance = 1):
singleton_summary <- otu_total_abund %>%
  summarise(
    n_otus = n(),
    n_singletons = sum(total_abundance == 1),
    prop_singletons = mean(total_abundance == 1)
  )

#New df with OTUId and n_substrates (number of substrates each OTU occurs in):
otu_substrate_breadth_all_locs <- otu_data %>%
  filter(Abundance > 0) %>%
  semi_join(otus_all_locs, by = "OTUId") %>%   # keep only across-site OTUs
  distinct(OTUId, Substrate) %>%
  count(OTUId, name = "n_substrates")

#Plot frequency distribution number of substrates per OTU (across-site OTUs):
otu_substrate_breadth_all_locs %>%
  count(n_substrates, name = "n_otus") %>%
  arrange(n_substrates) %>%
  ggplot(aes(x = factor(n_substrates), y = n_otus)) +
  geom_col() +
  labs(x = "Number of substrates",
       y = "Number of OTUs")

#Repeat the same For full data set: 
otu_substrate_breadth_full <- otu_sample %>%
  filter(Abundance > 0) %>%
  distinct(OTUId, Substrate) %>%
  count(OTUId, name = "n_substrates")

#Plot frequency distribution (all OTUs):
otu_substrate_breadth_full %>%
  count(n_substrates, name = "n_otus") %>%
  arrange(n_substrates) %>%
  ggplot(aes(x = factor(n_substrates), y = n_otus)) +
  geom_col() +
  labs(x = "Number of substrates",
       y = "Number of OTUs")
#==============================================================================#
#Here we calculate a new metric based on the theoretical expected niche breadth 
#with 26 substrates - "substrate evenness". And plot the histograms of evenness
#against number of substrate - to illustrate that evennness declines with number 
#of substrates. Supplementary fig c-d. 
#==============================================================================#
#Calculate substrate evenness as observed Bn/expected Bn:
niche_stats <- niche_stats %>%
  mutate(
    Bn_expected = (n_substrates - 1) / (26 - 1),
    evenness_ratio = if_else(Bn_expected > 0, Bn / Bn_expected, NA_real_)
  )

#Create histogram of substrate evenness for each number of substrates:
niche_stats %>% filter(Below.LOQ == "N") %>% 
  ggplot(aes(x = n_substrates, y = evenness_ratio)) +
  geom_jitter(alpha = 0.25, size = 1) +
  geom_boxplot(aes(group = n_substrates), outlier.shape = NA, alpha = 0.2) +
  labs(x = "Number of occupied substrates",
       y = "Relative evenness of substrate use")

#Expected vs. observed nichebreadth (only means per substrate):
niche_stats %>% filter(Below.LOQ == "N") %>% 
  group_by(n_substrates) %>% summarize(meanBn = mean(Bn), expBn = mean(Bn_expected)) %>% 
  pivot_longer(c(meanBn, expBn), names_to = "Type", values_to = "Bn") %>% 
  ggplot(aes(x = n_substrates, y = Bn, color = Type)) +
  geom_point(alpha = 0.8) + geom_line() +
  labs(x = "Number of occupied substrates",
       y = "Expected Bn") +
  scale_color_manual(values = c(paircols[1], paircols[5]))

##Summarize expected vs. observed Bn values with standard deviation: 
df_plot <- niche_stats %>%
  filter(!is.na(Bn_expected)) %>%
  group_by(n_substrates) %>%
  summarise(
    mean_Bn = mean(Bn, na.rm = TRUE),
    sd_Bn   = sd(Bn, na.rm = TRUE),
    mean_expected = mean(Bn_expected, na.rm = TRUE),
    n = n(),
    .groups = "drop"
  )

#Plot Expected vs. observed for Fig. 5b:
ggplot(df_plot, aes(x = n_substrates)) +
  # expected (theoretical)
  geom_line(aes(y = mean_expected), linewidth = 1, linetype = 2) +
  
  # observed (mean)
  geom_line(aes(y = mean_Bn), linewidth = 1) +
  
  # uncertainty band
  geom_ribbon(aes(ymin = mean_Bn - sd_Bn,
                  ymax = mean_Bn + sd_Bn),
              alpha = 0.2) 
  labs(x = "Number of substrates",
       y = "Levins' niche breadth (Bn)")
