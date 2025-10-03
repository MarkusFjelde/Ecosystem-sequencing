################################################################################
#This script handles generalized linear mixed models (with glmmTMB) for 
#modelling "ecological specialization", and (2) performs niche breadth analyses
#using the R package MicroNiche. 
#The code within this script is used to generate Fig. 5 (Main) and 
#Supplementary Fig. 8. 
################################################################################
#Read the data: 
NN_meta <- read.csv("~/data/NN_metadata.csv")
otu_data <- read.csv("~/data/NN_long_OTU.csv")
otu_data_sq <- read.csv("~/data/NN_rarefied_OTU_table.csv")
otu_tax <- read.csv("/data/OTU_table_no_normalization.csv")

#Separate rownames to keep OTUId:
rownames(otu_data_sq) <- otu_data_sq$OTUId

#Filter the needed variables from metadata:
glmm_meta <- niche_meta %>% select(Sample, Category, Substrate)

#Prepare the data for long format Count-based for GLMMs:
otu_long <- otu_data_sq[, 2:356] %>% # Exclude OTUId from the numerical data
  rownames_to_column("OTUId") %>%
  pivot_longer(-OTUId, names_to = "Sample", values_to = "Abundance") %>% # Pivoting to long format
  mutate(Presence = ifelse(Abundance > 0, 1, 0))

#Join with metadata: 
otu_long <- otu_long %>%
  left_join(glmm_meta, by = "Sample")

#Group data by substrate, category, OTUId to get a formatted version summarising
#number of counts per in specified groups:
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


################################################################################
#Prepare data and run levins.Bn to calculate each OTUs niche breadth proxy:
# Create a vector for substrate identification of samples: s
niche_meta <- NN_meta %>% select(Sample, Substrate, loc, Category)

#Sample info rel to substrate:
sampleInfo <- niche_meta$Category

#Only OTU table:
niche_otu <- otu_data_sq %>%
  select(-c(Kingdom, Phylum, Class, Order, Family, Genus, Species))

#Sample columns from OTU table:
sample_columns <- grep("^S\\d+", names(otu_data_sq), value = TRUE)

#Run levins.Bn with MicroNiche, R = 5 and default settings: 
levinsB_dat <- levins.Bn(niche_otu, R = 5, sampleInfo, q = 1.65)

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
plot(resid)

resid_p <- simulateResiduals(fit_p, quantreg=T, n = 500)
plot(resid)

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

#Annotate the taxonomy to each OTU:
niche_stats <- niche_stats %>%
  inner_join(otu_tax %>% select(OTUId, Kingdom, Phylum, Class, Order, Family, Genus, Species), 
             by = "OTUId")

#Create histogram for Supplementary Fig. 8c:
niche_stats %>% ggplot(aes(x = Bn)) + geom_histogram()
################################################################################
#Calculate the mean and standard error for each of the six most abundant phyla
#Occurrence (prevalence) calculation:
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

#Create plot for Fig5e: 
ggplot(summary_df, aes(x = factor(n_cats), y = mean_occurrence)) + 
  geom_errorbar(aes(ymin = mean_occurrence - se, ymax = mean_occurrence + se), size=0.5, alpha = 0.8, width = 0.1) + 
  geom_line(aes(group = Phylum, linetype = Phylum), size = 0.5) + 
  geom_point(size = 5, alpha = 0.8, aes(shape = Phylum, color = Phylum)) +
  scale_color_manual(values = c("#00A08A", "#F98400", "#E6A0C4","#C6CDF7", "#CCBA72", "#550370")) +
  theme(legend.position = "none") + 
  labs(x = "Number of Categories (n_cats)", y = "Mean Log of Occurrence")

#Summarize the frequency of OTUs for each substrate count:
frequency_distribution <- otu_counts %>%
  group_by(n_substrates) %>%
  summarise(otu_count = n(), .groups = 'drop')

#Create a bar plot of the frequency distribution of OTUs across substrates:
ggplot(frequency_distribution, aes(x = as.factor(n_substrates), y = otu_count)) +
  geom_bar(stat = "identity") +
  geom_line(aes(as.factor(n_substrates), y = otu_count), size = 1.5, color="gray", group = 1) +
  labs(x = "Number of Substrates",
       y = "Number of OTUs") +
  theme(legend.position = "none")

#Convert the frequency plot from above into proportions: 
total_otu_count <- sum(frequency_distribution$otu_count)

#Calculate proportions:
proportion_distribution <- frequency_distribution %>%
  mutate(proportion = otu_count / total_otu_count)

#Plot (used for Fig5f):
ggplot(proportion_distribution, aes(x = as.factor(n_substrates), y = proportion)) +
  geom_bar(stat = "identity") +
  geom_line(aes(group = 1), size = 1.5, color="gray") +
  labs(x = "Number of Substrates",
       y = "Proportion of OTUs") +
  theme(legend.position = "none") +
  scale_x_discrete(breaks=seq(1, 24, 4))
################################################################################
#In this next section of the script we define generalists and specialists in two
#separate ways described in the Main and supplementary Information. 
################################################################################
#Generalists relaxed:
generalists_rel <- niche_stats %>% 
  filter(n_cats >= 2 & n_substrates >= 3) %>% 
  pull(OTUId) 

#Generalists restrictive:
generalists_res <- niche_stats %>% 
  filter(n_substrates >= 5) %>% 
  pull(OTUId) 
#---------------------#

#Specialists relaxed: 
specialists_rel <- niche_stats %>% 
  filter(n_cats <= 2 & n_substrates <= 3) %>% 
  pull(OTUId) 

#Specialists restrictive: 
specialists_res <- niche_stats %>% 
  filter(n_substrates <= 5) %>% 
  pull(OTUId) 
#---------------------#

#Filter out from OTU data generalists under the two different definitions:
gen_df_rel <- otu_data %>% 
  filter(OTUId %in% generalists_rel & Abundance > 0) %>% 
  select(Genus, Species, Abundance, Category, Substrate, Sample)

gen_df_res <- otu_data %>% 
  filter(OTUId %in% generalists_res & Abundance > 0) %>% 
  select(Genus, Species, Abundance, Category, Substrate, Sample)
#---------------------#
#Filter out from OTU data specialists under the two different definitions:
spec_df_rel <- otu_data %>% 
  filter(OTUId %in% specialists_rel & Abundance > 0) %>% 
  select(OTUId, Genus, Species, Abundance, Category, Substrate, Sample) 

spec_df_res <- otu_data %>% 
  filter(OTUId %in% specialists_res & Abundance > 0) %>% 
  select(OTUId, Genus, Species, Abundance, Category, Substrate, Sample) 

#---------------------#
#Summarize the count of generalists and specialists in each sample:
gens_rel <- gen_df_rel %>%
  group_by(Sample, Substrate, Category) %>%
  summarise(generalists = n_distinct(Species), .groups = 'drop')

gens_res <- gen_df_res %>%
  group_by(Sample, Substrate, Category) %>%
  summarise(generalists = n_distinct(Species), .groups = 'drop')

#---------------------#
spes_rel <- spec_df_rel %>%
  group_by(Sample, Substrate, Category) %>%
  summarise(specialists = n_distinct(Species), .groups = 'drop')

spes_res <- spec_df_res %>%
  group_by(Sample, Substrate, Category) %>%
  summarise(specialists = n_distinct(Species), .groups = 'drop')

#---------------------#
#Scatter plot with regression line for Supplementary Fig. 8a:
spes_res %>% 
  left_join(gens_res, by = c("Sample", "Substrate", "Category")) %>%
  ggplot(aes(x = log(specialists), y = log(generalists))) +
  geom_point(aes(color = Category), size = 3, alpha = 0.8) + 
  geom_smooth(method = "lm", span = 1.5, color = "gray") +
  stat_cor(method = "pearson", label.x = 0.5, label.y = 4) + 
  scale_color_manual(values = category_colors) +
  theme(legend.position = "none") +
  labs(x = "", y ="")

#---------------------#
#Create a dotplot with errorbars for the difference in estimated number of 
#generalists - specialists (used for Fig5a): [relaxed def]:
gs_plot <- spes_rel %>%
  left_join(gens_rel, by = c("Sample","Substrate","Category")) %>%
  mutate(var_gs = generalists - specialists) %>%
  mutate(Substrate = factor(Substrate, levels = rev(final_order))) %>%
  ggplot(aes(x = Substrate, y = var_gs, color = Substrate)) +
  stat_summary(fun = mean, geom = "point", size = 5, alpha = 0.9) +
  stat_summary(fun.data = mean_sdl, fun.args = list(mult = 1),  # SD bars
               geom = "errorbar", width = 0.25, alpha = 0.9) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  scale_color_manual(values = substrate_colors) +
  coord_flip() +
  theme(legend.position = "none", axis.text.x = element_blank(), axis.text.y = element_blank()) +
  labs(x = "", y = "")

#---------------------#
#Boxplot for the estimated number of generalists and specialists under 
#the restrictive definition: 
box_gs_r <- spes_res %>% 
  left_join(gens_res, by = c("Sample", "Substrate", "Category")) %>%
  pivot_longer(c(specialists, generalists), names_to = "type", values_to = "N") %>% 
  ggplot(aes(y = N, x = Category, color = Category)) +
  geom_boxplot(outlier.shape = NA, aes(fill = type)) +
  geom_jitter(size = 1, alpha = 0.6) + 
  scale_color_manual(values = category_colors) +
  scale_fill_manual(values = c("white", "gray80")) +
  labs(x = "", y ="") + theme(legend.position = "none") +
  coord_flip()
#---------------------#
#Boxplot for the estimated number of generalists and specialists under 
#the relaxed definition:
box_gs_rel <- spes_res %>% 
  left_join(gens_res, by = c("Sample", "Substrate", "Category")) %>%
  pivot_longer(c(specialists, generalists), names_to = "type", values_to = "N") %>% 
  ggplot(aes(y = N, x = Category, color = Category)) +
  geom_boxplot(outlier.shape = NA, aes(fill = type)) +
  geom_jitter(size = 1, alpha = 0.6) + 
  scale_color_manual(values = category_colors) +
  scale_fill_manual(values = c("white", "gray80")) +
  labs(x = "", y ="") + theme(legend.position = "none") +
  coord_flip()
#---------------------#

#Combine the plots:
box_gs_r + box_gs_rel
################################################################################
#per-Substrate summaries (read abundance specialists (spec_reads) total OTUs (n_spec) 
#speciailsts, total reads (total_reads), total OTUs (n_present), proportion of 
#specialists (prop_spec).

summ_sub <- otu_data %>%
  group_by(Substrate) %>%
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
#Relative read abundance of OTU specialists:
p_reads <- ggplot(summ_sub, aes(y = Substrate, color = Substrate)) +
  geom_segment(aes(x = 0, xend = prop_spec, yend = Substrate), linewidth = 0.8) +
  geom_point(aes(x = prop_spec), size = 4) +
  scale_color_manual(values = substrate_colors) +
  coord_cartesian(xlim = c(0, 1.05)) +
  labs(x = NULL, y = NULL) +
  theme(legend.position = "none")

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

#Combine plots used for Fig 5a, b and c: 
gs_plot + p_reads + p_ratio