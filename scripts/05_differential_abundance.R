################################################################################
# This script handles (1) the Analysis of covariance (ANCOVA) between n = 5 groups 
#of the adjusted sequencing read abundances for each substrate category.
# And (2) the one-way Analysis of Variance (ANOVA) of differences in total OTU 
#richness and total OTU evenness. Tukey's post hoc tests with adjusted p-values, 
#diagnostic plot's, tests for normality, and for equal variances are included for 
#all analyses. In (1) estimated marginal means are used of the estimates of 
#group means. In addition, (1) analyze group means separately for each Phylum.
#We simplify our testing approach as parametric models deviate from assumptions.
################################################################################

#Read the data:
otu_data <- read.csv("/data/NN_long_OTU.csv")
div_metrics <- read.csv("/data/div_metrics.csv")

#Define dataframe for given Phylum "<Phylum>":
abd_data <- otu_data %>%
  filter(Abundance > 0 & Phylum == "<Phylum>") %>% 
  select(OTUId, Sample, Phylum, Category, Substrate, Abundance)

#Covert group variable and sample number variable to factors: 
abd_data <- abd_data %>%
  mutate(Category = factor(Category),
         Sample   = factor(Sample))

#Create a per sample data frame for the richness adjusted sequencing read 
#abundances: 
per_sample <- abd_data %>%
  group_by(Sample, Category) %>%
  summarise(
    richness    = sum(Abundance > 0),
    lib_size    = sum(Abundance),                 # total abundance
    mean_abund  = lib_size / pmax(richness, 1),   # mean reads per present OTU
    .groups = "drop"
  ) %>%
  filter(richness > 0)

#Make column with sqrt transformed richness:
per_sample$sqrtRichness <- sqrt(per_sample$richness)
#Make column with log transformed mean abundance:
per_sample$logAbund <- log(per_sample$mean_abund)

#Fit the linear regression to obtain coefficient based ANCOVA:
fit <- lm(lib_size ~ Category, data = per_sample) 
#sqrtRichnes for Ascomycota, Basidiomycota due to non-linearity#
summary(fit)

#Make new data frame and include the variable resid (model residuals from 'fit'):
res_df <- per_sample
res_df$resid <- residuals(fit)

#Perform normality test with shapiro.test per factor level in group 
#variable (Category):
by(res_df$resid, res_df$Category, shapiro.test)

#Preform a classic Levene's test (with center = mean) for testing equal variances
#across groups:
car::leveneTest(resid ~ Category, data = res_df)

#Display standard diagnostic plots form fitted model (Residual vs fitted, 
#QQ-residuals, Scale-location, Residual vs leverage)
par(mfrow = c(2,2)); plot(fit); par(mfrow = c(1,1)) 

#Perform post-hoc group comparisons with adjusted p-values.
t <- emmeans_test(
  log(mean_abund) ~ Category, covariate = richness,
  p.adjust.method = "bonferroni", data = per_sample)
#==============================================================================#
#Final test set-up, simply testing for differences in total abundance among 
#the substrate categories:
#Global group difference (non-parametric)
kruskal.test(lib_size ~ Category, data = per_sample)

#Post-hoc pairwise comparison [mean_abund]:
dunn <- dunn_test(lib_size ~ Category, 
                  data = per_sample, 
                  p.adjust.method = "bonferroni", 
                  detailed = TRUE)
#==============================================================================#
#Boxplot visualizing the difference in richness adjusted group means of 
#squencing read abundances:
p_abund <- ggplot(per_sample, aes(x = Category, y = lib_size, fill = Category)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 1, alpha = 0.6, shape = 21) +
  labs(x = "", y = "") + theme(legend.position = "none", axis.text.x = element_blank()) +
  scale_fill_manual(values = category_colors)

#Boxplot visualizing the (covariate) richness distribution per substrate category: 
p_rich <- ggplot(per_sample, aes(x = Category, y = richness, fill = Category)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 1, alpha = 0.6, shape = 21) +
  labs(x = "", y = "") + theme(legend.position = "none", axis.text.x = element_blank()) +
  scale_fill_manual(values = category_colors)

#Combining plots:
p_abund + p_rich
#==============================================================================#
#(2):
#OTU richness:
# Convert Category (group variable) to factor:
div_metrics$Category <- as.factor(div_metrics$Category)

#Perform ANOVA for SpeciesRichness:
anova_richness <- aov(SpeciesRichness ~ Category, data = div_metrics)
summary(anova_richness)

#Make new data frame and include the variable resid (model residuals from 'fit'):
res_rich_df <- div_metrics
res_rich_df$resid <- residuals(anova_richness)

#Perform normality test with shapiro.test per factor level in group 
#variable (Category):
by(res_rich_df$resid, res_rich_df$Category, shapiro.test)

#Preform a classic Levene's test (with center = mean) for testing equal variances
#across groups:
car::leveneTest(resid ~ Category, data = res_rich_df)

#Display standard diagnostic plots form fitted model (Residual vs fitted, 
#QQ-residuals, Scale-location, Residual vs leverage):
par(mfrow = c(2,2)); plot(anova_richness); par(mfrow = c(1,1)) 

#Perform post-hoc group comparisons with adjusted p-values (t2).
t1 <- emmeans_test(
  SpeciesRichness ~ Category,
  p.adjust.method = "bonferroni", data = div_metrics)

#Validate with non-parametric Kruskal-Wallis and post-hoc dunn's test:
kruskal.test(SpeciesRichness ~ Category, data = div_metrics)
dunn_r    <- dunn_test(SpeciesRichness ~ Category, 
                       data = div_metrics, 
                       p.adjust.method = "bonferroni", 
                       detailed = T)
#==============================================================================#
#OTU evenness:
#Perform ANOVA for Evenness:
anova_evenness <- aov(Evennes ~ Category, data = div_metrics)
summary(anova_evenness)

#Make new data frame and include the variable resid (model residuals from 'fit'):
res_ev_df <- dat
res_ev_df$resid <- residuals(anova_evenness)

#Perform normality test with shapiro.test per factor level in group 
#variable (Category):
by(res_ev_df$resid, res_ev_df$Category, shapiro.test)

#Preform a classic Levene's test (with center = mean) for testing equal variances
#across groups:
car::leveneTest(resid ~ Category, data = res_ev_df)

#Display standard diagnostic plots form fitted model (Residual vs fitted, 
#QQ-residuals, Scale-location, Residual vs leverage):
par(mfrow = c(2,2)); plot(anova_evenness); par(mfrow = c(1,1)) 

#Perform post-hoc group comparisons with adjusted p-values (t2).
t2 <- emmeans_test(
  Evennes ~ Category,
  p.adjust.method = "bonferroni", data = div_metrics)

#Validate with non-parametric Kruskal-Wallis and post-hoc dunn's test:
kruskal.test(Evennes ~ Category, data = div_metrics)
dunn_e    <- dunn_test(Evennes ~ Category, 
                       data = div_metrics, 
                       p.adjust.method = "bonferroni", 
                       detailed = T)
#==============================================================================#
#Boxplot visualizing the total OTU richness per substrate category: 
div_metrics %>%
  ggplot(aes(x = Category, y = SpeciesRichness, fill = Category)) +
  geom_boxplot() +
  labs(x = "Substrate Category", 
       y = "Evenness") +
  scale_fill_manual(values = category_colors) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) 

#Boxplot visualizing the total OTU evenness per substrate category: 
div_metrics %>%
  ggplot(aes(x = Category, y = Evennes, fill = Category)) +
  geom_boxplot() +
  labs(x = "Substrate Category", 
       y = "Evenness") +
  scale_fill_manual(values = category_colors) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) 
#==============================================================================#
#In the last part of this script we perform a non-paramtric test of differences in 
#relative proportions at the phylum level between substrates. 
#==============================================================================#

#First we summarize the sample-level phylum abundances:
phy_sample <- otu_data %>%
  filter(Abundance > 0) %>%
  group_by(Sample, Substrate, Phylum) %>%
  summarise(abund = sum(Abundance), .groups = "drop")

#Then we convert to relative abundance within each sample:
phy_sample_rel <- phy_sample %>%
  group_by(Sample, Substrate) %>%
  mutate(rel_abund = abund / sum(abund)) %>%
  ungroup()

#Here we keep only the most abundant phyla with (n > 20 in this case):
top_phyla <- phy_sample_rel %>%
  group_by(Phylum) %>%
  summarise(total = sum(abund), .groups = "drop") %>%
  arrange(desc(total)) %>%
  slice_head(n = 7) %>%
  pull(Phylum)

#Filter the relevant phyla:
phy_sample_rel_top <- phy_sample_rel %>%
  filter(Phylum %in% top_phyla)

#Then we perform a Kruskal–Wallis test per phylum across the 26 substrates:
kw_phylum <- phy_sample_rel_top %>%
  group_by(Phylum) %>%
  kruskal_test(rel_abund ~ Substrate) %>%
  ungroup() %>%
  mutate(p.adj = p.adjust(p, method = "fdr")) %>%
  arrange(p.adj)

#Display KW:
kw_phylum
#write.csv(kw_phylum, "Suppl_Table_phylum_KW.csv", row.names = FALSE)

#Make phylum level table with relative abundances, 
phy_wide <- phy_sample_rel_top %>%
  select(Sample, Substrate, Phylum, rel_abund) %>%
  tidyr::pivot_wider(names_from = Phylum, values_from = rel_abund, values_fill = 0)

#Construct matrix with proportional abundances at phylum level:
phy_mat <- phy_wide %>%
  select(-Sample, -Substrate)

#Run defeault Permanova
perm_phy <- adonis2(phy_mat ~ phy_wide$Substrate, method = "bray", permutations = 999)

#Test of homogeneity of dispersion with betadisper:
bd_phy <- betadisper(vegdist(phy_mat, method = "bray"), phy_wide$Substrate)
permutest(bd_phy)
