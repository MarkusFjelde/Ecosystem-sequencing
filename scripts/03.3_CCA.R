################################################################################
#This script performs Constrained Correspondence Analysis (CCA) and
#PERMANOVA, using the two categorical explanatory variables (1) loc: geographic
#location of study site, a string corresponding to the given site
#(2) Substrate (the focal factor),consisting of strings corresponding to
#each sample's substrate (26 levels).
################################################################################
#Read data:
NN_meta <- read.csv("~/data/NN_metadata.csv")
#Run script 03.1_NMDS to use same data as input here:
#site_info [metadata], nmds_subst [otu-table]:

#Sample info rel to substrate:
substrate_fact <- site_info$Substrate
site_fact <- NN_meta %>% filter(!Sample %in% exclude_main_NDMS) %>% pull(loc)

#Make cca compatible data (transfromed OTU-table):
cca_otu <- t(nmds_subst)

#We find the variation attributed to SITE:
#Site (locality): explains 0.8264 intertia units (out of a total of 94.4320 units)
#CCA0<-cca(cca_otu~site_fact) 
#CCA0

#We find the variation attributed to Substrate:
#Substrate: explains 12.6146 intertia units (out of a total of 94.4320 units)
#CCA1<-cca(cca_otu~substrate_fact) 
#CCA1$CCA$eig

#Testing if this is more than attributable to a random variable: 
#CCA_m1 <- permutest(CCA0,permutations=999)  
#CCA_m1

#Final CCA conditioning on site (locality) to remove this variation:
#Looking only at variation attributable to Substrate: 
#CCA2 <- cca(cca_otu ~ substrate_fact + Condition(site_fact))
#CCA2

#Testing if this is more than attributable to a random variable: 
#CCA_m2 <- permutest(CCA2,permutations=999)
#CCA_m2

###PERMANOVA for site vs. substrate effects:####
#First we hellinger transform OTU-table:
cca_otu_hel <- decostand(cca_otu, method = "hellinger")

# Bray-Curtis distance matrix
bray_dist <- vegdist(cca_otu_hel, method = "bray")

#Run PERMANOVA with 999 permutation, bray and sequential (by=terms):
adonis_res <- adonis2(cca_otu_hel ~ substrate_fact + site_fact, 
                      permutations = 999, 
                      method = "bray",
                      by ="terms")

# Dispersion test for substrate
bd_substrate <- betadisper(bray_dist, group = substrate_fact)
anova(bd_substrate)              # parametric test
permutest(bd_substrate, 999)     # permutation test

#Plot betadiversity and variation from centroids:
plot(bd_substrate)
boxplot(bd_substrate)

# Dispersion test for site
bd_site <- betadisper(bray_dist, group = site_fact)
anova(bd_site)
permutest(bd_site, 999)

#Plot betadiversity and variation from centroids:
plot(bd_site)
boxplot(bd_site)

#Marginal PERMANOVA
adonis_marg <- adonis2(
  cca_otu_hel ~ substrate_fact + site_fact,
  permutations = 999,
  method = "bray",
  by = "margin"
)

#Default PERMANOVA, by = "NULL";
adonis_N <- adonis2(
  cca_otu_hel ~ site_fact,
  permutations = 999,
  method = "bray"
)
