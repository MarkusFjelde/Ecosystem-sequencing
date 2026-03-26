################################################################################
#This script includes the main pipeline for running Non-Metric Multidimensional
#Scaling (NMDS) analyses. 
################################################################################
#Read data:
NN_meta <- read.csv("~/data/NN_metadata.csv")
otu_data <- read.csv("~/data/NN_long_OTU.csv")
otu_data_sq <- read.csv("~/data/NN_rarefied_OTU_table.csv")
otu_tax <- read.csv("/data/OTU_table_no_normalization.csv")

#--------------NMDS ANALYSES ON ALL 26 BOREAL FOREST SUBSTRATES----------------#

#Only two samples appear as outliers in the main NMDS ordination:
exclude_main_NDMS <- c("S320","S331")

# Extract data from samples:
nmds_subst <- otu_data %>% 
  filter(!Sample %in% exclude_main_NDMS) %>% 
  dplyr::select(OTUId, Sample, Abundance) %>%
  pivot_wider(names_from = Sample, values_from = Abundance) %>%
  replace(is.na(.), 0)  # Replace NA with zeros

#Remove empty rows (if any):
nmds_subst <- nmds_subst[apply(nmds_subst[,-1], 1, function(row) any(row != 0)), ]

#Set OTUId as rownames and remove column:
nmds_subst <- as.data.frame(nmds_subst)
rownames(nmds_subst) <- nmds_subst$OTUId
nmds_subst <- nmds_subst[, -1]

# Calculate Bray-Curtis dissimilarity matrix
bray <- vegdist(as.matrix(t(nmds_subst)), method = "bray")
hist(bray)

#Step-across:
bray.y <- isomapdist(bray, epsilon=0.97)
hist(bray.y)

set.seed(2) #(101)
k=2 #k: the number of dimensions (set to 4 for initial comparison with DCA
#in script 03.2_DCA):
#define a general, empty object called mds:
mds<-NULL
#MAKE 500 "mds"s from initial starting configurations:
for(i in 1:500){
  mds[[i]]<-monoMDS(bray.y, matrix(c(runif(dim(nmds_subst)[1]*k)),nrow=dim(nmds_subst)[1]), 
                    k=2, model = "global", maxit=500, smin = 1e-7, sfgrmin = 1e-7)
}

#Mds object now a list consisting of 500 "subolists".
#Extract the stress values (22th element):
mds.stress<-unlist(lapply(mds,function(v){v[[22]]})) 

#Saving the order:
ordered<-order(mds.stress)

#Find the stress of the solutions with the lowest, 2nd lowest etc. 
mds.stress[ordered[1]]
mds.stress[ordered[2]]
#mds.stress[ordered[3]]
#mds.stress[ordered[4]]

#scaling of axes to half change units and varimax rotation by postMDS:
#works with uncorrected distances!
mds.best<-postMDS(mds[[ordered[1]]],bray.y, pc = TRUE, halfchange = F, threshold = 0.8)
mds.secbest<-postMDS(mds[[ordered[2]]],bray.y, pc = TRUE, halfchange = F, threshold = 0.8)
#mds.trdbest<-postMDS(mds[[ordered[3]]],bray.y, pc = TRUE, halfchange = F, threshold = 0.8)
#mds.frtbest<-postMDS(mds[[ordered[4]]],bray.y, pc = TRUE, halfchange = F, threshold = 0.8)

#Procrustes comparisons
procrustes(mds.best,mds.secbest,permutations=999)
protest(mds.best,mds.secbest,permutations=999)

#Plot Procrustes comparison:
plot(procrustes(mds.best,mds.secbest,permutations=999))

# Ensure sample names as data frame structure
plot_data_nmds <- data.frame(Sample = colnames(nmds_subst),
                            gnmds1 = mds.best$points[,1],
                            gnmds2 = mds.best$points[,2])
                            #gnmds3 = mds.best$points[,3],
                            #gnmds4 = mds.best$points[,4]) #For DCA comparioson k = 4

#Merge sample metadata (site information) to plot data:
site_info <- otu_data %>% filter(!Sample %in% exclude_main_NDMS) %>% 
  dplyr::select(Sample, Substrate, Category, site, ID) %>%
  distinct()

#Merge ord. axes with metadata:
plot_data_nmds <- plot_data_nmds %>%
  left_join(site_info, by = "Sample")

#Get spider ordination NMDS:
scrs <- plot_data_nmds %>% select(gnmds1, gnmds2, Substrate)
cent <- aggregate(cbind(gnmds1, gnmds2) ~ Substrate, data = scrs, FUN = mean)
segs <- merge(scrs, setNames(cent, c('Substrate','Ognmds1','Ognmds2')),
              by = 'Substrate', sort = FALSE)
#Plot the spider ordination.
#Plotn inspired by (https://stackoverflow.com/questions/47516448/
#how-to-get-ordispider-like-clusters-in-ggplot-with-nmds). 

plot_nmds <- 
  ggplot(scrs, aes(x = gnmds1, y = gnmds2, color = Substrate)) +
  geom_segment(data = segs, mapping = aes(xend = Ognmds1, yend = Ognmds2)) +
  geom_point(data = cent, aes(fill = Substrate), 
             shape = 21, size = 4, color = "black") +
  geom_point(size = 1, alpha = 0.65) +
  labs(x = "gnmds1", y = "gnmds2") +
  theme_gray() +
  scale_fill_manual(values = substrate_colors) +
  scale_color_manual(values = substrate_colors) +
  theme(legend.position = "none") +
  scale_y_continuous(limits = c(-2, 2), breaks = seq(-2,2,1)) +
  coord_fixed()

#Save ordination data:
saveRDS(plot_data_nmds, "~/data/nmds_axes_k2.rds")

#Read nmds plot data [Read saved ordination axes to continue here]:
#plot_data_nmds <- readRDS("~/Dropbox/Jobb/PHD/R/P2_3/nmds_axes_plot_data_k2_current_28_05.rds")

#Compute the species scores from NMDS plot scores:
species_scores <- vegan::wascores(plot_data_nmds[,2:3], t(nmds_subst))

#As dataframe: 
species_scores_df <- as.data.frame(species_scores)

#Make OTUId as rownames:
species_scores_df$OTUId <- rownames(species_scores_df)

#Optional: save species scores:
#saveRDS(species_scores_df, "~/Dropbox/Jobb/PHD/R/P2_3/nmds_species_scores_all_updated_k2_18_06.rds")

#Cobimbe niche breadth stats with the species scores (per OTUId):
#NOTE: RUN SCRIPT 06_niche_breadth_sepcialization to obtain niche_stats df.
species_scores_df <- left_join(species_scores_df, niche_stats, by = "OTUId")

#Fit a smooth GAM model with ordisurf to show the number of substrates as isolines on top of the 
#species scores ordination. (Used for SFig8e):
#sf2 <- ordisurf(species_scores ~ species_scores_df$n_substrates, data = species_scores_df, plot = FALSE,
#                     method = "ML", select = TRUE, family = "poisson")

#Plot the species scores and overlay the sf2 model:
#plot(species_scores, scaling = 3, col = "gray")
#plot(sf2, col = "red", add = TRUE)
#==============================================================================#
#Fit a smooth GAM model with ordisurf to show levin's Bn, n_substrate, and  
#OTU occurence asisolines on top of the species scores ordination using 
#gg_ordisurf:

#Remove NAs from data:
sp_te <- species_scores_df %>% drop_na()

#select relevant variables:
sp_te_ord <- sp_te %>% select(OTUId, gnmds1, gnmds2)

#Make suitable for ordisurf:
rownames(sp_te_ord) <- sp_te_ord$OTUId 
sp_te_ord <- sp_te_ord[,-1]

#Bn
gg_ordisurf(ord = sp_te_ord, env.var = sp_te$Bn, 
            binwidth = 0.009, pt.size = sp_te$n_cats,
            var.label = "Levin's niche breadth")
#Substrate
gg_ordisurf(ord = sp_te_ord, env.var = sp_te$n_substrates, 
            binwidth = 0.5, pt.size = sp_te$n_cats,
            var.label = "Number of substrates")
#OTU occurence
gg_ordisurf(ord = sp_te_ord, env.var = sp_te$Occurence, 
            binwidth = 2,
            var.label = "OTU occurence")
#==============================================================================#
#These next steps executes the steps involved in creating FIG4c-d,
#Species scores ordinations of the 4 main (high) abundance Phyla with 
#overlayed density distributions with ggside. In addition, we use the species
#scores to create the ordination in Fig5d (sizing points by number of substrates, 
#and coloring by number of categories). The plot scores are use in the category-
#based plot in Fig5d.
species_scores_df
#Plot for Fig5d:
species_scores_df %>% 
  drop_na() %>% 
  ggplot(aes(x = gnmds1, y = gnmds2)) +
  geom_point(alpha = 0.4, shape = 21, stroke=0.1, aes(fill = n_substrates, size = Bn)) +
  scale_fill_viridis_c(option = "magma")

#-----------#
#Here we use a modified version of the spider ordination plot described above
#For visualizing the substrate categories (Fig4d):
scrs_cat <- plot_data_nmds %>% select(gnmds1, gnmds2, Category)
cent_cat <- aggregate(cbind(gnmds1, gnmds2) ~ Category, data = scrs_cat, FUN = mean)
segs_cat <- merge(scrs_cat, setNames(cent_cat, c('Category','Ognmds1','Ognmds2')),
              by = 'Category', sort = FALSE)
plot_nmds_cat <- 
  ggplot(scrs_cat, aes(x = gnmds1, y = gnmds2, fill = Category)) +
  geom_segment(data = segs_cat, alpha = 0.8, mapping = aes(xend = Ognmds1, yend = Ognmds2, color = Category)) +
  geom_point(data = cent_cat, size = 10, shape = 21, alpha = 0.95) +
  stat_ellipse(geom = "polygon", alpha = 0.2, aes(fill = Category)) +
  scale_fill_manual(values = category_colors) +
  scale_color_manual(values = category_colors) +
  theme(legend.position = "none") +
  coord_fixed()

#-----------#
#Plotn for Fig4c:
combined_plot <- 
  species_scores_df %>% 
  filter(Phylum %in% c("Ascomycota", "Basidiomycota", "Chytridiomycota", "Mortierellomycota")) %>% 
  ggplot(aes(x = gnmds1, y = gnmds2)) +
  geom_point(alpha = 0.19, shape = 21, aes(size = Occurence)) +
  geom_xsidedensity(aes(y = stat(density)), fill = "gray50", alpha = 0.5) +
  geom_ysidedensity(aes(x = stat(density)), fill = "gray50", alpha = 0.5) +
  facet_wrap(~Phylum, ncol = 2) +
  scale_ysidex_continuous(guide = guide_axis(angle = 90), minor_breaks = NULL) 


#---------------NMDS ANALYSES ON INDIVIDUAL SUBSTRATE CATEGORIES--------------#

#sub-NMDSs on substrate categories [input <CATEGORY> in SOIL, GROUND VEGETATION,
#TREES, AERIAL-AQUATIC, FECES]:
#Extract data for individual substrates:
nmds_subst_singl <- otu_data %>% 
  filter(!Sample %in% exclude_main_NDMS) %>% 
  filter(Category %in% c("<CATEGORY>")) %>%
  #filter(!Sample %in% c("S374", "S372")) %>% 
  select(OTUId, Sample, Abundance) %>%
  pivot_wider(names_from = Sample, values_from = Abundance) %>%
  replace(is.na(.), 0)  # Replace NA with zeros#PS: "S374", "S372" removed from soil  (as outliers...)

#Remove empty rows (if any):
nmds_subst_singl <- nmds_subst_singl[apply(nmds_subst_singl[,-1], 1, function(row) any(row != 0)), ]

#Set OTUId as rownames and remove column:
nmds_subst_singl <- as.data.frame(nmds_subst_singl)
rownames(nmds_subst_singl) <- nmds_subst_singl$OTUId
nmds_subst_singl <- nmds_subst_singl[, -1]

#Calculate Bray-Curtis dissimilarity matrix
bray_s <- vegdist(as.matrix(t(nmds_subst_singl)), method = "bray")
hist(bray_s)

#Step-across (adjust epsilon if necessary):
bray_s.y <- isomapdist(bray_s, epsilon=0.97)
hist(bray_s.y)

#set seed:
set.seed(101)
k=2 #k: the number of dimensions
#define an empty object mds:
mds<-NULL

#Making 100 "mds"s from initial starting configurations:
for(i in 1:100){
  mds[[i]]<-monoMDS(bray_s.y, matrix(c(runif(dim(nmds_subst_singl)[1]*k)),nrow=dim(nmds_subst_singl)[1]), 
                    k=2, model = "global", maxit=200, smin = 1e-7, sfgrmin = 1e-7)
}

#the mds object is a list consisting of 100 sublists. 
#extract stress as vector (22th element):
mds.stress<-unlist(lapply(mds,function(v){v[[22]]})) 

#Save order:
ordered<-order(mds.stress)

#find the stress of the solutions with the lowest and second lowest stress:
mds.stress[ordered[1]]
mds.stress[ordered[2]]

#scaling of axes to half change units and varimax rotation by postMDS
mds.best<-postMDS(mds[[ordered[1]]],bray_s.y, pc = TRUE, halfchange = F, threshold = 0.8)
mds.secbest<-postMDS(mds[[ordered[2]]],bray_s.y, pc = TRUE, halfchange = F, threshold = 0.8)

#Procrustes comparisons
procrustes(mds.best,mds.secbest,permutations=999)
protest(mds.best,mds.secbest,permutations=999)

#Plot the Procrustes comparison: 
plot(procrustes(mds.best,mds.secbest,permutations=999))

# Ensure sample names as data frame structure
plot_data_nmds_singl <- data.frame(Sample = colnames(nmds_subst_singl),
                                   gnmds1 = mds.best$points[,1],
                                   gnmds2 = mds.best$points[,2])

# Merge sample metadata (site information) to plot data
site_info_singl <- otu_data %>%
  filter(!Sample %in% exclude_main_NDMS) %>%
  filter(Category %in% c("<CATEGORY>")) %>%#
  select(Sample, Substrate, site, ID) %>%
  distinct()

#Combine metadata and ordination axes into plotting df:
plot_data_nmds_singl <- plot_data_nmds_singl %>%
  left_join(site_info_singl, by = "Sample")

#Plot ordination axes with  and 95% conf. ellipses:
ggplot(plot_data_nmds_singl, aes(x = gnmds1, y = gnmds2, fill = Substrate)) +
  stat_ellipse(geom = "polygon", alpha = 0.3, aes(fill = Substrate)) +
  geom_point(size = 4, shape = 21, alpha = 0.9) +
  labs(x = "NMDS2",
       y = "NMDS3") +
  theme(legend.position = "none", legend.title = element_text(face = "bold")) +
  scale_fill_manual(values = substrate_colors)

#Save ordination data:
saveRDS(plot_data_nmds_singl, "~/data/nmds_<CATEGORY>_k2.rds")
#--------------#
