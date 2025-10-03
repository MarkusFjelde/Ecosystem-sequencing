################################################################################
#This script contains the code used for initial ordination analyses, including 
#Detrended correspondence analysis (DCA) and Non-metric multidimensional scaling
#(NMDS), and the comparison of k=4 axes, and then reduction to k=2.  
################################################################################:
#Read the data: 
NN_meta <- read.csv("~/data/NN_metadata.csv")
otu_data <- read.csv("~/data/NN_long_OTU.csv")

#THe DCA is more prone to outliers and the following 7 samples are excluded,
#To reduce the extreme tounge effect:
exclude_samples_DCA_NMDS <- c("S320", "S331", "S301", "S332", "S300", "S301", "S332", "S300", "S845", "S847")

#Subset data to exclude outliers in preliminary ordinations:
nmds_subst_dca <- otu_data %>% 
  filter(!Sample %in% exclude_samples_DCA_NMDS) %>% 
  dplyr::select(OTUId, Sample, Abundance) %>%
  pivot_wider(names_from = Sample, values_from = Abundance) %>%
  replace(is.na(.), 0)  # Replace NA with zeros

#Remove empty rows (if any):
nmds_subst_dca <- nmds_subst_dca[apply(nmds_subst_dca[,-1], 1, function(row) any(row != 0)), ]

#Set OTUId as rownames and remove column:
nmds_subst_dca <- as.data.frame(nmds_subst_dca)
rownames(nmds_subst_dca) <- nmds_subst_dca$OTUId
nmds_subst_dca <- nmds_subst_dca[, -1]

#Running DCA on the OTU-plot matrix:
dca.r <- decorana(t(nmds_subst_dca))

#Extract the DCA scores:
dca_scores <- as.data.frame(scores(dca.r))

# Add Sample ID as a rownames to dca_scores
dca_scores$Sample <- rownames(dca_scores)

# Join the dca_scores with the metadata
combined_data <- left_join(NN_meta, dca_scores, by = "Sample")

combined_data %>% 
  drop_na() %>% 
  ggplot(aes(x = DCA1, y = DCA2, color = Substrate)) +
  geom_point(size = 4, alpha = 0.9) +
  labs(x = "DCA1", y = "DCA2") +
  theme_gray() +
  scale_color_manual(values = substrate_colors) +
  theme(legend.position = "none") +
  coord_fixed() 

#Save the four annotated (metadata) DCA axis: 
saveRDS(combined_data, "~/data/dca_plot_data_k4_excl_outliers.rds")

#Extracting DCA-axes for plot scores:
#Note that origin=FALSE implies that origo of the ordination diagram is moved 
#from the centroid to the lower end of each axis
dca1<-scores(dca.r,display="sites",origin=FALSE)[,1]
dca2<-scores(dca.r,display="sites",origin=FALSE)[,2]
dca3<-scores(dca.r,display="sites",origin=FALSE)[,3]
dca4<-scores(dca.r,display="sites",origin=FALSE)[,4]
#---------------#
#NMDS with k = 4
#Adjust "k" in 03.1_NMDS run script and continue with comparisons below: 
#---------------#

#Preform correlation test of ordination axes with cor.test:
# Correlations between corresponding axes (examples)
cor_k4 <- list(
  cor_d1_n1 = cor.test(pca_df$dca_1, mds.best$points[,1]),
  cor_d2_n2 = cor.test(pca_df$dca_2, mds.best$points[,2]),
  cor_d3_n3 = cor.test(pca_df$dca_3, mds.best$points[,3]),
  cor_d4_n4 = cor.test(pca_df$dca_4, mds.best$points[,4])
)
print(lapply(cor_k4, function(x) c(estimate = unname(x$estimate), p.value = x$p.value)))

##K=2
#1:0.7801568 (0.7354072, 0.8181312), p = 2.2e-16
#2: -0.6532222 (-0.7095450, -0.5886059), p = 2.2e-16

##K=4
#1:0.9277583 (0.9111883, 0.9413317), p = 2.2e-16
#2: 0.5014273 (0.4166605, 0.5775497), p = 2.2e-16
#3: 0.160966 (0.05475644, 0.26357390), p = 0.003132  
#4: 0.1703653 (0.06438664, 0.27254393), p = 0.001751
#--------------#
#From this we decide to rerun the NMDS [03.1_NMDS] with k = 2 
#since correlations of k>2 are small, and that there are no obvious ecological
#interpretation of axes > 2. 
#---------------#

#Make df for visualizing relationships between NMDS and DCA through PCA:
pca_df <- data.frame(dca_1 = dca1,
                     dca_2 = dca2,
                     nmds1 = mds.best$points[,1],
                     nmds2 = mds.best$points[,2])

#Performing pca of ordination axes and saving scores:
pca.r <- rda(pca_df,scale=T)
loadings <- scores(pca.r, display = "sp")

#Preparing the data for plotting:
loadings <- as.data.frame(loadings)
loadings$axis <- rownames(loadings) #add row names as an axis variable

#Plotting the PCA axes: 
ggplot(loadings, aes(x = PC1, y = PC2)) +
  geom_point() + # Hard to see points since we are interested in arrows
  geom_segment(aes(x = 0, y = 0, xend = PC1, yend = PC2), 
               arrow = arrow(length = unit(0.1, "inches")), 
               color = "black") +
  geom_text_repel(aes(label = axis)) +
  theme_gray() + 
  labs(x = "PCA Axis 1",
       y = "PCA Axis 2")

# Get a summary of the PCA
summary_pca <- summary(pca.r)

# Extract the variance explained by each axis
explained_variance <- summary_pca$cont$importance

# Calculate the percentage of variation explained for each axis
variation_explained <- explained_variance[2, ] * 100

# Create a data frame for better readability
variation_df <- data.frame(
  Axis = names(variation_explained),
  Variation_Explained = variation_explained
)

# Print the variance explained
print(variation_df)
#--------------#
