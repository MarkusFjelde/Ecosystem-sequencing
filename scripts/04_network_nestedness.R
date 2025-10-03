##########################################################################################
#This script contains all code for analyzing the potential hierarchical structuring of
#fungal communities, the network analyses, and the analyses of nestedness (NODF). 
#IN this script we are generally working on substrate- or category-aggregated OTU matrices, 
#or distance matrices. 
###########################################################################################
#Read data: 
otu_data <- read.csv("~/data/NN_long_OTU.csv")

#------------------#
#Aggregate abundance data by Substrate
substrate_aggregated <- otu_data %>%
  group_by(Substrate, OTUId) %>%
  summarise(Abundance = sum(Abundance), .groups = 'drop')

#Create a wide format matrix where rows are OTUs and columns are Substrates
substrate_matrix <- substrate_aggregated %>%
  pivot_wider(names_from = Substrate, values_from = Abundance, values_fill = 0) %>%
  column_to_rownames("OTUId") # Set OTUId as rownames again for dissimilarity calculation

#Calculate dissimilarity matrix using Bray-Curtis method to obtain 
#similarity between substrates:
dissimilarity_matrix <- vegdist(t(substrate_matrix), method = "bray")

#Convert dissimilarity matrix back into a dataframe:
dissimilarity_df <- as.data.frame(as.matrix(dissimilarity_matrix))
substrates <- colnames(substrate_matrix)
rownames(dissimilarity_df) <- substrates
colnames(dissimilarity_df) <- substrates

#Perform hierarchical clustering on substrate level:
#This is used for Fig4b (manually annotated and edited in
#Adobe Indesign):
hc <- hclust(as.dist(dissimilarity_df), method = "average") 
plot(hc, labels = rownames(dissimilarity_matrix), xlab = "", sub = "")

################################################################################
#Aggregate abundance data by Categories:
cat_aggregated <- otu_data %>%
  group_by(Category, OTUId) %>%
  summarise(Abundance = sum(Abundance), .groups = 'drop')

#Create a wide format matrix where rows are OTUs and columns are Categories
cat_matrix <- cat_aggregated %>%
  pivot_wider(names_from = Category, values_from = Abundance, values_fill = 0) %>%
  column_to_rownames("OTUId")

#Calculate dissimilarity matrix using Bray-Curtis method to obtain 
#similarity between CATEGORIES:
d_matrix_cat <- vegdist(t(cat_matrix), method = "bray")

#Perform hierarchical clustering on category level.
#This is used for Suppl. Fig 4i.
#(manually annotated and edited in Adobe Indesign):
hc_c <- hclust(as.dist(d_matrix_cat), method = "average") 
plot(hc_c, labels = rownames(d_matrix_cat), 
     main = "Hierarchical Clustering Dendrogram", xlab = "", sub = "")

################################################################################
#==============================NETWORK ANALYSIS================================#
#This part of the script deals with the estimations of substrate- and category 
#based network analysis using igraph and ggraph:

#Calculate the total number of samples per substrate:
total_samples_per_substrate <- otu_data %>%
  group_by(Substrate) %>%
  dplyr::summarize(total_samples = n_distinct(Sample), .groups = 'drop')

#Calculate presence of OTUs in samples taking into account the new calculation
#(Adjust to wanted presence level, 40% used for Supplmentary Fig. 7a), 
#[1/3 more appropriate for core community calculation - see Suppl. methods].
otu_presence <- otu_data %>%
  group_by(Substrate, Species, OTUId) %>%
  dplyr::summarize(presence = sum(Abundance > 0), .groups = 'drop') %>%
  left_join(total_samples_per_substrate, by = "Substrate") %>%
  filter(presence >= 0.4* total_samples) %>% # at least 40% of total samples
  select(Substrate, OTUId, Species) %>%
  distinct() # Remove duplicates if any

#Use the filtered OTUs to sum their abundances:
substrate_aggregated <- otu_data %>%
  semi_join(otu_presence, by = c("Substrate", "OTUId")) %>%
  group_by(Substrate, OTUId) %>%
  summarise(Abundance = sum(Abundance), .groups = 'drop')

#Create a wide format matrix where rows are OTUs and columns are substrates:
substrate_matrix <- substrate_aggregated %>%
  pivot_wider(names_from = Substrate, values_from = Abundance, values_fill = list(Abundance = 0)) %>%
  column_to_rownames("OTUId") # Set OTUId as rownames

#Make the presence/absence matrix:
sub_matrix_pa <- substrate_matrix %>% 
  mutate(across(everything(), ~ ifelse(. > 0, 1, 0)))

#Transpose:
sub_matrix_pa <- t(sub_matrix_pa)

#Calculate row sums and column sums:
row_sums <- rowSums(sub_matrix_pa)
col_sums <- colSums(sub_matrix_pa)

#Sort the rows and columns:
sorted_otu_matrix <- sub_matrix_pa[order(-row_sums), order(-col_sums)]

#Create an edge list for the graph from the OTU matrix:
edge_list <- as.data.frame(which(sorted_otu_matrix == 1, arr.ind = TRUE))
colnames(edge_list) <- c("site", "species")

#Update edge_list site names to match row names:
edge_list$site <- rownames(sorted_otu_matrix)[edge_list$site]

#Create an igraph object:
graph <- graph_from_data_frame(edge_list, directed = FALSE)

#Assign substrate colors only to the site vertices:
V(graph)$color <- "grey"
for (site in rownames(sorted_otu_matrix)) {
  if (site %in% names(substrate_colors)) {
    V(graph)$color[V(graph)$name == site] <- substrate_colors[site]
  }
}

#Add a degree of transparency based on vertex type or connections:
V(graph)$size <- ifelse(V(graph)$name %in% rownames(sorted_otu_matrix), 10, 3)  

#Plot the graph object with ggraph:
ggraph(graph, "fr") +  # "fr" for Fruchterman-Reingold layout
  geom_edge_link0(width = 0.3, color = "grey") +
  geom_node_point(aes(color = color), size = 3.5, alpha = 0.95) +  
  scale_color_identity() +  
  theme_minimal() +
  theme(legend.position = "right")

################################################################################
#Essentially a copy of the above section (run network analyses on category level):

#Calculate the total number of samples per substrate
total_samples_per_substrate_c <- otu_data %>%
  group_by(Category) %>%
  dplyr::summarize(total_samples = n_distinct(Sample), .groups = 'drop')

#Calculate presence of OTUs in samples taking into account the new calculation
otu_presence_c <- otu_data %>%
  group_by(Category, Species, OTUId) %>%
  dplyr::summarize(presence = sum(Abundance > 0), .groups = 'drop') %>%
  left_join(total_samples_per_substrate_c, by = "Category") %>%
  filter(presence >= 0.1 * total_samples) %>%
  select(Category, OTUId, Species) %>%
  distinct()

#Use the filtered OTUs to sum their abundances
cat_aggregated <- otu_data %>%
  semi_join(otu_presence_c, by = c("Category", "OTUId")) %>%
  group_by(Category, OTUId) %>%
  summarise(Abundance = sum(Abundance), .groups = 'drop')

#reate a wide format matrix where rows are OTUs and columns are Substrates
cat_matrix <- cat_aggregated %>%
  pivot_wider(names_from = Category, values_from = Abundance, values_fill = list(Abundance = 0)) %>%
  column_to_rownames("OTUId")

#Presence absence:
cat_matrix_pa <- cat_matrix %>% 
  mutate(across(everything(), ~ ifelse(. > 0, 1, 0)))

#Transpose:
cat_matrix_pa <- t(cat_matrix_pa)

#Calculate row sums and column sums:
row_sums_c <- rowSums(cat_matrix_pa)
col_sums_c <- colSums(cat_matrix_pa)

#Sort the rows and columns:
sorted_otu_matrix_c <- cat_matrix_pa[order(-row_sums_c), order(-col_sums_c)]

#Create an edge list for the graph from the OTU matrix:
edge_list_c <- as.data.frame(which(sorted_otu_matrix_c == 1, arr.ind = TRUE))
colnames(edge_list_c) <- c("site", "species")

# Update edge_list site names to match row names:
edge_list_c$site <- rownames(sorted_otu_matrix_c)[edge_list_c$site]

#Create an igraph object:
graph_c <- graph_from_data_frame(edge_list_c, directed = FALSE)

#Assign substrate colors only to the site vertices:
V(graph_c)$color <- "grey"
for (site in names(category_colors)) {
  if (site %in% names(category_colors)) {
    V(graph_c)$color[V(graph_c)$name == site] <- category_colors[site]
  }
}

# Add a degree of transparency based on vertex type or connections
V(graph_c)$size <- ifelse(V(graph_c)$name %in% rownames(sorted_otu_matrix_c), 10, 3)

#Visual with ggraph:
ggraph(graph_c, "stress", bbox = 40) +
  geom_edge_link0(width = 0.3, color = "grey") +
  geom_node_point(aes(color = color), size = 3.5, alpha = 0.95) + 
  scale_color_identity() +  
  theme_minimal() +
  theme(legend.position = "right")
################################################################################
#This part of the script handles the NESTEDNESS analyses using vegan.
#First on the substrate level:
#Calculate NODF
nested(sorted_otu_matrix, method="NODF")

#Compare against null models:
nulls <- nullmodel(sorted_otu_matrix, N=1000, method="r2dtable") # fixed–fixed
nodf_nulls <- lapply(nulls, nested, method="NODF")

#p-value
obs_nodf <- nested(sorted_otu_matrix, method="NODF")
p_value <- mean(nodf_nulls >= obs_nodf)

# Calculate NODF and compare it to null models
result <- oecosimu(sorted_otu_matrix, nestednodf, method="tswap", nsimul=999)

# Plot the results
plot(nestedtemp(sorted_otu_matrix), names = T, kind = "incid", col = c("white","black"))

#------------------------------------------------------------------------------#

#Then on the category level:
obs_nodf <- nested(sorted_otu_matrix_c, method="NODF")

# Compare to null model
nulls <- nullmodel(sorted_otu_matrix_c, N=1000, method="r2dtable") # fixed–fixed
nodf_nulls <- lapply(nulls, nested, method="NODF")

# Calculate NODF and compare it to null models
result <- oecosimu(sorted_otu_matrix_c, nestednodf, method="tswap", nsimul=999)

# Plot the results
plot(nestedtemp(sorted_otu_matrix_c), names = T, kind = "incid", col = c("white","black"))

################################################################################
#HEATMAPS used in Supplementary Fig. 7 [c (substrate) and f (category)]:
#First for substrate:
# Step 1: Create a pairwise count of shared OTUs
substrate_names <- rownames(sorted_otu_matrix)
shared_otu_matrix <- matrix(0, nrow = length(substrate_names), ncol = length(substrate_names),
                            dimnames = list(substrate_names, substrate_names))

# Fill the matrix with counts of shared OTUs
for (i in 1:length(substrate_names)) {
  for (j in 1:length(substrate_names)) {
    if (i != j) {
      shared_otu_matrix[i, j] <- sum(sorted_otu_matrix[i, ] * sorted_otu_matrix[j, ])
    }
  }
}

#Mask the upper half of the matrix by setting it to NA:
shared_otu_matrix[upper.tri(shared_otu_matrix)] <- NA

#Melt the matrix into long format for ggplot, removing NA values:
shared_otu_melted <- reshape2::melt(shared_otu_matrix, na.rm = TRUE)

#Rename columns for reshape2:
colnames(shared_otu_melted) <- c("Substrate1", "Substrate2", "Shared_OTUs")

#Generate the heatmap:
ggplot(shared_otu_melted, aes(x = Substrate1, y = Substrate2)) +
  geom_tile(aes(fill = Shared_OTUs), color = "white") +
  scale_fill_gradientn(colours = rev(colorspace::terrain_hcl(7))) +
  labs(x = "Substrate",
       y = "Substrate",
       fill = "Shared OTUs") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
################################################################################
#Then for category:
#Create a pairwise count of shared OTUs:
substrate_names <- rownames(sorted_otu_matrix_c)
shared_otu_matrix <- matrix(0, nrow = length(substrate_names), ncol = length(substrate_names),
                            dimnames = list(substrate_names, substrate_names))

#Fill the matrix with counts of shared OTUs:
for (i in 1:length(substrate_names)) {
  for (j in 1:length(substrate_names)) {
    if (i != j) {
      shared_otu_matrix[i, j] <- sum(sorted_otu_matrix_c[i, ] * sorted_otu_matrix_c[j, ])
    }
  }
}

#Mask the upper half of the matrix by setting it to NA
shared_otu_matrix[upper.tri(shared_otu_matrix)] <- NA

#Melt the matrix into long format for ggplot, removing NA values
shared_otu_melted <- reshape2::melt(shared_otu_matrix, na.rm = TRUE)

#Rename columns for reshape2:
colnames(shared_otu_melted) <- c("Substrate1", "Substrate2", "Shared_OTUs")

#Generate the heatmap:
ggplot(shared_otu_melted, aes(x = Substrate1, y = Substrate2)) +
  geom_tile(aes(fill = Shared_OTUs), color = "white") +
  scale_fill_gradientn(colours = rev(colorspace::terrain_hcl(7))) +
  labs(x = "Substrate",
       y = "Substrate",
       fill = "Shared OTUs") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))