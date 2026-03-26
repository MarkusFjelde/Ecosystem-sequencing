##########################################################################################
#This script contains all global variables needed for plotting of figures, and
#in addition all libraries/dependencies need to run all scripts contained in the 
#repository.
###########################################################################################
library(wesanderson); library(pals); library(ggpubr); library(vegan); library(patchwork); 
library(devtools); library(lmtest); library(car); library(rstatix); library(broom)
library(tidyverse); library(readxl); library(tidyr); library(stringr); library(ggrepel);
library(gamlss); library(glmmTMB); library(DHARMa); library(ggplot2); library(plotrix)
library(broom.mixed); library(ggeffects); library(MicroNiche); library(tidyverse); library(colorspace);
library(emmeans); library(scales); library(forcats); library(ggside); library(gplots);library(ggordiplots)
library(ragg); library(dendextend); library(reshape2); library(ggraph); library(tidygraph);
library(igraph); library(graphlayouts); library(oaqc); library(ggnewscale); library(pheatmap)
############################################################################################

#Substrate colors:
substrate_colors <- c(
  "Cone" = "chocolate1",
  "Soil_litter" = "coral2",
  "Soil_organic" = "coral4",
  "Roots" = "burlywood4",
  "Fauna" = "darkgoldenrod4",
  "Pschreberi_A" = "limegreen",
  "Pschreberi_B" = "darkolivegreen4",
  "Hsplendens_A" = "darkseagreen3",
  "Hsplendens_B" = "darkseagreen4",
  "Vmyrtillus_A" = "mediumspringgreen",
  "Vmyrtillus_B" = "navajowhite",
  "Afelxuosa_A" = "olivedrab3",
  "Afelxuosa_B" = "navajowhite3",
  "Surface" = "antiquewhite3",
  "Bark" = "antiquewhite4",
  "Living_core" = "khaki1",
  "Needles" = "darkgreen",
  "Deadwood" = "yellow3",
  "Fpinicola" = "violetred2",
  "Tabietinum" = "plum1",
  "Hphysodes" = "thistle",
  "Udasopoga" = "slategray1",
  "Pond" = "royalblue1",
  "Stream" = "turquoise3",
  "Aerial_spores" = "paleturquoise1",
  "Moose_drops" = "gray20"
)

#Substrate category colors: 
category_colors <- c(
  "SOIL" = "lightsalmon4",
  "GROUND VEGETATION" = "mediumseagreen",
  "TREES" = "olivedrab4",
  "FECES" = "black",
  "AERIAL-AQUATIC" = "mediumturquoise"
)

#This is the final ordering of substrates:
final_order <- c("Fauna", "Soil_litter","Soil_organic", "Roots", "Afelxuosa_A", 
                 "Afelxuosa_B", "Vmyrtillus_A", "Vmyrtillus_B", "Hsplendens_A",
                 "Hsplendens_B", "Pschreberi_A", "Pschreberi_B", "Surface", "Bark",
                 "Hphysodes", "Udasopoga", "Fpinicola", "Tabietinum", "Deadwood",
                 "Living_core", "Cone", "Needles", "Aerial_spores", "Pond",
                 "Stream","Moose_drops"
)

#Colors for phylum:
phylum_colors <- c(
  "Ascomycota" = "#00A08A",
  "Basidiomycota" = "#F98400",
  "Chytridiomycota" = "#E6A0C4",
  "Mucoromycota" = "#CCBA72",
  "Mortierellomycota" = "#C6CDF7",
  "Rozellomycota" = "#550370",
  "Monoblepharomycota" = "turquoise",
  "Fungi_phy_Incerta_sedis" = "#8D8680",
  "Other" = "gray80"
)

#Order of phyla:
phylum_order <- names(phylum_colors)

#Colors for classes:
class_colors <- c(
  "Pucciniomycetes" = "#393B79", # Example color
  "Agaricomycetes" = "#5254A3",  # Example color
  "Tremellomycetes" = "#6B6ECF",  # Example color
  "Malasseziomycetes" = "#A55194", # Example color
  "Exobasidiomycetes" = "#7B4173", # Example color
  "Microbotryomycetes" = "#DE9ED6", # Example color
  "Archaeorhizomycetes" = "#637939", # Yellow-green
  "Dothideomycetes" = "#8CA252", # Yellow-green
  "Eurotiomycetes" = "#B5CF6B", # Yellow-green
  "Leotiomycetes" = "#CEDB9C", # Yellow-green
  "Lecanoromycetes" = "#8C6D31", # Yellow-green
  "Saccharomycetes" = "#BD9E39", # Yellow-green
  "Pezizomycetes" = "#E7BA52", # Yellow-green
  "Sordariomycetes" = "#E7CB94", # Yellow-green
  "Umbelopsidomycetes" = "#843C39", # Mucoromycota - Example color
  "Mortierellomycetes" = "#AD494A", # Mortierellomycota - Example color
  "Rhizophydiomycetes" = "#D6616B", # Chytridiomycota - Example color
  # You can continue to add as needed
  "Unclassified" = "#8D8680",
  "Other" = "gray80"        # Custom color for Other
)

#Order of classes:
class_order <- names(class_colors)

#Paired colors:
paircols <- wes_palette("Zissou1")
