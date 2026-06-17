#!/usr/bin/env Rscript

# ==============================================================================
# Pipeline: Sankey Flow Visualization of Genomic dusA Bacterial Distribution
# Author: Zhao Wang 
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. Environment Initialization & Dependency Management
# ------------------------------------------------------------------------------
required_packages <- c("openxlsx", "dplyr", "ggsankey", "ggplot2", "ggsci", "scales")
missing_packages <- required_packages[!(required_packages %in% installed.packages()[, "Package"])]

if (length(missing_packages) > 0) {
  message("Installing missing dependencies dynamically: ", paste(missing_packages, collapse = ", "))
  install.packages(missing_packages, repos = "https://cloud.r-project.org/")
}

library(openxlsx)
library(dplyr)
library(ggsankey)
library(ggplot2)
library(ggsci)
library(scales)

# Define Relative Path Context
# NOTE: 'Dataset_S2.xlsx' originates directly from the Supplementary Materials (Dataset S2) of the manuscript.
INPUT_DATA  <- "Dataset_S2.xlsx"
OUTPUT_PDF  <- "./results/Bacteria_dusA_Int.pdf"

if (!file.exists(INPUT_DATA)) {
  stop(paste("Critical Error: Core genomic dataset missing at target locator:", INPUT_DATA))
}

# Load structural excel sheet
sanky_raw <- read.xlsx(INPUT_DATA)

# ------------------------------------------------------------------------------
# 2. Data Engineering & Feature Mutation
# ------------------------------------------------------------------------------
message("Executing data transformations")

sankey_processed <- sanky_raw %>%
  mutate(
    class_dusA = ifelse(NeighborGene == "Neighbor_Other", Class, NA)
  )

# Extract frequency-sorted Class levels for robust axis indexing
freq_class_df <- as.data.frame(table(sankey_processed$class_dusA)) %>% 
  arrange(desc(Freq))
class_levels <- as.character(freq_class_df[, 1])

# Reshape raw structural metrics into long-format tracking sequences for ggsankey
df_sankey <- sankey_processed %>%
  make_long(class_dusA, NeighborGene, dusA, Gram_stain)

# Dynamically aggregate all expected levels to avoid structural factor dropping
defined_node_levels <- c(
  "negative", "positive", "variable", 
  "DusA_present", "DusA_lacking", 
  "Neighbor_Other", "Neighbor_Integrase", 
  class_levels
)

df_sankey$node <- factor(df_sankey$node, levels = defined_node_levels)

# ------------------------------------------------------------------------------
# 3. High-Quality Vector Graph Rendering (ggplot2 + ggsankey)
# ------------------------------------------------------------------------------
message("Rendering publication-quality Sankey diagram...")

p_sankey <- ggplot(df_sankey, aes(x = x,
                                  next_x = next_x,
                                  node = node,
                                  next_node = next_node,
                                  fill = node,
                                  label = node)) +
  # Construct flows with custom transparency, curvature, and border aesthetics
  geom_sankey(flow.alpha = 0.5, 
              smooth = 8, 
              width = 0.12,
              node.color = "gray30") + 
  geom_sankey_text(size = 5, color = "black", angle = 0, hjust = 1) +
  
  # Coordinate inversion for layout adjustments
  coord_flip() +
  
  # Minimalist publishing theme controls
  theme_void() + 
  theme(
    legend.position = "none",
    panel.grid.major.y = element_blank(),
    axis.text.x = element_text(size = 12, angle = 0, hjust = -1, color = "black", face = "bold"),
    legend.text = element_text(size = 12, face = "bold"),
    legend.title = element_text(size = 14, face = "bold"),
    legend.key.size = unit(0.3, "inches"),
    axis.ticks = element_blank()
  )

# Validate output directory existence prior to file serialization
output_dir <- dirname(OUTPUT_PDF)
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# Export vector asset with high rendering accuracy
ggsave(OUTPUT_PDF, plot = p_sankey, height = 5, width = 8, device = "pdf")
message(paste("Successfully exported asset to ->", OUTPUT_PDF))


# ------------------------------------------------------------------------------
# 4. Data Stratification & Top 5 Genus Selection (Per Class)
# ------------------------------------------------------------------------------
message("Filtering cohorts and aggregating Genus-level frequency matrices...")

# Filter for DusA presence and calculate absolute frequencies
genus_raw <- sankey_processed %>%
  filter(NeighborGene == "Neighbor_Other") %>%
  filter(!is.na(Genus) & !is.na(Class)) %>% # Drop potential unclassified taxonomies
  group_by(Class, Genus) %>%
  summarise(Freq = n(), .groups = "drop")

# Extract the Top 5 high-frequency Genera within each individual Class
genus_filtered <- genus_raw %>%
  group_by(Class) %>%
  slice_max(order_by = Freq, n = 5, with_ties = FALSE) %>%
  mutate(
    Class_Total_Freq = sum(Freq), 
    Class_Genus_Count = n()
  ) %>%
  ungroup() %>%
  # Global reordering based on Class hierarchy and descending frequency
  arrange(desc(Class_Genus_Count), desc(Class_Total_Freq), Class, desc(Freq))

# ------------------------------------------------------------------------------
# 5. Factor Optimization for Publication-Ready Plotting
# ------------------------------------------------------------------------------

# Enforce strict factor level sequences to preserve the newly computed nested order
Genus <- genus_filtered %>%
  mutate(
    Ratio = Freq / sum(Freq),
    Genus = factor(Genus, levels = unique(Genus)),
    Class = factor(Class, levels = unique(Class))
  )

# ------------------------------------------------------------------------------
# 6. High-Standard Visual Optimization & PDF Export
# ------------------------------------------------------------------------------
message("Generating publication-quality horizontal bar tracking vectors...")

p_genus <- ggplot(data = Genus, aes(x = Genus, y = Ratio, fill = Class)) +
  geom_bar(stat = "identity", position = "dodge") +
  # Apply distinct Springfield palette manually
  scale_fill_simpsons() + 
  
  # Structural annotations matching journal layouts
  labs(x = NULL, y = "attB positive (%)") +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0, 0.05, 0)) +
  
  # Theme and element aesthetic fine-tuning
  theme_bw() + 
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.title.y = element_text(size = 12, face = "bold"),
    # Safely apply mapping color matrix across categorical coordinates
    axis.text.x = element_text(size = 15, angle = 45, hjust = 1, color = "black", face = "bold"),
    axis.text.y = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 12, face = "bold"),
    legend.title = element_text(size = 14, face = "bold"),
    legend.key.size = unit(0.3, "inches"),
    axis.ticks = element_blank()
  )

# Export the high-resolution vector layout
output_path <- "./results/Genus.pdf"
ggsave(output_path, plot = p_genus, height = 4, width = 20, device = "pdf")

message(paste("Successfully exported structural matrix bar asset ->", output_path))
message("NOTICE FOR POST-PROCESSING: The exported PDF is vector-compliant. Please open it in Adobe Illustrator for final aesthetic refinements (e.g., text alignment checks, boundary padding, and composite figure multi-panel assembly).")