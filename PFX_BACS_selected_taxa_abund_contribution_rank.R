# Script to plot relative abundance of pre-defined ESVs of interest
# across treatment groups/timepoints from 16S SSU rRNA amplicon sequencing data
# to create figures
# Figure 3
# Figure S2
# Figure S7
# Figure S9
# Figure S10

# Code written with the help of Anthropic's Claude LLM

setwd("/home/pacifica/R/antarctica/S03/big_experiment/")

# Load required libraries
library(tidyverse)  # For data manipulation and visualization
library(gridExtra)  # For arranging multiple plots
library(grid)       # For grid graphics functions
library(vegan)      # For SIMPER analysis of compositional dissimilarity

# Define input file paths (update these to match your file locations)
count_table_path <- "ESV_table_PFX_2025.csv"
taxonomy_table_path <- "ESV_taxonomy_PFX_2025.csv"
metadata_path <- "Metadata_PFX_2025.csv"


# Read in the data
count_data <- read.csv(count_table_path, row.names = 1)
taxonomy_data <- read.csv(taxonomy_table_path, row.names = 1)
metadata <- read.csv(metadata_path, row.names = 1)

# Add sample names as a column in metadata
metadata$Sample <- rownames(metadata)

# 1. Filter for only the specified groups (in alphabetical order)
specified_groups <- c("BB.0", "BO.1", "BO.2", "OO.0", "OB.1", "OB.2")

# Create a new column in metadata that combines Order and Timing
metadata$Group <- paste(metadata$Order, metadata$Timing, sep = ".")

# Filter metadata to include only the specified groups
filtered_metadata <- metadata %>%
  filter(Group %in% specified_groups)

# Get sample names for the filtered groups
filtered_samples <- filtered_metadata$Sample

# Filter count data to include only those samples
filtered_counts <- count_data[, filtered_samples]

# 2. Calculate percent abundance for each ESV in each sample
# (computed once across all filtered samples -- a sample's percent abundance
# only depends on that sample's own column total, so it does not need to be
# recalculated separately within each group)
calculate_percent_abundance <- function(count_matrix) {
  sample_totals <- colSums(count_matrix)
  percent_matrix <- count_matrix / rep(sample_totals, each = nrow(count_matrix)) * 100
  return(percent_matrix)
}

percent_abundance <- calculate_percent_abundance(filtered_counts)

# 3. Function to format genus names by removing text after first "_"
format_genus <- function(genus_name) {
  if(is.na(genus_name) || genus_name == "") {
    return("Unknown")
  }
  # Split by underscore and take the first part
  parts <- strsplit(genus_name, "_")[[1]]
  return(parts[1])
}

# 4. Define the pre-determined set of taxa to plot, in the desired display order
target_esvs <- c("ESV_1", "ESV_18", "ESV_5", "ESV_6", "ESV_4", "ESV_2")

# Check that all target ESVs are present in the count table; warn if not
missing_esvs <- setdiff(target_esvs, rownames(filtered_counts))
if (length(missing_esvs) > 0) {
  warning(paste("The following target ESVs were not found in the count table and will be skipped:",
                paste(missing_esvs, collapse = ", ")))
  target_esvs <- intersect(target_esvs, rownames(filtered_counts))
}

# Create a mapping of ESV to a fixed rank/order (used to control x-axis ordering)
esv_rank_map <- data.frame(
  ESV = target_esvs,
  Rank = seq_along(target_esvs)
)

# 5. Prepare the dataset for all groups, using the same fixed taxon list in every group
all_groups_data <- data.frame()

for (group in specified_groups) {
  # Get samples for this group
  group_samples <- filtered_metadata %>%
    filter(Group == group) %>%
    pull(Sample)
  
  # Get sample-level data for the target ESVs
  for (sample in group_samples) {
    sample_percent <- percent_abundance[target_esvs, sample]
    
    # Create sample dataframe with the fixed taxon order
    sample_df <- data.frame(
      ESV = target_esvs,
      Sample = sample,
      Group = group,
      PercentAbundance = sample_percent
    )
    
    # Join with the rank mapping to ensure consistent ordering
    sample_df <- left_join(sample_df, esv_rank_map, by = "ESV")
    
    # Add taxonomic information
    sample_df$Phylum <- sapply(
      sample_df$ESV,
      function(esv) {
        if(esv %in% rownames(taxonomy_data)) {
          return(taxonomy_data[esv, "Phylum"])
        } else {
          return("Unknown")
        }
      }
    )
    
    sample_df$Genus <- sapply(
      sample_df$ESV,
      function(esv) {
        if(esv %in% rownames(taxonomy_data)) {
          genus <- taxonomy_data[esv, "Genus"]
          return(format_genus(genus))  # Format genus name
        } else {
          return("Unknown")
        }
      }
    )
    
    # Create new x-axis label format: "ESV_number: Genus"
    sample_df$ESV_Genus <- paste(sample_df$ESV, sample_df$Genus, sep = ": ")
    
    # Add to the combined dataset
    all_groups_data <- rbind(all_groups_data, sample_df)
  }
}

# 6. Set the correct order for the Group factor and create descriptive labels
# Define the desired order of groups (these encode timepoint within each
# treatment lineage: BB.0 -> BO.1 -> BO.2 is the black-origin lineage,
# OO.0 -> OB.1 -> OB.2 is the orange-origin lineage)
group_order <- c("BB.0", "BO.1", "BO.2", "OO.0", "OB.1", "OB.2")

# Create a named vector for group labels
group_labels <- c(
  "BB.0" = "A. Black mat before experiment",
  "BO.1" = "B. Black then orange mat after 1 season",
  "BO.2" = "C. Black then orange mat after 2 seasons",
  "OO.0" = "D. Orange mat before experiment",
  "OB.1" = "E. Orange then black mat after 1 season",
  "OB.2" = "F. Orange then black mat after 2 seasons"
)

# Convert Group to a factor with the specified order
all_groups_data$Group <- factor(all_groups_data$Group, levels = group_order)

# Make Phylum a factor with all possible levels
all_groups_data$Phylum <- factor(all_groups_data$Phylum)

# 7. Create individual plots for each group with proper x-axis ordering

# First, determine the overall y-axis range across all groups, for consistent
# scaling so the panels are directly comparable
y_range <- range(all_groups_data$PercentAbundance, na.rm = TRUE)
y_limits <- c(0, max(y_range) * 1.05)  # Add 5% padding at the top

# Get all unique phyla across all groups for consistent color mapping
all_phyla <- unique(all_groups_data$Phylum)
all_phyla <- sort(all_phyla[!is.na(all_phyla)])  # Sort for consistency

# Create consistent color palette for all phyla
paul_tol_colors <- c("#332288", "#88CCEE", "#44AA99", "#117733", "#DDCC77", "#CC6677")
if(length(all_phyla) <= 6) {
  phylum_colors <- paul_tol_colors[1:length(all_phyla)]
} else {
  # If more than 6 phyla, use viridis to get more colors
  phylum_colors <- viridis::viridis(length(all_phyla), option = "D")
}
names(phylum_colors) <- all_phyla

create_group_plot <- function(group_name, data, group_labels, y_limits, phylum_colors, show_legend = FALSE) {
  # Filter data for this specific group
  group_data <- data %>%
    filter(Group == group_name) %>%
    arrange(Rank)
  
  # Create factor with correct order based on the fixed taxon order
  group_data$ESV_Genus_ordered <- factor(group_data$ESV_Genus,
                                         levels = unique(group_data$ESV_Genus))
  
  # Create the plot
  p <- ggplot(group_data, aes(x = ESV_Genus_ordered, y = PercentAbundance,
                              fill = Phylum, color = Phylum)) +
    geom_boxplot(alpha = 0.7) +
    geom_jitter(width = 0.2, alpha = 0.6) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
      plot.title = element_text(hjust = 0.5, size = 7, face = "bold"),
      legend.position = if(show_legend) "bottom" else "none",
      legend.title = element_text(size = 6, face = "bold"),
      panel.border = element_rect(color = "lightgrey", fill = NA, linewidth = 0.5)
    ) +
    labs(
      x = "",
      y = "% Abundance",
      title = group_labels[group_name],
      fill = "Phylum",
      color = "Phylum"
    ) +
    scale_y_continuous(limits = y_limits, labels = scales::percent_format(scale = 1)) +
    scale_fill_manual(values = phylum_colors, limits = names(phylum_colors)) +
    scale_color_manual(values = phylum_colors, limits = names(phylum_colors)) +
    guides(
      fill = guide_legend(override.aes = list(alpha = 1)),
      color = guide_legend(override.aes = list(alpha = 1))
    )
  
  return(p)
}

# Create individual plots for each group
plot_list <- list()
for(i in seq_along(group_order)) {
  group_name <- group_order[i]
  # Don't show legend on any individual plot
  plot_list[[i]] <- create_group_plot(group_name, all_groups_data, group_labels,
                                      y_limits, phylum_colors, show_legend = FALSE)
}

# Create a separate legend plot
# Create dummy data with all phyla
dummy_data <- data.frame(
  ESV_Genus_ordered = rep("Dummy", length(all_phyla)),
  PercentAbundance = rep(0, length(all_phyla)),
  Phylum = factor(all_phyla, levels = all_phyla)
)

# Create dummy plot just for extracting complete legend
legend_plot <- ggplot(dummy_data, aes(x = ESV_Genus_ordered, y = PercentAbundance,
                                      fill = Phylum, color = Phylum)) +
  geom_point() +  # Just need some geom to create the legend
  scale_fill_manual(values = phylum_colors, limits = names(phylum_colors)) +
  scale_color_manual(values = phylum_colors, limits = names(phylum_colors)) +
  theme(legend.position = "bottom") +
  labs(fill = "Phylum", color = "Phylum") +
  guides(
    fill = guide_legend(override.aes = list(alpha = 1, shape = 22, size = 4)),
    color = guide_legend(override.aes = list(alpha = 1, shape = 22, size = 4))
  )

legend_only <- ggpubr::get_legend(legend_plot)

# Arrange plots in a 3x2 grid with legend at the bottom
combined_plot <- grid.arrange(
  plot_list[[1]], plot_list[[2]], plot_list[[3]],
  plot_list[[4]], plot_list[[5]], plot_list[[6]],
  legend_only,
  ncol = 3,
  nrow = 3,
  layout_matrix = rbind(c(1, 2, 3),
                        c(4, 5, 6),
                        c(7, 7, 7)),  # Legend spans all 3 columns
  heights = c(4, 4, 1)  # Make legend row shorter
)

# Print the combined plot
print(combined_plot)

# Save the combined plot
ggsave(
  "selected_taxa_abundance_by_group.pdf",
  combined_plot,
  width = 9,
  height = 6
)

# ============================================================
# FIGURE 3 MAIN TEXT: Abundance of each taxon over time, colored by mat lineage
# Each panel is one taxon; x-axis is the timepoint (0, 1, 2); points are
# colored/filled by which mat color the plot originated from:
#   - Black mat origin (BB.0, BO.1, BO.2): black outline, gray fill
#   - Orange mat origin (OO.0, OB.1, OB.2): orange outline, orange fill
# ============================================================

# Derive Timing (0, 1, 2) and mat lineage directly from the Group labels
# already present in all_groups_data (e.g. "BO.1" -> Timing = 1, lineage
# determined by the first letter of the group code)
trajectory_data <- all_groups_data %>%
  mutate(
    Timing = as.numeric(sub("^[A-Za-z]+\\.", "", as.character(Group))),
    Lineage = ifelse(substr(as.character(Group), 1, 1) == "B",
                     "Black mat origin", "Orange mat origin")
  )

trajectory_data$Lineage <- factor(trajectory_data$Lineage,
                                  levels = c("Black mat origin", "Orange mat origin"))

# Keep taxon panels in the same fixed order used in Figure 1
trajectory_data <- trajectory_data %>% arrange(Rank)
trajectory_data$ESV_Genus <- factor(trajectory_data$ESV_Genus,
                                    levels = unique(trajectory_data$ESV_Genus))

# Define point colors (outline) and fills per lineage
lineage_colors <- c("Black mat origin" = "black", "Orange mat origin" = "darkorange3")
lineage_fills  <- c("Black mat origin" = "gray60", "Orange mat origin" = "orange")

trajectory_plot <- ggplot(trajectory_data, aes(x = Timing, y = PercentAbundance,
                                               color = Lineage, fill = Lineage)) +
  geom_point(shape = 21, size = 2.5, alpha = 0.85, stroke = 0.6,
             position = position_jitter(width = 0.08, height = 0)) +
  stat_summary(fun = mean, geom = "line", aes(group = Lineage), linewidth = 0.6) +
  facet_wrap(~ ESV_Genus, ncol = 3, scales = "free_y") +
  scale_x_continuous(breaks = c(0, 1, 2)) +
  scale_color_manual(values = lineage_colors) +
  scale_fill_manual(values = lineage_fills) +
  theme_minimal() +
  theme(
    strip.text = element_text(size = 8, face = "bold"),
    legend.position = "bottom",
    legend.title = element_blank(),
    panel.border = element_rect(color = "lightgrey", fill = NA, linewidth = 0.5)
  ) +
  labs(
    x = "Timepoint (season)",
    y = "% Abundance",
    title = "Abundance of selected taxa over time by mat origin"
  )

# Print the trajectory plot
print(trajectory_plot)

# Save the trajectory plot
ggsave(
  "selected_taxa_trajectories_by_lineage.pdf",
  trajectory_plot,
  width = 9,
  height = 6
)

# ============================================================
# FIGURE S7: Rank ESVs by their contribution to compositional
# dissimilarity among groups (SIMPER analysis)
# ============================================================
# SIMPER (SIMilarity PERcentages) decomposes the average Bray-Curtis
# dissimilarity between each pair of groups into the contribution of
# each individual ESV, letting us identify and rank which taxa are
# driving compositional differences among the treatment groups. This
# uses the full ESV table (not just the six taxa highlighted above).

# Build a samples x ESVs relative-abundance matrix from all filtered samples
simper_matrix <- t(percent_abundance)

# Drop any ESVs that are absent across all filtered samples (all zero),
# since these contribute nothing to dissimilarity
simper_matrix <- simper_matrix[, colSums(simper_matrix) > 0]

# Match each sample (row) to its group, in the same order as the matrix rows
simper_groups <- filtered_metadata$Group[match(rownames(simper_matrix), filtered_metadata$Sample)]

# Run SIMPER analysis (Bray-Curtis dissimilarity by default). This
# automatically performs every pairwise comparison among the groups.
# permutations = 999 gives a p-value for each species' contribution
# within each comparison; lower this (or set to 0) for a faster run.
set.seed(42)
simper_result <- simper(simper_matrix, group = simper_groups, permutations = 999)
simper_summary <- summary(simper_result, ordered = TRUE)

# Combine the per-comparison result tables (one per pair of groups) into
# a single long-format data frame
simper_combined <- map_dfr(names(simper_summary), function(comp_name) {
  df <- as.data.frame(simper_summary[[comp_name]])
  df$ESV <- rownames(df)
  df$Comparison <- comp_name
  df
})

# Convert each ESV's raw "average" dissimilarity contribution into a
# proportion of that comparison's total dissimilarity, so contributions
# are on a comparable 0-100% scale across all pairwise comparisons
simper_combined <- simper_combined %>%
  group_by(Comparison) %>%
  mutate(ContributionProportion = average / sum(average)) %>%
  ungroup()

# Rank ESVs overall by their mean contribution across all pairwise
# group comparisons
esv_dissimilarity_rank <- simper_combined %>%
  group_by(ESV) %>%
  summarise(
    MeanContributionPct = mean(ContributionProportion, na.rm = TRUE) * 100,
    MaxContributionPct = max(ContributionProportion, na.rm = TRUE) * 100,
    NComparisons = n(),
    MeanP = mean(p, na.rm = TRUE)
  ) %>%
  arrange(desc(MeanContributionPct))

# Add taxonomic information and flag whether each ESV is one of the six
# taxa of interest highlighted earlier in the script, for cross-reference
esv_dissimilarity_rank$Phylum <- sapply(
  esv_dissimilarity_rank$ESV,
  function(esv) if (esv %in% rownames(taxonomy_data)) taxonomy_data[esv, "Phylum"] else "Unknown"
)
esv_dissimilarity_rank$Genus <- sapply(
  esv_dissimilarity_rank$ESV,
  function(esv) if (esv %in% rownames(taxonomy_data)) format_genus(taxonomy_data[esv, "Genus"]) else "Unknown"
)
esv_dissimilarity_rank$TargetTaxon <- esv_dissimilarity_rank$ESV %in% target_esvs

# View the top 20 ESVs driving dissimilarity among groups
print(head(esv_dissimilarity_rank, 20))

# Save the full ranked table to file
write.csv(esv_dissimilarity_rank, "esv_dissimilarity_contributions.csv", row.names = FALSE)

# Visualize the top contributing ESVs
top_n_simper <- 15
simper_plot_data <- esv_dissimilarity_rank %>%
  slice_max(MeanContributionPct, n = top_n_simper) %>%
  mutate(
    ESV_Genus = paste(ESV, Genus, sep = ": "),
    ESV_Genus = factor(ESV_Genus, levels = rev(ESV_Genus))
  )

# Build a color palette covering whichever phyla appear among the top
# contributors (these may differ from the phyla among the six target taxa)
simper_phyla <- sort(unique(na.omit(simper_plot_data$Phylum)))
if (length(simper_phyla) <= 6) {
  simper_phylum_colors <- paul_tol_colors[1:length(simper_phyla)]
} else {
  simper_phylum_colors <- viridis::viridis(length(simper_phyla), option = "D")
}
names(simper_phylum_colors) <- simper_phyla

simper_plot <- ggplot(simper_plot_data, aes(x = ESV_Genus, y = MeanContributionPct, fill = Phylum)) +
  geom_col(alpha = 0.85) +
  coord_flip() +
  scale_fill_manual(values = simper_phylum_colors) +
  theme_minimal() +
  theme(
    legend.position = "right",
    axis.text.y = element_text(size = 8)
  ) +
  labs(
    x = "",
    y = "Mean contribution to dissimilarity (%)",
    title = paste("Top", top_n_simper, "ESVs contributing to compositional dissimilarity among groups"),
    fill = "Phylum"
  )

print(simper_plot)

ggsave(
  "esv_dissimilarity_contribution_ranking.pdf",
  simper_plot,
  width = 8,
  height = 6
)


# ============================================================
# FIGURE S2: Relative abundance of ESV_18 (Nostoc) across ALL groups
# in the metadata (not just the six groups used in Figures 1-2)
# ============================================================

focal_esv <- "ESV_18"

# Use every sample that is in both the metadata and the count table,
# rather than the filtered six-group subset used earlier
all_metadata <- metadata %>%
  dplyr::filter(!is.na(Order), !is.na(Timing))
all_samples <- intersect(all_metadata$Sample, colnames(count_data))
all_counts  <- count_data[, all_samples]

# Percent abundance relative to each sample's own total
all_percent <- calculate_percent_abundance(all_counts)

# Group order: the six original groups first (in their usual order), then
# every other group (AL, NO, OO.1, OO.2, BB.1, BB.2, ...) alphabetically
other_groups <- sort(setdiff(unique(all_metadata$Group), specified_groups))
all_group_order <- c(intersect(specified_groups, all_metadata$Group), other_groups)

focal_data <- data.frame(
  Sample = colnames(all_percent),
  PercentAbundance = as.numeric(all_percent[focal_esv, ])
) %>%
  left_join(all_metadata %>% dplyr::select(Sample, Group), by = "Sample") %>%
  mutate(
    Group = factor(Group, levels = all_group_order),
    Lineage = case_when(
      substr(as.character(Group), 1, 1) == "B" ~ "Black mat origin",
      substr(as.character(Group), 1, 1) == "O" ~ "Orange mat origin",
      TRUE                                     ~ "Other"
    ),
    Lineage = factor(Lineage, levels = c("Black mat origin", "Orange mat origin", "Other"))
  )

# Build the "ESV_18: Genus" label from the taxonomy table
focal_genus <- if (focal_esv %in% rownames(taxonomy_data)) {
  format_genus(taxonomy_data[focal_esv, "Genus"])
} else {
  "Unknown"
}
focal_label <- paste(focal_esv, focal_genus, sep = ": ")

# Colors: consistent with Figure 2 for black/orange lineages, plus a neutral
# color for the remaining groups (e.g. AL, NO)
lineage_colors <- c("Black mat origin" = "black",
                    "Orange mat origin" = "darkorange3",
                    "Other" = "steelblue4")
lineage_fills  <- c("Black mat origin" = "gray60",
                    "Orange mat origin" = "orange",
                    "Other" = "lightsteelblue")

focal_plot <- ggplot(focal_data,
                     aes(x = Group, y = PercentAbundance,
                         color = Lineage, fill = Lineage)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) +   # outliers shown via jitter
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 0.8, shape = 21, color = "black") +
  scale_y_continuous(labels = scales::percent_format(scale = 1),
                     limits = c(0, NA),
                     expand = expansion(mult = c(0, 0.05))) +
  scale_x_discrete(drop = FALSE) +
  scale_color_manual(values = lineage_colors) +
  scale_fill_manual(values = lineage_fills) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "bottom",
    legend.title = element_blank(),
    panel.border = element_rect(color = "lightgrey", fill = NA, linewidth = 0.5)
  ) +
  labs(
    x = "",
    y = "% Abundance",
    title = paste("Relative abundance of", focal_label, "across all experimental groups")
  )

print(focal_plot)

ggsave(
  "Fig_S2.png",
  focal_plot,
  width = 10,
  height = 6,
  dpi = 300,
  bg = "white"
)

# ============================================================
# FIGURE S9: "Sediment" ESVs -- present in NO but absent from the baseline groups
# ============================================================
# Sediment = ESVs detected (> 0 reads) in at least one sample of ANY NO group,
#            AND not detected in any sample of OO.0, BB.0 or AL.0.
# For every sample/group we then quantify:
#   (a) % of ESVs     : of the ESVs detected, what % belong to the ESV set
#   (b) % abundance   : what % of total relative abundance comes from the set
# Builds on all_metadata / all_counts / all_percent / all_group_order from
# the Figure S2 section above (i.e. ALL groups in the metadata).

# Group of every column in the count table
sample_group <- as.character(all_metadata$Group[match(colnames(all_counts), all_metadata$Sample)])

# Groups to report (only those with samples). x-axis order: black-mat blocks
# (BB then BO), then orange-mat blocks (OO then OB), each by timepoint, then
# any remaining groups (e.g. AL, NO) alphabetically.
order_prefix_order <- c("BB", "BO", "OO", "OB")
groups_present     <- unique(sample_group[!is.na(sample_group)])
group_prefix       <- sub("\\..*$", "", groups_present)
group_timing       <- suppressWarnings(as.numeric(sub("^[^.]*\\.", "", groups_present)))
prefix_rank        <- match(group_prefix, order_prefix_order, nomatch = length(order_prefix_order) + 1)
report_group_order <- groups_present[order(prefix_rank, group_prefix, group_timing, groups_present)]

# Lineage assignment, consistent with Figures 2 and S2
assign_lineage <- function(group) {
  lin <- case_when(
    substr(as.character(group), 1, 1) == "B" ~ "Black mat origin",
    substr(as.character(group), 1, 1) == "O" ~ "Orange mat origin",
    TRUE                                     ~ "Other"
  )
  factor(lin, levels = c("Black mat origin", "Orange mat origin", "Other"))
}

# ---------------------------------------------------------------------------
# Helper: for a given set of ESVs, compute per-sample and per-group
# % of ESVs and % relative abundance belonging to the set, write both tables,
# and build the two-panel boxplot. Used for both Sediment and Ice ESVs.
#   esv_set     : character vector of ESV names in the set
#   set_name    : label used in column names, titles and file names
#   ref_groups  : groups to shade as reference (source / zero-by-definition)
#   subtitle    : plot subtitle describing how the set was defined
# ---------------------------------------------------------------------------
quantify_esv_set <- function(esv_set, set_name, ref_groups, subtitle) {
  
  in_set   <- rownames(all_counts) %in% esv_set
  detected <- all_counts > 0
  
  # Per-sample table
  per_sample <- data.frame(
    Sample          = colnames(all_counts),
    Group           = sample_group,
    ESVsDetected    = colSums(detected),
    SetESVsDetected = colSums(detected[in_set, , drop = FALSE]),
    PctAbundanceSet = colSums(all_percent[in_set, , drop = FALSE]),
    row.names = NULL
  ) %>%
    filter(Group %in% report_group_order) %>%
    mutate(
      PctESVsSet         = 100 * SetESVsDetected / ESVsDetected,
      Group              = factor(Group, levels = report_group_order),
      ReferenceGroup     = as.character(Group) %in% ref_groups,
      Lineage            = assign_lineage(Group)
    ) %>%
    dplyr::select(Sample, Group, ReferenceGroup, Lineage, ESVsDetected,
                  SetESVsDetected, PctESVsSet, PctAbundanceSet) %>%
    arrange(Group, Sample)
  
  # Pooled (group-wide) ESV counts
  pooled <- map_dfr(report_group_order, function(g) {
    det <- rowSums(all_counts[, sample_group == g, drop = FALSE] > 0) > 0
    tibble(
      Group                   = g,
      PooledESVsDetected      = sum(det),
      PooledSetESVsDetected   = sum(det & in_set),
      PooledPctESVsSet        = 100 * PooledSetESVsDetected / PooledESVsDetected,
      PctOfSetFoundInGroup    = 100 * PooledSetESVsDetected / length(esv_set)
    )
  })
  
  # Group summary table
  summary_tbl <- per_sample %>%
    group_by(Group, ReferenceGroup) %>%
    summarise(
      NSamples              = n(),
      MeanPctESVsSet        = mean(PctESVsSet, na.rm = TRUE),
      SDPctESVsSet          = sd(PctESVsSet, na.rm = TRUE),
      MeanPctAbundanceSet   = mean(PctAbundanceSet, na.rm = TRUE),
      SDPctAbundanceSet     = sd(PctAbundanceSet, na.rm = TRUE),
      MedianPctAbundanceSet = median(PctAbundanceSet, na.rm = TRUE),
      MinPctAbundanceSet    = min(PctAbundanceSet, na.rm = TRUE),
      MaxPctAbundanceSet    = max(PctAbundanceSet, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(Group = as.character(Group)) %>%
    left_join(pooled, by = "Group") %>%
    mutate(Group = factor(Group, levels = report_group_order)) %>%
    arrange(Group)
  
  # Rename the generic "Set" columns to the set's name (e.g. PctESVsSediment)
  rename_set <- function(df) {
    names(df) <- sub("Set", set_name, names(df), fixed = TRUE)
    df
  }
  per_sample  <- rename_set(per_sample)
  summary_tbl <- rename_set(summary_tbl)
  
  print(summary_tbl %>% mutate(across(where(is.numeric), ~ round(.x, 2))), width = Inf)
  write.csv(per_sample,  paste0(set_name, "_ESV_share_by_sample.csv"), row.names = FALSE)
  write.csv(summary_tbl, paste0(set_name, "_ESV_share_by_group.csv"),  row.names = FALSE)
  
  # Two-panel boxplot: % of ESVs and % relative abundance
  long <- per_sample %>%
    dplyr::select(Sample, Group, Lineage,
                  PctESVs = paste0("PctESVs", set_name),
                  PctAbundance = paste0("PctAbundance", set_name)) %>%
    pivot_longer(c(PctESVs, PctAbundance), names_to = "Metric", values_to = "Pct") %>%
    mutate(Metric = factor(Metric,
                           levels = c("PctESVs", "PctAbundance"),
                           labels = c(paste0("% of detected ESVs that are ", set_name, " ESVs"),
                                      paste0("% relative abundance from ", set_name, " ESVs"))))
  
  # Shade the reference columns
  shading <- tibble(Group = factor(report_group_order, levels = report_group_order)) %>%
    mutate(x = as.numeric(Group)) %>%
    filter(as.character(Group) %in% ref_groups)
  
  p <- ggplot(long, aes(x = Group, y = Pct, color = Lineage, fill = Lineage)) +
    geom_rect(data = shading, inherit.aes = FALSE,
              aes(xmin = x - 0.5, xmax = x + 0.5, ymin = -Inf, ymax = Inf),
              fill = "gray93") +
    geom_boxplot(alpha = 0.6, outlier.shape = NA) +
    geom_jitter(width = 0.15, height = 0, size = 1.8, alpha = 0.8, shape = 21, color = "black") +
    facet_wrap(~ Metric, ncol = 1, scales = "free_y") +
    scale_y_continuous(labels = scales::percent_format(scale = 1),
                       limits = c(0, NA),
                       expand = expansion(mult = c(0, 0.05))) +
    scale_x_discrete(drop = FALSE) +
    scale_color_manual(values = lineage_colors, drop = FALSE) +
    scale_fill_manual(values = lineage_fills, drop = FALSE) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      strip.text = element_text(size = 9, face = "bold"),
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 9),
      legend.position = "bottom",
      legend.title = element_blank(),
      panel.border = element_rect(color = "lightgrey", fill = NA, linewidth = 0.5)
    ) +
    labs(
      x = "", y = "",
      title = paste("Contribution of", set_name, "ESVs to each group"),
      subtitle = subtitle
    )
  
  list(per_sample = per_sample, summary = summary_tbl, plot = p)
}

# --- Define the Sediment set ------------------------------------------------

# "NO groups" = every Group whose Order is "NO" (e.g. NO.0, NO.1, ...)
no_groups <- sort(unique(all_metadata$Group[all_metadata$Order == "NO"]))
if (length(no_groups) == 0) stop("No groups with Order == 'NO' found in the metadata.")

# Baseline groups in which Sediment ESVs must be absent
baseline_groups <- c("OO.0", "BB.0", "AL.0")
missing_baseline <- setdiff(baseline_groups, all_metadata$Group)
if (length(missing_baseline) > 0) {
  warning(paste("Baseline group(s) not found in the metadata:",
                paste(missing_baseline, collapse = ", ")))
}

no_samples       <- colnames(all_counts)[sample_group %in% no_groups]
baseline_samples <- colnames(all_counts)[sample_group %in% baseline_groups]

present_in_no       <- rowSums(all_counts[, no_samples, drop = FALSE] > 0) > 0
present_in_baseline <- rowSums(all_counts[, baseline_samples, drop = FALSE] > 0) > 0

sediment_esvs <- rownames(all_counts)[present_in_no & !present_in_baseline]

cat("NO groups:", paste(no_groups, collapse = ", "), "(", length(no_samples), "samples )\n")
cat("Baseline groups:", paste(intersect(baseline_groups, sample_group), collapse = ", "),
    "(", length(baseline_samples), "samples )\n")
cat("ESVs present in NO:", sum(present_in_no), "\n")
cat("  ...of which absent from all baseline samples (Sediment):", length(sediment_esvs), "\n")
if (length(sediment_esvs) == 0) stop("The Sediment ESV set is empty -- nothing to quantify.")

# --- Tables + figure for Sediment ESVs --------------------------------------

sediment_results <- quantify_esv_set(
  esv_set    = sediment_esvs,
  set_name   = "Sediment",
  ref_groups = c(no_groups, baseline_groups),
  subtitle   = paste0("Sediment = ", length(sediment_esvs), " ESVs detected in any NO group (",
                      paste(no_groups, collapse = ", "), ") but in none of ",
                      paste(baseline_groups, collapse = ", "),
                      ".  Shaded columns = NO and baseline groups (reference).")
)

sediment_share_plot <- sediment_results$plot
print(sediment_share_plot)

ggsave("Sediment_ESV_share_by_group.png", sediment_share_plot, width = 10, height = 8)


# ============================================================
# SECTION: "Ice" ESVs -- appear at timepoints .1/.2 but never at .0
# ============================================================
# Ice = ESVs detected (> 0 reads) in at least one sample from a group ending
#       in ".1" or ".2", AND not detected in any sample from a group ending
#       in ".0" (all .0 groups in the metadata, e.g. BB.0, OO.0, AL.0, NO.0, ...).
# Same two measures as above: % of ESVs and % relative abundance per group.

later_groups <- report_group_order[grepl("\\.(1|2)$", report_group_order)]
t0_groups    <- report_group_order[grepl("\\.0$",     report_group_order)]

later_samples <- colnames(all_counts)[sample_group %in% later_groups]
t0_samples    <- colnames(all_counts)[sample_group %in% t0_groups]

present_later <- rowSums(all_counts[, later_samples, drop = FALSE] > 0) > 0
present_t0    <- rowSums(all_counts[, t0_samples,    drop = FALSE] > 0) > 0

ice_esvs <- rownames(all_counts)[present_later & !present_t0]

cat(".1/.2 groups:", paste(later_groups, collapse = ", "), "(", length(later_samples), "samples )\n")
cat(".0 groups:",    paste(t0_groups,    collapse = ", "), "(", length(t0_samples),    "samples )\n")
cat("ESVs present at .1/.2:", sum(present_later), "\n")
cat("  ...of which absent from all .0 samples (Ice):", length(ice_esvs), "\n")
cat("Overlap between Ice and Sediment ESVs:", length(intersect(ice_esvs, sediment_esvs)), "\n")
if (length(ice_esvs) == 0) stop("The Ice ESV set is empty -- nothing to quantify.")

# --- Tables + figure for Ice ESVs -------------------------------------------

ice_results <- quantify_esv_set(
  esv_set    = ice_esvs,
  set_name   = "Ice",
  ref_groups = t0_groups,
  subtitle   = paste0("Ice = ", length(ice_esvs),
                      " ESVs detected in any .1 or .2 sample but in no .0 sample.",
                      "  Shaded columns = .0 groups (Ice ESVs absent by definition).")
)

ice_share_plot <- ice_results$plot
print(ice_share_plot)

ggsave("Ice_ESV_share_by_group.png", ice_share_plot, width = 10, height = 8)


# ============================================================
# FIGURE S10: Stacked bar plot of the ESV composition of every sample,
# grouped on the x-axis by experimental group
# ============================================================
# Each bar is one sample and sums to 100%. Segments show the relative
# abundance of the top_n_stack most abundant ESVs (ranked by mean relative
# abundance across all plotted samples); every remaining ESV is pooled into
# a single grey "Other" segment. Samples are faceted by experimental group
# so each group's samples sit together along the x-axis, and within a group
# samples are sorted by the abundance of the single most abundant ESV.

# --- Settings ---------------------------------------------------------------
top_n_stack          <- 30     # number of individual ESVs to show in color
stack_use_all_groups <- FALSE  # FALSE = the six groups used in Figs 1-2
# TRUE  = every group in the metadata (as in Fig S2)

# --- Choose samples and their groups ----------------------------------------
if (stack_use_all_groups) {
  stack_percent     <- all_percent
  stack_group_of    <- setNames(sample_group, colnames(all_counts))
  stack_group_order <- report_group_order
} else {
  stack_percent     <- percent_abundance
  stack_group_of    <- setNames(filtered_metadata$Group, filtered_metadata$Sample)
  stack_group_order <- group_order
}
stack_percent <- as.matrix(stack_percent)

# Keep samples that belong to a plotted group and have at least one read
# (a sample with zero reads gives NaN percentages)
keep_samples <- colnames(stack_percent)[
  stack_group_of[colnames(stack_percent)] %in% stack_group_order &
    colSums(stack_percent, na.rm = TRUE) > 0
]
stack_percent <- stack_percent[, keep_samples, drop = FALSE]

# --- Pick the top ESVs and build "ESV_x: Genus" labels ----------------------
mean_abundance <- sort(rowMeans(stack_percent), decreasing = TRUE)
top_stack_esvs <- names(mean_abundance)[seq_len(min(top_n_stack, length(mean_abundance)))]

stack_labels <- setNames(
  sapply(top_stack_esvs, function(esv) {
    genus <- if (esv %in% rownames(taxonomy_data)) format_genus(taxonomy_data[esv, "Genus"]) else "Unknown"
    paste(esv, genus, sep = ": ")
  }),
  top_stack_esvs
)
n_other_esvs <- sum(rowSums(stack_percent) > 0) - length(top_stack_esvs)
other_label  <- paste0("Other (", n_other_esvs, " ESVs)")

# --- Long-format plotting data ----------------------------------------------
top_long <- as.data.frame(stack_percent[top_stack_esvs, , drop = FALSE]) %>%
  rownames_to_column("ESV") %>%
  pivot_longer(-ESV, names_to = "Sample", values_to = "PercentAbundance") %>%
  mutate(Taxon = unname(stack_labels[ESV]))

other_long <- tibble(
  ESV              = "Other",
  Sample           = colnames(stack_percent),
  PercentAbundance = pmax(0, 100 - colSums(stack_percent[top_stack_esvs, , drop = FALSE])),
  Taxon            = other_label
)

# Sample order: by group, then by descending abundance of the top-ranked ESV
stack_sample_order <- tibble(
  Sample = colnames(stack_percent),
  Group  = factor(stack_group_of[colnames(stack_percent)], levels = stack_group_order),
  TopESV = stack_percent[top_stack_esvs[1], ]
) %>%
  arrange(Group, desc(TopESV)) %>%
  pull(Sample)

stack_data <- bind_rows(top_long, other_long) %>%
  mutate(
    Group  = factor(stack_group_of[Sample], levels = stack_group_order),
    Sample = factor(Sample, levels = stack_sample_order),
    Taxon  = factor(Taxon, levels = c(unname(stack_labels), other_label))
  )

# --- Colors -----------------------------------------------------------------
# Paul Tol muted/light/dark colors (pale greys left out so "Other" stands
# apart); falls back to an HCL palette if more ESVs are requested
stack_palette_base <- c("#332288", "#88CCEE", "#44AA99", "#117733", "#999933",
                        "#DDCC77", "#CC6677", "#882255", "#AA4499", "#77AADD",
                        "#EE8866", "#BBCC33", "#FFAABB", "#663333", "#225555")
n_stack_taxa <- length(top_stack_esvs)
stack_colors <- if (n_stack_taxa <= length(stack_palette_base)) {
  stack_palette_base[seq_len(n_stack_taxa)]
} else {
  grDevices::hcl.colors(n_stack_taxa, palette = "Dynamic")
}
stack_colors <- c(setNames(stack_colors, unname(stack_labels)),
                  setNames("gray85", other_label))

# --- Facet labels: descriptive labels where defined, else the group code ----
stack_facet_labels <- setNames(
  ifelse(stack_group_order %in% names(group_labels),
         unname(group_labels[stack_group_order]),
         stack_group_order),
  stack_group_order
)

# --- Plot -------------------------------------------------------------------
stack_plot <- ggplot(stack_data, aes(x = Sample, y = PercentAbundance, fill = Taxon)) +
  geom_col(width = 0.9, position = position_stack(reverse = TRUE)) +  # top ESV at the bottom, Other on top
  facet_grid(~ Group, scales = "free_x", space = "free_x",
             labeller = labeller(Group = as_labeller(stack_facet_labels,
                                                     default = label_wrap_gen(20)))) +
  scale_y_continuous(labels = scales::percent_format(scale = 1),
                     expand = expansion(mult = c(0, 0.01))) +
  scale_fill_manual(values = stack_colors) +
  theme_minimal() +
  theme(
    axis.text.x        = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 5),
    panel.grid.major.x = element_blank(),
    panel.spacing.x    = unit(0.3, "lines"),
    strip.text         = element_text(size = 7, face = "bold"),
    plot.title         = element_text(hjust = 0.5, face = "bold"),
    legend.position    = "right",
    legend.text        = element_text(size = 7),
    legend.title       = element_text(size = 8, face = "bold"),
    legend.key.size    = unit(0.4, "cm")
  ) +
  labs(
    x     = "",
    y     = "% Abundance",
    fill  = "ESV: Genus",
    title = paste("ESV composition of each sample by experimental group (top",
                  n_stack_taxa, "ESVs)")
  ) +
  guides(fill = guide_legend(ncol = 1))

print(stack_plot)

ggsave(
  "ESV_composition_stacked_by_group.png",
  stack_plot,
  width  = max(10, 4 + 0.15 * length(stack_sample_order)),  # widen for many samples
  height = 6
)

# Save the plotted values (samples x taxa, % abundance) alongside the figure
stack_data %>%
  dplyr::select(Group, Sample, Taxon, PercentAbundance) %>%
  pivot_wider(names_from = Taxon, values_from = PercentAbundance) %>%
  arrange(Group, Sample) %>%
  write.csv("ESV_composition_stacked_by_group.csv", row.names = FALSE)

