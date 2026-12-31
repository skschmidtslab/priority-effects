# Script to perform PCoA ordination using ILR Aitchison distance 
# on 16S SSU rRNA amplicon sequencing data
# Analyzing all samples but plotting only selected groups first
# then all experimental groups for: 

# Figure 2
# Figure S5
# Table S2

# Code written with the help of Anthropic's Claude LLM


setwd("/home/pacifica/R/antarctica/S03/big_experiment/")

# Load required libraries
library(tidyverse)     # For data manipulation and visualization
library(vegan)         # For PERMANOVA
library(zCompositions) # for cmultRepl Bayesian-multiplicative replacement of count zeros
library(compositions)  # For ILR transformation and Aitchison distance
library(ggplot2)       # For plotting
library(scales)        # For color manipulation

# Define input file paths
count_table_path <- "ESV_table_PFX_2025.csv"
metadata_path <- "Metadata_PFX_2025.csv"

# Read in the data
count_data <- read.csv(count_table_path, row.names = 1)
metadata <- read.csv(metadata_path, row.names = 1)

# Add sample names as a column in metadata
metadata$Sample <- rownames(metadata)

# Create a new column in metadata that combines Order and Timing
metadata$Group <- paste(metadata$Order, metadata$Timing, sep = ".")

# Define the groups to be plotted (but analyze all samples)
specified_groups <- c("BB.0", "BO.1", "BO.2", "OO.0", "OB.1", "OB.2")

# Step 1: Reduce zeros by removing ESVs with fewer than 5 reads on average
# Use all samples for this calculation
esv_means <- rowMeans(count_data)
filtered_esvs <- count_data[esv_means >= 5, ]

# Step 2: Work directly with abundance data (no percent conversion)
abundance_data <- filtered_esvs

cat("Using abundance data for Aitchison distance calculation\n")
cat("Data dimensions:", dim(abundance_data), "\n")
cat("Data range - Min:", min(abundance_data), "Max:", max(abundance_data), "\n")

# Step 3: Calculate ILR Aitchison distance for all samples using abundance data
# First, handle zeros for the ILR transformation
abundance_replaced <- cmultRepl(abundance_data, label=0, method="CZM")
# Note: this gets rid of samples without notable abundance, including all the negative controls

# Compare read counts of samples dropped by cmultRepl vs. retained samples
# Paste/source this AFTER the cmultRepl() step in your PCoA script
# (needs: count_data, abundance_data, abundance_replaced, metadata)


# --- 1. Identify dropped vs. retained samples -------------------------------
all_samples  <- colnames(count_data)
kept_samples <- colnames(abundance_replaced)
dropped      <- setdiff(colnames(abundance_data), kept_samples)

cat("Samples in raw table:      ", length(all_samples), "\n")
cat("Samples after cmultRepl:   ", length(kept_samples), "\n")
cat("Dropped by cmultRepl:      ", length(dropped), "\n")

# --- 2. Per-sample summary table ---------------------------------------------
sample_summary <- tibble(
  Sample         = all_samples,
  total_reads    = colSums(count_data),                      # all ESVs
  reads_filtered = colSums(count_data[esv_means >= 5, ]),    # after ESV mean filter
  pct_zero       = colMeans(abundance_data == 0) * 100,      # % zero ESVs (post-filter)
  n_esvs_present = colSums(count_data > 0)
) %>%
  mutate(
    Status = case_when(
      Sample %in% dropped      ~ "Dropped by cmultRepl",
      Sample %in% kept_samples ~ "Retained",
      TRUE                     ~ "Removed earlier"
    ),
    Status = factor(Status, levels = c("Retained", "Dropped by cmultRepl", "Removed earlier"))
  ) %>%
  left_join(metadata %>% dplyr::select(Sample, Order, Timing, Group), by = "Sample")

# --- 3. Numeric summary by status --------------------------------------------
status_stats <- sample_summary %>%
  group_by(Status) %>%
  summarise(
    n            = n(),
    min_reads    = min(total_reads),
    median_reads = median(total_reads),
    mean_reads   = round(mean(total_reads), 1),
    max_reads    = max(total_reads),
    median_pct_zero = round(median(pct_zero), 1),
    .groups = "drop"
  )
print(status_stats)

# Which groups lost samples?
cat("\nDropped samples by group:\n")
print(sample_summary %>% filter(Status == "Dropped by cmultRepl") %>% count(Group))

# Wilcoxon test (retained vs dropped), only if both groups exist
if (length(dropped) > 0 && length(kept_samples) > 0) {
  wt <- wilcox.test(total_reads ~ Status,
                    data = filter(sample_summary, Status != "Removed earlier"))
  cat("\nWilcoxon rank-sum test of total reads, retained vs dropped: p =",
      signif(wt$p.value, 3), "\n")
}

# --- 4. Plots -----------------------------------------------------------------
status_colors <- c("Retained" = "#4D4D4D",
                   "Dropped by cmultRepl" = "#D55E00",
                   "Removed earlier" = "#0072B2")

# (a) Boxplot + jittered points of total reads (log10 scale)
p_box <- ggplot(sample_summary, aes(x = Status, y = total_reads + 1, color = Status)) +
  geom_boxplot(outlier.shape = NA, fill = NA, linewidth = 0.7) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
  scale_y_log10(labels = scales::comma) +
  scale_color_manual(values = status_colors) +
  labs(x = NULL, y = "Total reads per sample (log10)",
       title = "Read depth: dropped vs. retained samples") +
  theme_minimal() +
  theme(legend.position = "none", axis.title = element_text(face = "bold"))

# (b) Rank plot: every sample ordered by depth, colored by status
p_rank <- sample_summary %>%
  arrange(total_reads) %>%
  mutate(rank = row_number()) %>%
  ggplot(aes(x = rank, y = total_reads + 1, color = Status)) +
  geom_point(size = 2, alpha = 0.8) +
  scale_y_log10(labels = scales::comma) +
  scale_color_manual(values = status_colors) +
  labs(x = "Sample rank (lowest to highest depth)",
       y = "Total reads (log10)", color = NULL,
       title = "Sample read depth, ranked") +
  theme_minimal() +
  theme(axis.title = element_text(face = "bold"))

# (c) Reads vs. % zero ESVs: shows why samples got dropped
p_zero <- ggplot(sample_summary, aes(x = total_reads + 1, y = pct_zero, color = Status)) +
  geom_point(size = 2.5, alpha = 0.8) +
  geom_hline(yintercept = 80, linetype = 2, color = "gray40") +  # cmultRepl z.warning = 0.8
  scale_x_log10(labels = scales::comma) +
  scale_color_manual(values = status_colors) +
  labs(x = "Total reads (log10)", y = "% zero ESVs after ESV filter",
       color = NULL, title = "Zero proportion vs. read depth") +
  theme_minimal() +
  theme(axis.title = element_text(face = "bold"))

print(p_box); print(p_rank); print(p_zero)

# --- 5. Save ------------------------------------------------------------------
ggsave("dropped_samples_boxplot.pdf", p_box,  width = 5, height = 5)
ggsave("dropped_samples_rankplot.pdf", p_rank, width = 7, height = 5)
ggsave("dropped_samples_zero_vs_depth.pdf", p_zero, width = 7, height = 5)
write_csv(sample_summary, "sample_read_summary_by_status.csv")

# REMEMBER: IF samples are columns, margin = 2, if samples are ROWS, margin = 1

# Transpose to get samples as rows
abundance_t <- t(abundance_replaced)

# Convert to a compositions object for ILR transformation
comp_data <- acomp(abundance_t)

# Perform ILR transformation
ilr_data <- ilr(comp_data)

# Calculate Euclidean distance on ILR-transformed data (equivalent to Aitchison distance)
aitchison_dist <- dist(ilr_data, method = "euclidean")

# Step 4: Run PCoA on Aitchison distance for all samples
pcoa_result <- cmdscale(aitchison_dist, k = 2, eig = TRUE)

# Calculate percent variance explained by each axis
# eigenvalues can include negative values (from non-Euclidean spaces);
# use only positive eigenvalues for percent variance calculation
positive_eigs <- pcoa_result$eig[pcoa_result$eig > 0]
total_variance <- sum(positive_eigs)
pct_var <- round(100 * positive_eigs / total_variance, 1)

pct_axis1 <- pct_var[1]
pct_axis2 <- pct_var[2]

cat("PCoA Axis 1 variance explained:", pct_axis1, "%\n")
cat("PCoA Axis 2 variance explained:", pct_axis2, "%\n")

# Create axis labels including percent variance
axis1_label <- paste0("PCoA1 (", pct_axis1, "%)")
axis2_label <- paste0("PCoA2 (", pct_axis2, "%)")

# Extract PCoA scores for all samples
pcoa_scores <- as.data.frame(pcoa_result$points)
colnames(pcoa_scores) <- c("PCoA1", "PCoA2")
pcoa_scores$SampleID <- rownames(pcoa_scores)

# Join with metadata
pcoa_all_data <- left_join(pcoa_scores, metadata %>% mutate(SampleID=Sample), by = "SampleID")

# Filter to only include the specified groups for plotting
pcoa_plot_data <- pcoa_all_data %>%
  filter(Group %in% specified_groups)

# Create a named vector for group labels (for plot legend)
group_labels <- c(
  "BB.0" = "Black mat before experiment",
  "BO.1" = "Black then orange mat after 1 season",
  "BO.2" = "Black then orange mat after 2 seasons",
  "OO.0" = "Orange mat before experiment",
  "OB.1" = "Orange then black mat after 1 season",
  "OB.2" = "Orange then black mat after 2 seasons"
)

# Convert Group to a factor with the specified order for the plot data
pcoa_plot_data$Group <- factor(pcoa_plot_data$Group, levels = specified_groups)

# Define custom color and shape scheme
custom_colors <- c(
  "BB.0" = "black",
  "BO.1" = alpha("black", 0.7),
  "BO.2" = alpha("black", 0.4),
  "OO.0" = "#FF8C00",
  "OB.1" = "#FFA500",
  "OB.2" = "#FFD700"
)

# Custom shapes for each group
custom_shapes <- c(
  "BB.0" = 16,
  "BO.1" = 17,
  "BO.2" = 15,
  "OO.0" = 16,
  "OB.1" = 17,
  "OB.2" = 15
)

# Function to create convex hull data frames for each group
find_hull <- function(df) {
  hull_points <- chull(df$PCoA1, df$PCoA2)
  hull_points <- c(hull_points, hull_points[1])
  return(df[hull_points, ])
}

# Create convex hull data for each group
hulls <- pcoa_plot_data %>%
  group_by(Group) %>%
  do(find_hull(.)) %>%
  ungroup()

# Calculate group centroids for arrow placement AND centroid markers
group_centroids <- pcoa_plot_data %>%
  group_by(Group) %>%
  summarise(
    centroid_x = mean(PCoA1),
    centroid_y = mean(PCoA2),
    .groups = 'drop'
  )

# Function to calculate arrow endpoints on circle circumference
calculate_arrow_endpoints <- function(x1, y1, x2, y2, radius) {
  angle <- atan2(y2 - y1, x2 - x1)
  start_x <- x1 + radius * cos(angle)
  start_y <- y1 + radius * sin(angle)
  end_x <- x2 - radius * cos(angle)
  end_y <- y2 - radius * sin(angle)
  return(list(start_x = start_x, start_y = start_y, end_x = end_x, end_y = end_y))
}

# Define circle radius (adjust based on your plot scale)
circle_radius <- 1.8

# Create arrow data frames with adjusted endpoints
# Black arrows (BB.0 -> BO.1 -> BO.2)
bb0_centroid <- group_centroids[group_centroids$Group == "BB.0", ]
bo1_centroid <- group_centroids[group_centroids$Group == "BO.1", ]
bo2_centroid <- group_centroids[group_centroids$Group == "BO.2", ]

arrow1 <- calculate_arrow_endpoints(bb0_centroid$centroid_x, bb0_centroid$centroid_y,
                                    bo1_centroid$centroid_x, bo1_centroid$centroid_y,
                                    circle_radius)
arrow2 <- calculate_arrow_endpoints(bo1_centroid$centroid_x, bo1_centroid$centroid_y,
                                    bo2_centroid$centroid_x, bo2_centroid$centroid_y,
                                    circle_radius)

black_arrows <- data.frame(
  x = c(arrow1$start_x, arrow2$start_x),
  y = c(arrow1$start_y, arrow2$start_y),
  xend = c(arrow1$end_x, arrow2$end_x),
  yend = c(arrow1$end_y, arrow2$end_y),
  arrow_type = c("BB.0_to_BO.1", "BO.1_to_BO.2")
)

# Orange arrows (OO.0 -> OB.1 -> OB.2)
oo0_centroid <- group_centroids[group_centroids$Group == "OO.0", ]
ob1_centroid <- group_centroids[group_centroids$Group == "OB.1", ]
ob2_centroid <- group_centroids[group_centroids$Group == "OB.2", ]

arrow3 <- calculate_arrow_endpoints(oo0_centroid$centroid_x, oo0_centroid$centroid_y,
                                    ob1_centroid$centroid_x, ob1_centroid$centroid_y,
                                    circle_radius)
arrow4 <- calculate_arrow_endpoints(ob1_centroid$centroid_x, ob1_centroid$centroid_y,
                                    ob2_centroid$centroid_x, ob2_centroid$centroid_y,
                                    circle_radius)

orange_arrows <- data.frame(
  x = c(arrow3$start_x, arrow4$start_x),
  y = c(arrow3$start_y, arrow4$start_y),
  xend = c(arrow3$end_x, arrow4$end_x),
  yend = c(arrow3$end_y, arrow4$end_y),
  arrow_type = c("OO.0_to_OB.1", "OB.1_to_OB.2")
)

# Step 5: Create the PCoA plot with custom colors and shapes
pcoa_plot <- ggplot() +
  # Add gray points for all samples (background)
  geom_point(data = pcoa_all_data, 
             aes(x = PCoA1, y = PCoA2), 
             color = "gray90", 
             size = 1.5, 
             alpha = 0.2) +
  # Add convex hulls for each group
  geom_polygon(data = hulls, 
               aes(x = PCoA1, y = PCoA2, 
                   fill = Group, 
                   color = Group, 
                   group = Group), 
               alpha = 0.1,
               linetype = 2) +
  # Add black arrows for BB transitions
  geom_segment(data = black_arrows,
               aes(x = x, y = y, xend = xend, yend = yend),
               arrow = arrow(length = unit(0.3, "cm"), type = "closed"),
               color = "black",
               size = 1.2,
               alpha = 0.8) +
  # Add orange arrows for OO transitions
  geom_segment(data = orange_arrows,
               aes(x = x, y = y, xend = xend, yend = yend),
               arrow = arrow(length = unit(0.3, "cm"), type = "closed"),
               color = "#FF8C00",
               size = 1.2,
               alpha = 0.8) +
  # Add colored points for the selected groups with custom shapes
  geom_point(data = pcoa_plot_data, 
             aes(x = PCoA1, y = PCoA2, 
                 color = Group, 
                 shape = Group), 
             size = 2, 
             alpha = 0.9) +
  # Add open circles at group centroids
  geom_point(data = group_centroids,
             aes(x = centroid_x, y = centroid_y, 
                 color = Group),
             shape = 1,
             size = 4,
             stroke = 1.5) +
  # Use custom colors and shapes
  scale_color_manual(values = custom_colors, labels = group_labels) +
  scale_shape_manual(values = custom_shapes, labels = group_labels) +
  scale_fill_manual(values = custom_colors, labels = group_labels) +
  # Apply minimal theme
  theme_minimal() +
  theme(
    legend.title = element_text(face = "bold"),
    legend.text = element_text(size = 10),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(face = "bold"),
    panel.grid.major = element_line(color = "gray95"),
    panel.grid.minor = element_line(color = "gray98")
  ) +
  # Add axis labels with percent variance explained
  labs(
    title = "",
    subtitle = "",
    x = axis1_label,
    y = axis2_label,
    color = "Sample Group",
    shape = "Sample Group",
    fill = "Sample Group"
  ) +
  # Hide the fill from the legend since it's redundant with color
  guides(fill = "none")

# Print the PCoA plot
print(pcoa_plot)

# Save the PCoA plot
ggsave(
  "pcoa_ilr_aitchison_abundance_black_orange_convexhull_arrows.pdf", 
  pcoa_plot, 
  width = 8, 
  height = 5
)

# Print information about the PCoA result
cat("PCoA Axis 1:", pct_axis1, "% variance explained\n")
cat("PCoA Axis 2:", pct_axis2, "% variance explained\n")
cat("Total variance explained by first 2 axes:", pct_axis1 + pct_axis2, "%\n")
cat("Total samples in analysis:", nrow(pcoa_all_data), "\n")
cat("Selected groups samples in plot:", nrow(pcoa_plot_data), "\n")


# ============================================================================
# SECTION: Plot all data groups (comprehensive view)
# ============================================================================

cat("\n=== Creating comprehensive PCoA plot with all groups ===\n")

# Get all unique groups from the metadata
all_groups <- unique(pcoa_all_data$Group)
cat("All groups found in data:", paste(all_groups, collapse = ", "), "\n")

# Remove any NA groups
all_groups <- all_groups[!is.na(all_groups)]

# Filter to include all groups
pcoa_all_groups_data <- pcoa_all_data %>%
  filter(!is.na(Group))

n_groups <- length(all_groups)
cat("Total number of groups:", n_groups, "\n")

# Function to assign colors based on first letter of group name
assign_color_by_letter <- function(group_names) {
  colors <- character(length(group_names))
  
  black_grays <- c("black", "#2F2F2F", "#404040", "#555555", "#696969", "#808080", "#A9A9A9", "#C0C0C0")
  oranges_yellows <- c("#FF8C00", "#FFA500", "#FFB347", "#FFCC33", "#FFD700", "#FFFF00", "#FFFF66", "#FFFF99")
  reds <- c("#8B0000", "#B22222", "#DC143C", "#FF0000", "#FF4500", "#FF6347", "#FF7F7F", "#FFA07A")
  blues <- c("#000080", "#0000CD", "#0000FF", "#4169E1", "#6495ED", "#87CEEB", "#ADD8E6", "#B0E0E6")
  
  b_groups <- group_names[startsWith(group_names, "B")]
  o_groups <- group_names[startsWith(group_names, "O")]
  a_groups <- group_names[startsWith(group_names, "A")]
  n_groups_vec <- group_names[startsWith(group_names, "N")]
  other_groups <- group_names[!startsWith(group_names, "B") & 
                                !startsWith(group_names, "O") & 
                                !startsWith(group_names, "A") & 
                                !startsWith(group_names, "N")]
  
  for (i in seq_along(group_names)) {
    group <- group_names[i]
    first_letter <- substr(group, 1, 1)
    
    if (first_letter == "B") {
      b_index <- which(b_groups == group)
      colors[i] <- black_grays[((b_index - 1) %% length(black_grays)) + 1]
    } else if (first_letter == "O") {
      o_index <- which(o_groups == group)
      colors[i] <- oranges_yellows[((o_index - 1) %% length(oranges_yellows)) + 1]
    } else if (first_letter == "A") {
      a_index <- which(a_groups == group)
      colors[i] <- reds[((a_index - 1) %% length(reds)) + 1]
    } else if (first_letter == "N") {
      n_index <- which(n_groups_vec == group)
      colors[i] <- blues[((n_index - 1) %% length(blues)) + 1]
    } else {
      other_colors <- c("#800080", "#9932CC", "#DA70D6", "#228B22", "#32CD32", "#90EE90")
      other_index <- which(other_groups == group)
      colors[i] <- other_colors[((other_index - 1) %% length(other_colors)) + 1]
    }
  }
  
  return(colors)
}

all_colors <- assign_color_by_letter(all_groups)
names(all_colors) <- all_groups

cat("\nColor assignments by group:\n")
for (i in seq_along(all_groups)) {
  cat(sprintf("  %s: %s\n", all_groups[i], all_colors[i]))
}

available_shapes <- c(16, 17, 15, 18, 19, 20, 8, 11, 12, 13, 14, 21, 22, 23, 24, 25)
all_shapes <- rep(available_shapes, length.out = n_groups)
names(all_shapes) <- all_groups

# Define explicit legend order for the comprehensive plot
legend_order <- c("BB.0", "BB.1", "BB.2",
                  "BO.0", "BO.1", "BO.2",
                  "AL.0", "AL.1", "AL.2",
                  "OB.0", "OB.1", "OB.2",
                  "OO.0", "OO.1", "OO.2")

# Keep only levels that are actually present in the data, preserving the desired order
ordered_levels <- legend_order[legend_order %in% all_groups]
# Append any groups present in the data but not listed above (failsafe)
ordered_levels <- c(ordered_levels, setdiff(all_groups, ordered_levels))

all_group_labels <- setNames(ordered_levels, ordered_levels)

pcoa_all_groups_data$Group <- factor(pcoa_all_groups_data$Group, levels = ordered_levels)

# Create convex hulls for all groups
hulls_all <- pcoa_all_groups_data %>%
  group_by(Group) %>%
  do(find_hull(.)) %>%
  ungroup()

# Calculate centroids for all groups
group_centroids_all <- pcoa_all_groups_data %>%
  group_by(Group) %>%
  summarise(
    centroid_x = mean(PCoA1),
    centroid_y = mean(PCoA2),
    .groups = 'drop'
  )

# Create the comprehensive PCoA plot
pcoa_all_plot <- ggplot() +
  # Add convex hulls for each group
  geom_polygon(data = hulls_all, 
               aes(x = PCoA1, y = PCoA2, 
                   fill = Group, 
                   color = Group, 
                   group = Group), 
               alpha = 0.1,
               linetype = 2) +
  # Add colored points for all groups
  geom_point(data = pcoa_all_groups_data, 
             aes(x = PCoA1, y = PCoA2, 
                 color = Group, 
                 shape = Group), 
             size = 3, 
             alpha = 0.8) +
  # Add open circles at group centroids
  geom_point(data = group_centroids_all,
             aes(x = centroid_x, y = centroid_y, 
                 color = Group),
             shape = 1,
             size = 5,
             stroke = 1.5,       # Thicker border
             show.legend = FALSE) +   # <- keeps centroids out of the legend
  scale_color_manual(values = all_colors, labels = all_group_labels, breaks = ordered_levels) +
  scale_shape_manual(values = all_shapes, labels = all_group_labels, breaks = ordered_levels) +
  scale_fill_manual(values = all_colors, labels = all_group_labels, breaks = ordered_levels) +
  theme_minimal() +
  theme(
    legend.title = element_text(face = "bold"),
    legend.text = element_text(size = 8),
    legend.key.size = unit(0.8, "cm"),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(face = "bold"),
    panel.grid.major = element_line(color = "gray95"),
    panel.grid.minor = element_line(color = "gray98")
  ) +
  # Add axis labels with percent variance explained
  labs(
    title = "PCoA Ordination - All Sample Groups",
    subtitle = "Based on ILR Aitchison distance of 16S rRNA amplicon data",
    x = axis1_label,
    y = axis2_label,
    color = "Sample Group",
    shape = "Sample Group",
    fill = "Sample Group"
  ) +
  guides(fill = "none")

# Adjust legend if there are many groups
if (n_groups > 8) {
  pcoa_all_plot <- pcoa_all_plot +
    theme(legend.position = "right") +
    guides(
      color = guide_legend(ncol = ceiling(n_groups/15), override.aes = list(size = 2)),
      shape = guide_legend(ncol = ceiling(n_groups/15), override.aes = list(size = 2))
    )
}

# Print the comprehensive PCoA plot
print(pcoa_all_plot)

# Save the comprehensive PCoA plot
ggsave(
  "FigS5_PCoA_all_experimental_groups.pdf", 
  pcoa_all_plot, 
  width = 9,
  height = 8
)
# Save the comprehensive PCoA plot
ggsave(
  "FigS5_PCoA_all_experimental_groups.png", 
  pcoa_all_plot, 
  width = 9,
  height = 8
)

# ==========================================
# PERMANOVA ANALYSIS SECTION
# ==========================================

cat("\n=== PERMANOVA ANALYSIS (ABUNDANCE DATA) ===\n")

# Prepare data for PERMANOVA analysis
permanova_metadata <- pcoa_all_data[match(labels(aitchison_dist), pcoa_all_data$Sample), ]

if(!all(labels(aitchison_dist) == permanova_metadata$Sample)) {
  stop("Sample order mismatch between distance matrix and metadata!")
}

# 1. Overall PERMANOVA test for all groups
cat("\n1. Overall PERMANOVA test (all groups):\n")
cat("Testing: Group (Order.Timing combination)\n")

set.seed(1523)
permanova_all <- adonis2(aitchison_dist ~ Group, 
                         data = permanova_metadata, 
                         permutations = 999,
                         method = "euclidean")

print(permanova_all)


# Pairwise PERMANOVA tests for all groups above abundance thresholds
cat("\n Pairwise PERMANOVA tests for all groups above abundance thresholds:\n")

cat("\nPerforming manual pairwise PERMANOVA tests...\n")
metadata_plot <- metadata[metadata$Sample %in% colnames(abundance_replaced),]
group_combinations <- combn(unique(metadata_plot$Group), 2, simplify = FALSE)
pairwise_results <- data.frame(
  Group1 = character(),
  Group2 = character(),
  R2 = numeric(),
  F_statistic = numeric(),
  p_value = numeric(),
  stringsAsFactors = FALSE
)

for(i in seq_along(group_combinations)) {
  group_pair <- group_combinations[[i]]
  
  pair_metadata <- metadata_plot %>%
    filter(Group %in% group_pair)
  
  if(nrow(pair_metadata) < 4) {
    cat("Skipping", paste(group_pair, collapse = " vs "), 
        "- insufficient samples\n")
    next
  }
  
  pair_samples <- pair_metadata$Sample
  pair_dist <- as.dist(as.matrix(aitchison_dist)[pair_samples, pair_samples])
  
  set.seed(1523)
  pair_result <- adonis2(pair_dist ~ Group, 
                         data = pair_metadata, 
                         permutations = 999,
                         method = "euclidean")
  
  pairwise_results <- rbind(pairwise_results, data.frame(
    Group1 = group_pair[1],
    Group2 = group_pair[2],
    R2 = pair_result$R2[1],
    F_statistic = pair_result$F[1],
    p_value = pair_result$`Pr(>F)`[1]
  ))
}

# Apply false discovery rate correction
pairwise_results$p_adjusted <- p.adjust(pairwise_results$p_value, method = "fdr")
pairwise_results <- pairwise_results %>% 
  mutate(R2 = round(R2,2),
         F_statistic = round(F_statistic,2),
         p_adjusted = round(p_adjusted,4)) 
write_csv(pairwise_results, "pairwise_permanova_fdr.csv")


# ==========================================
# HOMOGENEITY OF MULTIVARIATE DISPERSIONS (betadisper)
# ==========================================
# PERMANOVA assumes that within-group dispersion (spread) is similar across
# groups. If dispersions differ, a significant PERMANOVA may reflect differences
# in spread rather than (or in addition to) differences in location (centroids).
# betadisper (Anderson 2006, PERMDISP2) computes each sample's distance to its
# group's centroid/median in PCoA space, and permutest tests whether those
# distances differ among groups.
#
# Notes:
#  - type = "median" (vegan default) uses the spatial median, which is robust to
#    outliers. Use type = "centroid" to match PERMANOVA's centroid-based test.
#  - bias.adjust = TRUE corrects for small/unequal group sizes.
#  - Aitchison (Euclidean on ILR) distances are Euclidean, so there are no
#    negative eigenvalues and no correction is needed.

cat("\n=== TEST OF HOMOGENEITY OF MULTIVARIATE DISPERSIONS (betadisper) ===\n")

disp_type <- "median"   # or "centroid"

# Grouping factor in the same order as the distance matrix
# (permanova_metadata was already matched to labels(aitchison_dist) above)
disp_groups_raw <- factor(permanova_metadata$Group,
                          levels = ordered_levels[ordered_levels %in% permanova_metadata$Group])

# Drop samples with no group (NA). betadisper keeps them as NA distances, but
# permutest's internal lm() drops them, which causes:
#   "Error in qr.resid(mod.Q, x$distances): 'qr' and 'y' must have the same number of rows"
keep_disp <- !is.na(disp_groups_raw)
if (any(!keep_disp)) {
  cat("Dropping", sum(!keep_disp), "sample(s) with no Group from betadisper:\n")
  print(labels(aitchison_dist)[!keep_disp])
}
disp_dist   <- as.dist(as.matrix(aitchison_dist)[keep_disp, keep_disp])
disp_groups <- droplevels(disp_groups_raw[keep_disp])

# Also drop groups with only one sample (no dispersion can be estimated)
grp_n <- table(disp_groups)
if (any(grp_n < 2)) {
  small_grps <- names(grp_n)[grp_n < 2]
  cat("Dropping single-sample group(s) from betadisper:", paste(small_grps, collapse = ", "), "\n")
  keep2       <- !(disp_groups %in% small_grps)
  disp_dist   <- as.dist(as.matrix(disp_dist)[keep2, keep2])
  disp_groups <- droplevels(disp_groups[keep2])
}
cat("Samples used in betadisper:", attr(disp_dist, "Size"), "\n")

# --- 1. Overall test across all groups ---------------------------------------
bd_all <- betadisper(disp_dist, group = disp_groups,
                     type = disp_type, bias.adjust = TRUE)
print(bd_all)

# Parametric ANOVA on distances to group median (for reference)
cat("\nParametric ANOVA on distances to group", disp_type, ":\n")
bd_anova <- anova(bd_all)
print(bd_anova)

# Permutation test (preferred; does not assume normality of distances)
cat("\nPermutation test for homogeneity of dispersions:\n")
set.seed(1523)
bd_perm <- permutest(bd_all, permutations = 999)
print(bd_perm)

# Tukey HSD on dispersions (parametric post hoc, for reference)
bd_tukey <- TukeyHSD(bd_all)
bd_tukey_df <- as.data.frame(bd_tukey$group) %>%
  rownames_to_column("Comparison") %>%
  rename(p_adj_Tukey = `p adj`)

# Compact report of the overall result
bd_F  <- bd_perm$tab$F[1]
bd_df1 <- bd_perm$tab$Df[1]
bd_df2 <- bd_perm$tab$Df[2]
bd_p  <- bd_perm$tab$`Pr(>F)`[1]
perm_F  <- permanova_all$F[1]
perm_R2 <- permanova_all$R2[1]
perm_p  <- permanova_all$`Pr(>F)`[1]

cat("\n--- Summary ---\n")
cat(sprintf("PERMANOVA (location):          F = %.2f, R2 = %.3f, p = %.3f\n",
            perm_F, perm_R2, perm_p))
cat(sprintf("betadisper (dispersion):       F(%d, %d) = %.2f, p = %.3f (%d permutations)\n",
            bd_df1, bd_df2, bd_F, bd_p, 999))
if (bd_p < 0.05) {
  cat("Dispersions are HETEROGENEOUS among groups (p < 0.05).\n",
      "The PERMANOVA result may partly reflect differences in within-group spread;\n",
      "interpret group differences with caution and check the ordination and pairwise results.\n")
} else {
  cat("Dispersions are HOMOGENEOUS among groups (p >= 0.05).\n",
      "The homogeneity assumption of PERMANOVA is met, so significant PERMANOVA results\n",
      "can be attributed to differences in group location (centroids).\n")
}

# Per-group dispersion summary
disp_df <- data.frame(
  Sample   = labels(disp_dist),
  Group    = bd_all$group,
  Distance = as.numeric(bd_all$distances)
)

disp_summary <- disp_df %>%
  group_by(Group) %>%
  summarise(
    n               = n(),
    mean_distance   = round(mean(Distance), 3),
    median_distance = round(median(Distance), 3),
    sd_distance     = round(sd(Distance), 3),
    .groups = "drop"
  )
cat("\nDistance to group", disp_type, "by group:\n")
print(disp_summary, n = Inf)

# Overall results table
bd_overall_table <- data.frame(
  Test        = c("PERMANOVA (adonis2)", "betadisper permutest", "betadisper ANOVA"),
  Df_groups   = c(permanova_all$Df[1], bd_df1, bd_anova$Df[1]),
  Df_residual = c(permanova_all$Df[2], bd_df2, bd_anova$Df[2]),
  F_statistic = round(c(perm_F, bd_F, bd_anova$`F value`[1]), 3),
  R2          = c(round(perm_R2, 3), NA, NA),
  p_value     = c(perm_p, bd_p, signif(bd_anova$`Pr(>F)`[1], 3))
)

write_csv(bd_overall_table, "betadisper_overall_tests.csv")
write_csv(disp_summary, "betadisper_group_dispersion.csv")
write_csv(disp_df, "betadisper_sample_distances.csv")
write_csv(bd_tukey_df, "betadisper_tukeyHSD.csv")

# --- 2. Pairwise dispersion tests (same pairs as pairwise PERMANOVA) ----------
cat("\nPerforming pairwise betadisper tests...\n")

pairwise_disp <- data.frame(
  Group1 = character(),
  Group2 = character(),
  disp_Group1 = numeric(),
  disp_Group2 = numeric(),
  disp_F = numeric(),
  disp_p_value = numeric(),
  stringsAsFactors = FALSE
)

for (i in seq_along(group_combinations)) {
  group_pair <- group_combinations[[i]]
  
  pair_metadata <- metadata_plot %>%
    filter(Group %in% group_pair, Sample %in% labels(aitchison_dist))
  
  pair_groups <- factor(pair_metadata$Group, levels = group_pair)
  
  # Need at least 2 samples per group to estimate dispersion
  if (any(table(pair_groups) < 2)) {
    cat("Skipping", paste(group_pair, collapse = " vs "),
        "- fewer than 2 samples in a group\n")
    next
  }
  
  pair_samples <- pair_metadata$Sample
  pair_dist <- as.dist(as.matrix(aitchison_dist)[pair_samples, pair_samples])
  
  pair_bd <- betadisper(pair_dist, group = pair_groups,
                        type = disp_type, bias.adjust = TRUE)
  set.seed(1523)
  pair_pt <- permutest(pair_bd, permutations = 999)
  
  disp_means <- tapply(pair_bd$distances, pair_bd$group, mean)
  
  pairwise_disp <- rbind(pairwise_disp, data.frame(
    Group1 = group_pair[1],
    Group2 = group_pair[2],
    disp_Group1 = disp_means[[group_pair[1]]],
    disp_Group2 = disp_means[[group_pair[2]]],
    disp_F = pair_pt$tab$F[1],
    disp_p_value = pair_pt$tab$`Pr(>F)`[1]
  ))
}

# FDR correction for the pairwise dispersion tests
pairwise_disp$disp_p_adjusted <- p.adjust(pairwise_disp$disp_p_value, method = "fdr")

# Combine pairwise PERMANOVA and betadisper results side by side
pairwise_combined <- pairwise_results %>%
  left_join(pairwise_disp, by = c("Group1", "Group2")) %>%
  mutate(
    disp_Group1     = round(disp_Group1, 3),
    disp_Group2     = round(disp_Group2, 3),
    disp_F          = round(disp_F, 2),
    disp_p_adjusted = round(disp_p_adjusted, 4),
    Interpretation = case_when(
      is.na(disp_p_adjusted)                        ~ "Dispersion not tested",
      p_adjusted <  0.05 & disp_p_adjusted >= 0.05  ~ "Location difference (dispersions homogeneous)",
      p_adjusted <  0.05 & disp_p_adjusted <  0.05  ~ "Significant, but dispersions differ: location effect uncertain",
      p_adjusted >= 0.05 & disp_p_adjusted <  0.05  ~ "Dispersion difference only",
      TRUE                                          ~ "No significant difference"
    )
  )

cat("\nPairwise PERMANOVA + betadisper results (FDR-adjusted):\n")
print(pairwise_combined)

cat("\nInterpretation counts across pairwise comparisons:\n")
print(table(pairwise_combined$Interpretation))

write_csv(pairwise_combined, "pairwise_permanova_betadisper_fdr.csv")

# --- 3. Plots -------------------------------------------------------------------
# (a) Boxplot of distances to group median/centroid
disp_colors <- all_colors[levels(disp_groups)]

p_disp_box <- ggplot(disp_df, aes(x = Group, y = Distance, color = Group)) +
  geom_boxplot(outlier.shape = NA, fill = NA, linewidth = 0.7) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
  scale_color_manual(values = disp_colors) +
  labs(
    x = "Sample Group",
    y = paste("Distance to group", disp_type, "(Aitchison)"),
    title = "Multivariate dispersion by group (betadisper)",
    subtitle = sprintf("Permutation test: F(%d, %d) = %.2f, p = %.3f",
                       bd_df1, bd_df2, bd_F, bd_p)
  ) +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5)
  )

print(p_disp_box)
ggsave("betadisper_distances_boxplot.pdf", p_disp_box, width = 8, height = 5)
ggsave("betadisper_distances_boxplot.png", p_disp_box, width = 8, height = 5)

# (b) vegan's built-in betadisper ordination (samples linked to group medians)
pdf("betadisper_ordination.pdf", width = 8, height = 7)
plot(bd_all, hull = FALSE, ellipse = TRUE, label.cex = 0.6,
     col = disp_colors,
     main = "betadisper: distances to group medians",
     sub = "")
dev.off()

cat("\nbetadisper results written to:\n",
    " betadisper_overall_tests.csv\n",
    " betadisper_group_dispersion.csv\n",
    " betadisper_sample_distances.csv\n",
    " betadisper_tukeyHSD.csv\n",
    " pairwise_permanova_betadisper_fdr.csv\n",
    " betadisper_distances_boxplot.pdf/.png\n",
    " betadisper_ordination.pdf\n")
