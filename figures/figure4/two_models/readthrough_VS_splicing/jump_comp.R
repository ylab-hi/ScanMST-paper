library("ggplot2")
library("dplyr")
library("ggcharts")
library("webr")
library("ggpattern")
library("tidyverse")
library("scales")
library("ggbeeswarm")

data <- read.delim("combined_adjacent_sv_with_mechanism.txt", header=TRUE, sep="\t");

# for data subet by column "link_category", select ICTL and ICRL only, and ignore rows without column "mechanism" value
# for data subset by column "link_category", select ICTL and ICRL only, and ignore rows without column "mechanism" value

data_subset <- data %>%
    filter(
        link_category %in% c("ICTL", "ICRL"), # Select specific categories
        mechanism != "" & !is.na(mechanism)                   # Exclude rows where mechanism is NA
    )


#data_subset <- data %>%
#  filter(link_category %in% c("ICTL", "ICRL"))

# calculate natural distance as new column "naural_distance" abs(breakpoint_source - breakpoint_target) before computing we have to extract number from "chr5:177351451(-)" like string in 
# breakpoint_source and breakpoint_target columns
# effective_distance = abs_link_sv_diff1 + abs_link_sv_diff2

data_subset <- data_subset %>%
    mutate(
        # 1. Extract numeric positions using regex
        breakpoint_source_pos = as.numeric(sub(".*:(\\d+)\\(.*", "\\1", breakpoint_source)),
        breakpoint_target_pos = as.numeric(sub(".*:(\\d+)\\(.*", "\\1", breakpoint_target)),
        
        # 2. Calculate Natural Distance
        natural_distance = abs(breakpoint_source_pos - breakpoint_target_pos),
        
        # 3. Calculate Effective Distance
        effective_distance = abs_link_sv_diff1 + abs_link_sv_diff2
    )

# 1. Reshape the data for plotting
plot_data <- data_subset %>%
    pivot_longer(
        cols = c(natural_distance, effective_distance),
        names_to = "distance_type",
        values_to = "distance_value"
    )
plot_data$distance_value[plot_data$distance_value == 0] <- 1
plot_data$mechanism <- factor(plot_data$mechanism, levels = c("splicing", "readthrough"))
save.image(file = "workspace_data.RData")
load("workspace_data.RData")

# Perform t-tests comparing effective distance vs natural distance for each mechanism
cat("\n=== T-Test Results: Effective Distance vs Natural Distance ===\n\n")

for (mech in c("splicing", "readthrough")) {
  subset_data <- data_subset %>% filter(mechanism == mech)

  effective_dist <- subset_data$effective_distance
  natural_dist <- subset_data$natural_distance

  # Paired t-test
  t_test_result <- t.test(effective_dist, natural_dist, paired = TRUE)

  cat("Mechanism:", mech, "\n")
  cat("  n =", length(effective_dist), "\n")
  cat("  Effective Distance - Mean:", round(mean(effective_dist), 2), ", SD:", round(sd(effective_dist), 2), "\n")
  cat("  Natural Distance - Mean:", round(mean(natural_dist), 2), ", SD:", round(sd(natural_dist), 2), "\n")
  cat("  t-statistic:", round(t_test_result$statistic, 4), "\n")
  cat("  p-value:", format(t_test_result$p.value, scientific = TRUE), "\n")
  cat("  95% CI:", round(t_test_result$conf.int[1], 2), "to", round(t_test_result$conf.int[2], 2), "\n")
  cat("\n")
}

# 2. Create the plot
# ggplot(plot_data, aes(x = mechanism, y = distance_value, fill = distance_type)) +
#     geom_boxplot(outlier.shape = NA) + # Hide outliers if they squash the boxes
#     geom_jitter(position = position_dodge(width = 0.75), alpha = 0.3) + # See individual points
#     scale_y_log10() + # Genomic distances often vary by orders of magnitude
#     theme_minimal() +
#     labs(
#         title = "Comparison of Distances by Mechanism",
#         x = "Mechanism",
#         y = "Distance (bp)",
#         fill = "Distance Type"
#     )
# 
# ggplot(plot_data, aes(x = mechanism, y = distance_value, fill = mechanism)) +
#     geom_violin(alpha = 0.5) +
#     facet_wrap(~distance_type) +
#     scale_y_log10() +
#     theme_bw() +
#     labs(title = "Distribution of Natural vs Effective Distance")

ggplot(plot_data, aes(x = distance_type, y = distance_value, color = distance_type)) +
    
    # 1. The Beeswarm (Dots with colors)
    #geom_beeswarm(alpha = 0.4, size = 1, cex = 2, priority = "density") + 
    
    # 2. The Boxplot (Border color only, face=none)
    geom_boxplot(aes(color = distance_type), 
                 fill = NA, 
                 #outlier.shape = NA, 
                 size = 1, 
                 width = 0.5) +
  # 2. The "Seaborn-style" Inner Boxplot
  #geom_boxplot(width = 0.05,         # Narrow width to fit inside
  #             fill = "white",      # White center
  #             outlier.shape = NA,  # Hide outliers to keep it clean
  #             color = "black") +   # Black outline
  
  facet_wrap(~mechanism) +
  scale_y_log10(breaks = trans_breaks("log10", function(x) 10^x),
                labels = trans_format("log10", math_format(10^.x))) +
  #scale_y_continuous(trans = pseudo_log_trans(base = 10)) + 
  labs(title = "Distribution of Natural vs Effective Distance",
       y = "Distance (log10)",
       x = "Distance Type") +
    theme_bw() +
    theme(
        plot.title = element_text(hjust = 0.5, size = 17),
        axis.text.x = element_text(angle = 0, hjust = 0.5, size = 14, color = "black"),
        axis.text.y = element_text(size = 14, color = "black"),
        axis.title.x = element_text(size = 16, margin = margin(t = 10)),
        axis.title.y = element_text(size = 16, margin = margin(r = 10)),
        axis.line = element_line(color = "black", linewidth = 0.5),
        axis.ticks = element_line(color = "black", linewidth = 0.5),
        
        # REMOVE background gray lines
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        # --- FACET TITLE FONT SIZE ---
        strip.text = element_text(size = 15, face = "bold", color = "black"), 
        strip.background = element_rect(fill = "#b5cae3", color = "black"), # Optional: White background for facets
        legend.position = "bottom",
        legend.direction = "horizontal",
        legend.text = element_text(size = 12),
    )