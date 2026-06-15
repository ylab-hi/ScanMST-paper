# Load required libraries
library(ggplot2)
library(dplyr)

##windowsFonts(Arial = windowsFont("Arial"))  # For Windows users

# Alternative approach - set theme default font
#theme_set(theme_minimal(base_family = "Arial"))

# Read the data
data <- read.csv("expression.csv", stringsAsFactors = FALSE)

# Clean column names (remove the empty first column if it exists)
if(names(data)[1] == "X" || names(data)[1] == "") {
  data <- data[, -1]  # Remove first column if it's just row numbers
}

# Filter to keep only specified groups
groups_to_keep <- c("VCaP", "LNCaP", "PC3", "22RV1", "DU145")
data <- data[data$group %in% groups_to_keep, ]

# Calculate mean values for each group and order from high to low
group_means <- data %>%
    group_by(group) %>%
    summarise(mean_mRNA = mean(mRNA, na.rm = TRUE)) %>%
    arrange(desc(mean_mRNA))

# Reorder the group factor based on mean values (high to low)
data$group <- factor(data$group, levels = group_means$group)

# Print data structure for verification
print("Data structure:")
str(data)
print("Unique groups:")
print(unique(data$group))

# Define colors for the 5 selected groups
group_colors <- c(
  "VCaP" = "#FC8D62",
  "PC3" = "#FFA500",      
  "DU145" = "#9ACD32",     
  "LNCaP" = "#9370DB",     
  "22RV1" = "#FF1493"     
)

# Create the boxplot with the specified style
p <- ggplot(data, aes(x = group, y = mRNA, color = group)) +
    stat_boxplot(geom = "errorbar", width = 0.3, linewidth = 0.6) +  # Add whisker caps
    geom_boxplot(
        fill = NA,  # No fill color for boxes
        alpha = 1,  # Full opacity for lines
        outlier.shape = NA,
        outlier.size = 1.2,
        outlier.alpha = 0.8,
        size = 0.6,  # Slightly thicker lines for visibility
        width = 0.6
    ) +
    geom_jitter(
        aes(color = group),
        width = 0.2, 
        alpha = 0.6,  # Transparent points
        size = 3.5,
        stroke = 0
    ) +
    scale_color_manual(values = group_colors) +  # Use color instead of fill
    labs(
        x = "Cell line",
        y = expression("Expression level (log"[2]*" TPM)"),
        color = "group",
        title = "DOCK2 expression across cell lines"
    ) +
    theme_minimal() +
    theme(
        axis.text.x = element_text(angle = 0, hjust = 0.5, size = 12, color = "black"),
        axis.text.y = element_text(size = 12, color = "black"),
        axis.title = element_text(size = 14, hjust=0.5),
        legend.position = "none",
        legend.title = element_text(size = 11),
        axis.ticks = element_line(color = "black", linewidth = 0.4),  # Add axis ticks
        axis.ticks.length = unit(0.15, "cm"),  # Control tick length
        legend.text = element_text(size = 10),
        panel.grid.major = element_blank(),  # Remove major grid lines,
        panel.grid.minor = element_blank(),  # Remove minor grid lines
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA),
        plot.title = element_text(size = 14, hjust=0.5),
        axis.line = element_line(color = "black", size = 0.3),  # Add axis lines
        panel.border = element_blank()  # Remove panel border
    ) +
    scale_y_continuous(
        limits = c(0, max(data$mRNA, na.rm = TRUE) * 1.1),
        breaks = seq(0, 6, by = 2)
    )

# Display the plot
print(p)

# Optional: Save the plot
# ggsave("boxplot_mRNA_expression.png", plot = p, width = 10, height = 6, dpi = 300)

# Print summary statistics
print("Summary statistics by group:")
summary_stats <- data %>%
  group_by(group) %>%
  summarise(
    count = n(),
    mean = round(mean(mRNA, na.rm = TRUE), 3),
    median = round(median(mRNA, na.rm = TRUE), 3),
    sd = round(sd(mRNA, na.rm = TRUE), 3),
    min = round(min(mRNA, na.rm = TRUE), 3),
    max = round(max(mRNA, na.rm = TRUE), 3)
  )
print(summary_stats)
