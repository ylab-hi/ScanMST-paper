
library("ggplot2")
library("dplyr")

data <- read.delim("../data/combined_adjacentTGs.txt", header=TRUE, sep="\t");

# make a barplot of the data on the column of "tg_pair_category", rule out "Inter-Gene" and "Neo-Neo"
data <- data %>% filter(tg_pair_category != "Inter-Gene" & tg_pair_category != "Neo-Neo")

# for the column link_subcategory, replace "partial-tandem-exon" with "tandem-exon"
data$link_subcategory <- gsub("partial-tandem-exon", "tandem-exon", data$link_subcategory)

# unique set of link_subcategory
unique(data$link_subcategory)


# Count the occurrences of each link_subcategory
subcategory_counts <- data %>%
    group_by(link_subcategory) %>%
    summarise(count = n()) %>%
    arrange(count) # Arrange by count for better visualization

# Define the desired order
desired_order <- c("3prime-neo-exon", "5prime-neo-exon", "tandem-exon", "dispersed-exon",  "novel-exon-insertion", "exon-recombination")

# Convert link_subcategory to a factor with the desired order
subcategory_counts$link_subcategory <- factor(subcategory_counts$link_subcategory, levels = desired_order)

# Manually specify colors
colors <- c(
    "3prime-neo-exon" = "#8dd3c7",
    "5prime-neo-exon" = "#8dd3c7",
    "tandem-exon" = "#fdb462",
    "dispersed-exon" = "#fdb462",
    "exon-recombination" = "#fdb462",
    "novel-exon-insertion" = "#fdb462"
)

# Create the barplot
p <- ggplot(subcategory_counts, aes(x = count, y = reorder(link_subcategory, -as.numeric(link_subcategory)), fill = link_subcategory)) +
    geom_bar(stat = "identity", width = 0.5) +
    geom_text(aes(label = count), hjust = 0.1, size = 4, color = "black") +
    labs(x = "Count", y = "Link Subcategory", title = "Distribution of Link Subcategories") +
    scale_fill_manual(values = colors) + # Set colors manually
    scale_x_log10() + # Apply log10 scale to the x-axis
    theme_minimal() +
    theme(legend.text = element_text(size = 14,color = "black"),
          legend.title = element_text(size = 15, color = "black"),
          axis.title = element_text(size = 16, color = "black"),
          axis.text.y = element_text(size = 14,color = "black"),
          axis.text.x = element_text(size = 14,color = "black"),# Increase y-axis label size
          axis.line.x = element_line(color = "black"),
          axis.line.y = element_line(color = "black"),
          axis.ticks.x = element_line(color = "black"), # Add black x-axis ticks
          axis.ticks.y = element_line(color = "black"),
          plot.margin = margin(5, 5, 5, 5),
          legend.position = "none",
          panel.grid.major = element_blank(), # Remove major grid lines
          panel.grid.minor = element_blank()) # Remove minor grid lines

# Save the plot as PDF
ggsave("link_subcategories_distribution.pdf", plot = p, width = 10, height = 6, units = "in", dpi = 300)