library("ggplot2")
library("dplyr")
library("ggcharts")
library("webr")
library("ggpattern")

data <- read.delim("../data/combined_adjacent_sv.txt", header=TRUE, sep="\t");

### Specify the desired order for tg_pair_category
### desired_tg_order <- c("Gene-Neo", "Intra-Gene", "Inter-Gene", "Neo-Neo") # Replace with your actual categories and desired order

# subset the data to include only the desired tg_pair_category values, make it as a function
subset_data <- function(data, desired_tg_pair) {
  # Filter the data to include only the desired tg_pair_category values
  filtered_data <- data[data$tg_pair_category == desired_tg_pair, ]
  
  # Check if any rows were filtered out
  if (nrow(filtered_data) == 0) {
    stop("No rows found for the specified tg_pair_category values.")
  }
  
  return(filtered_data)
}
################################################################################
# selected_data <- subset_data(data, "Inter-Gene");
# selected_data <- subset_data(data, "Gene-Neo");
# selected_data <- subset_data(data, "Intra-Gene");
# selected_data <- subset_data(data, "Neo-Neo");
########################### Merged data SV support ####################################
# count the number of rows in the selected data, column is link_seq_category, not write a function
count_data <- data %>%
  group_by(link_seq_category, sv_support) %>%
  summarise(count = n())


# Reorder and color the categories
count_data$link_seq_category <- factor(count_data$link_seq_category, 
                                       levels = c("microhomology", "blunt_end", "microinsertion"))

# Create a stacked barplot
ggplot(count_data, aes(x = link_seq_category, y = count, fill = interaction(link_seq_category, sv_support), pattern = sv_support)) +
  geom_bar_pattern(stat = "identity", position = "stack", 
                   pattern_fill = "black",
                   pattern_angle = 45,
                   pattern_density = 0.1,
                   pattern_spacing = 0.025,
                   color = "black",
                   width = 0.4) +
  scale_pattern_manual(values = c("yes" = "stripe", "no" = "none")) +
  labs(title = "All data",
       x = "Link sequence category",
       y = "Number of Occurrences") +
  theme_classic() +  # Use classic theme to show axes
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5, size = 14, color = "black"),
    axis.text.y = element_text(size = 14, color= "black"),
    axis.title.x = element_text(size = 16, margin = margin(t = 10)),
    axis.title.y = element_text(size = 16, margin = margin(r = 10)),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.5)
  ) +
  scale_fill_manual(values = c(
    "microhomology.yes" = "#fc8d62", 
    "microhomology.no" = "#fc8d62", 
    "blunt_end.yes" = "#8da0cb", 
    "blunt_end.no" = "#8da0cb", 
    "microinsertion.yes" = "#a6d854", 
    "microinsertion.no" = "#a6d854"
  ))

# Save the plot
ggsave("All-data.pdf", width = 10.56, height = 10.27)

#########################################################################################
###########################Inter-Gene #####################################
selected_data <- subset_data(data, "Inter-Gene");
count_data <- selected_data %>%
    group_by(link_seq_category, sv_support) %>%
    summarise(count = n())


# Reorder and color the categories
count_data$link_seq_category <- factor(count_data$link_seq_category, 
                                       levels = c("microhomology", "blunt_end", "microinsertion"))

# Create a stacked barplot
ggplot(count_data, aes(x = link_seq_category, y = count, fill = interaction(link_seq_category, sv_support), pattern = sv_support)) +
    geom_bar_pattern(stat = "identity", position = "stack", 
                     pattern_fill = "black",
                     pattern_angle = 45,
                     pattern_density = 0.1,
                     pattern_spacing = 0.025,
                     color = "black",
                     width = 0.4) +
    scale_pattern_manual(values = c("yes" = "stripe", "no" = "none")) +
    labs(title = "Inter-Gene",
         x = "Link sequence category",
         y = "Number of Occurrences") +
    theme_classic() +  # Use classic theme to show axes
    theme(
        axis.text.x = element_text(angle = 0, hjust = 0.5, size = 14, color = "black"),
        axis.text.y = element_text(size = 14, color= "black"),
        axis.title.x = element_text(size = 16, margin = margin(t = 10)),
        axis.title.y = element_text(size = 16, margin = margin(r = 10)),
        axis.line = element_line(color = "black", linewidth = 0.5),
        axis.ticks = element_line(color = "black", linewidth = 0.5)
    ) +
    scale_fill_manual(values = c(
        "microhomology.yes" = "#fc8d62", 
        "microhomology.no" = "#fc8d62", 
        "blunt_end.yes" = "#8da0cb", 
        "blunt_end.no" = "#8da0cb", 
        "microinsertion.yes" = "#a6d854", 
        "microinsertion.no" = "#a6d854"
    ))
# Save the plot
ggsave("Inter-Gene.pdf", width = 10.56, height = 10.27)

#########################################################################################
###########################Gene-Neo #####################################
selected_data <- subset_data(data, "Gene-Neo");
count_data <- selected_data %>%
    group_by(link_seq_category, sv_support) %>%
    summarise(count = n())


# Reorder and color the categories
count_data$link_seq_category <- factor(count_data$link_seq_category, 
                                       levels = c("microhomology", "blunt_end", "microinsertion"))

# Create a stacked barplot
ggplot(count_data, aes(x = link_seq_category, y = count, fill = interaction(link_seq_category, sv_support), pattern = sv_support)) +
    geom_bar_pattern(stat = "identity", position = "stack", 
                     pattern_fill = "black",
                     pattern_angle = 45,
                     pattern_density = 0.1,
                     pattern_spacing = 0.025,
                     color = "black",
                     width = 0.4) +
    scale_pattern_manual(values = c("yes" = "stripe", "no" = "none")) +
    labs(title = "Gene-Neo",
         x = "Link sequence category",
         y = "Number of Occurrences") +
    theme_classic() +  # Use classic theme to show axes
    theme(
        axis.text.x = element_text(angle = 0, hjust = 0.5, size = 14, color = "black"),
        axis.text.y = element_text(size = 14, color= "black"),
        axis.title.x = element_text(size = 16, margin = margin(t = 10)),
        axis.title.y = element_text(size = 16, margin = margin(r = 10)),
        axis.line = element_line(color = "black", linewidth = 0.5),
        axis.ticks = element_line(color = "black", linewidth = 0.5)
    ) +
    scale_fill_manual(values = c(
        "microhomology.yes" = "#fc8d62", 
        "microhomology.no" = "#fc8d62", 
        "blunt_end.yes" = "#8da0cb", 
        "blunt_end.no" = "#8da0cb", 
        "microinsertion.yes" = "#a6d854", 
        "microinsertion.no" = "#a6d854"
    ))
# Save the plot
ggsave("Gene-Neo.pdf", width = 10.56, height = 10.27)
#########################################################################################
###########################Intra-Gene #####################################
selected_data <- subset_data(data, "Intra-Gene");
count_data <- selected_data %>%
    group_by(link_seq_category, sv_support) %>%
    summarise(count = n())


# Reorder and color the categories
count_data$link_seq_category <- factor(count_data$link_seq_category, 
                                       levels = c("microhomology", "blunt_end", "microinsertion"))

# Create a stacked barplot
ggplot(count_data, aes(x = link_seq_category, y = count, fill = interaction(link_seq_category, sv_support), pattern = sv_support)) +
    geom_bar_pattern(stat = "identity", position = "stack", 
                     pattern_fill = "black",
                     pattern_angle = 45,
                     pattern_density = 0.1,
                     pattern_spacing = 0.025,
                     color = "black",
                     width = 0.4) +
    scale_pattern_manual(values = c("yes" = "stripe", "no" = "none")) +
    labs(title = "Intra-Gene",
         x = "Link sequence category",
         y = "Number of Occurrences") +
    theme_classic() +  # Use classic theme to show axes
    theme(
        axis.text.x = element_text(angle = 0, hjust = 0.5, size = 14, color = "black"),
        axis.text.y = element_text(size = 14, color= "black"),
        axis.title.x = element_text(size = 16, margin = margin(t = 10)),
        axis.title.y = element_text(size = 16, margin = margin(r = 10)),
        axis.line = element_line(color = "black", linewidth = 0.5),
        axis.ticks = element_line(color = "black", linewidth = 0.5)
    ) +
    scale_fill_manual(values = c(
        "microhomology.yes" = "#fc8d62", 
        "microhomology.no" = "#fc8d62", 
        "blunt_end.yes" = "#8da0cb", 
        "blunt_end.no" = "#8da0cb", 
        "microinsertion.yes" = "#a6d854", 
        "microinsertion.no" = "#a6d854"
    ))
# Save the plot
ggsave("Intra-Gene.pdf", width = 10.56, height = 10.27)
