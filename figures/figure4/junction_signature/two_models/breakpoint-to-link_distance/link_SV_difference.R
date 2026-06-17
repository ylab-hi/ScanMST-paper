library("ggplot2")
library("dplyr")
library("ggcharts")
library("webr")
library("ggpattern")
library("tidyr")

data <- read.delim("./data/combined_adjacent_sv_with_sv_details_one_corrected_with_diffs_with_mechanism.txt", header=TRUE, sep="\t");


# select data column sv_support=yes and used columns link_sv_diff1 link_sv_diff2 values to generate a new data frame keep link_seq_category column, link_sv_diff1 link_sv_diff2 will be put in the same column named link_sv_diff
data_filtered <- data %>%
    filter(sv_support == "yes") %>%
    select(link_seq_category, link_sv_diff1, link_sv_diff2) %>%
    pivot_longer(cols = c(link_sv_diff1, link_sv_diff2), 
                 names_to = "link_sv_diff_type", 
                 values_to = "link_sv_diff") %>%
    filter(!is.na(link_sv_diff))

#########################################################################################
data <- read.delim("./data/combined_adjacent_sv_with_sv_details_one_corrected_with_diffs_with_mechanism.txt", header=TRUE, sep="\t");
abs_data_filtered <- data %>%
    filter(sv_support == "yes") %>%
    select(link_seq_category, abs_link_sv_diff1, abs_link_sv_diff2) %>%
    pivot_longer(cols = c(abs_link_sv_diff1, abs_link_sv_diff2), 
                 names_to = "link_sv_diff_type", 
                 values_to = "abs_link_sv_diff") %>%
    filter(!is.na(abs_link_sv_diff))


ggplot(abs_data_filtered, aes(x = abs_link_sv_diff, fill = link_seq_category)) +
    #geom_histogram(bins = 30, alpha = 0.7, position = "identity") +
    geom_density(alpha = 0.6,  adjust = 0.5) +
    scale_fill_manual(values = c("microhomology" = "#fc8d62", 
                                 "blunt_end" = "#8da0cb", 
                                 "microinsertion" = "#a6d854")) +
    labs(
        title = "Breakpoint-to-link distance distribution",
        x = "Absolute value of distance(bp)",
        y = "Density",
        fill = "Junction signature"
    ) +
    theme_classic() +
    theme(
        plot.title = element_text(hjust = 0.5, size = 17),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 14, color = "black"),
        axis.text.y = element_text(size = 14, color = "black"),
        axis.title.x = element_text(size = 16, margin = margin(t = 10)),
        axis.title.y = element_text(size = 16, margin = margin(r = 10)),
        axis.line = element_line(color = "black", linewidth = 0.5),
        axis.ticks = element_line(color = "black", linewidth = 0.5),
        legend.position = "right"
    ) +
    scale_x_continuous(
        trans = "pseudo_log",
        breaks = c(-100000, -10000, -1000, -100, -10, -1, 0, 1, 10, 100, 1000, 10000, 100000),
        labels = function(x) {
            ifelse(abs(x) > 1000 & x != 0,
                   scales::scientific(x, digits = 1),
                   scales::comma(x))
        }
    )