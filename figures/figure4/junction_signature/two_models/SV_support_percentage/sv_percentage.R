library("ggplot2")
library("dplyr")
library("ggcharts")
library("webr")
library("ggpattern")

data <- read.delim("./data/combined_adjacent_sv_with_sv_details_one_corrected_with_diffs_with_mechanism.txt", header=TRUE, sep="\t");


# calculate the percentage of sv_support==yes for each link_seq_category
 sv_percentage <- data %>%
   group_by(link_seq_category) %>%
   summarise(
     total = n(),
     sv_yes = sum(sv_support == "yes"),
     sv_percentage = (sv_yes / total) * 100
   )
# sort sv_percentage by link_seq_category from small to large
 sv_percentage <- sv_percentage %>%
   arrange(factor(link_seq_category, levels = c("microhomology", "blunt_end", "microinsertion")))
 
sv_percentage$link_seq_category <- factor(sv_percentage$link_seq_category, 
                                           levels = c("microhomology", "blunt_end", "microinsertion")) 
 
ggplot(sv_percentage, aes(x = link_seq_category, y = sv_percentage, fill = "SV-supported")) +
    geom_bar(stat = "identity", width = 0.4) +
    geom_bar(aes(y = 100, fill = "No SV-supported"), stat = "identity", width = 0.4) +
    geom_bar(aes(fill = "SV-supported"), stat = "identity", width = 0.4) +
    labs(title = "Percentage of segment links supported by SVs",
         x = "",
         y = "Percentage of segment links (%)",
         fill = "") +
    theme_classic() +
    theme(
        plot.title = element_text(hjust = 0.5, size = 17),
        axis.text.x = element_text(angle = 0, hjust = 0.5, size = 14, color = "black"),
        axis.text.y = element_text(size = 14, color = "black"),
        axis.title.x = element_text(size = 16, margin = margin(t = 10)),
        axis.title.y = element_text(size = 16, margin = margin(r = 10)),
        axis.line = element_line(color = "black", linewidth = 0.5),
        axis.ticks = element_line(color = "black", linewidth = 0.5),
        legend.position = "right",
        legend.text = element_text(size = 12)
    ) +
    scale_y_continuous(limits = c(0, 100)) +
    scale_fill_manual(values = c("SV-supported" = "#1f78b4", 
                                 "No SV-supported" = "#f1f2f2"),
                      breaks = c("SV-supported", "No SV-supported"))
