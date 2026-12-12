# Figure 4d: density of |junction breakpoint - SV breakpoint| per junction signature,
# junctions with SV support only (both ends of each junction pooled).
# Usage: Rscript breakpoint_link_distance_density.R [breakpoint_link_distance.tsv] [breakpoint_link_distance.pdf]
# Input columns: link_seq_category, abs_link_sv_diff
suppressMessages({library(ggplot2); library(dplyr); library(scales)})

args <- commandArgs(trailingOnly = TRUE)
in_tsv  <- if (length(args) >= 1) args[1] else "breakpoint_link_distance.tsv"
out_pdf <- if (length(args) >= 2) args[2] else "breakpoint_link_distance.pdf"

signature_levels <- c("microhomology", "blunt_end", "microinsertion")
signature_labels <- c(microhomology = "microhomology", blunt_end = "blunt end",
                      microinsertion = "microinsertion")
signature_colors <- c(microhomology = "#fc8d62", blunt_end = "#8da0cb",
                      microinsertion = "#a6d854")

abs_data <- read.delim(in_tsv, header = TRUE, sep = "\t", check.names = FALSE)
unknown <- setdiff(unique(abs_data$link_seq_category), signature_levels)
if (length(unknown) > 0) stop("Unexpected link_seq_category values: ", paste(unknown, collapse = ", "))

abs_data <- abs_data %>%
    filter(!is.na(abs_link_sv_diff)) %>%
    mutate(link_seq_category = factor(link_seq_category, levels = signature_levels))

p <- ggplot(abs_data, aes(x = abs_link_sv_diff, fill = link_seq_category)) +
    geom_density(alpha = 0.6, adjust = 0.5, linewidth = 0.3) +
    scale_fill_manual(values = signature_colors, labels = signature_labels) +
    scale_x_continuous(
        transform = "pseudo_log",
        breaks = c(-1, 0, 1, 10, 100, 1000, 10000, 100000),
        labels = function(x) ifelse(abs(x) > 1000 & x != 0,
                                    scales::scientific(x, digits = 1), scales::comma(x))
    ) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.05))) +
    labs(title = "Breakpoint-to-link distance distribution",
         x = "Absolute value of distance (bp)", y = "Probability density (per bp)",
         fill = "Junction signature") +
    theme_classic(base_size = 9, base_family = "Arial") +
    theme(plot.title = element_text(hjust = 0.5, size = 9),
          axis.text = element_text(color = "black"),
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
          axis.line = element_line(color = "black", linewidth = 0.4),
          axis.ticks = element_line(color = "black", linewidth = 0.4),
          legend.position = "inside",
          legend.position.inside = c(0.98, 0.98),
          legend.justification = c(1, 1),
          legend.background = element_rect(color = "grey70", linewidth = 0.3),
          legend.title = element_text(size = 7),
          legend.text = element_text(size = 7),
          legend.key.size = unit(8, "pt"),
          legend.margin = margin(3, 4, 3, 4))

ggsave(out_pdf, plot = p, width = 3.6, height = 2.8, units = "in", device = cairo_pdf)
