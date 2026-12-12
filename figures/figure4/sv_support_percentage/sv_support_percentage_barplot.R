# Figure 4c: % of junctions with / without SV support per junction signature.
# Usage: Rscript sv_support_percentage_barplot.R [sv_support_percentage.tsv] [sv_support_percentage.pdf]
# Input columns: link_seq_category, total, sv_yes, sv_percentage
suppressMessages({library(ggplot2); library(dplyr)})

args <- commandArgs(trailingOnly = TRUE)
in_tsv  <- if (length(args) >= 1) args[1] else "sv_support_percentage.tsv"
out_pdf <- if (length(args) >= 2) args[2] else "sv_support_percentage.pdf"

signature_levels <- c("microhomology", "blunt_end", "microinsertion")
signature_labels <- c(microhomology = "microhomology", blunt_end = "blunt end",
                      microinsertion = "microinsertion")

sv_percentage <- read.delim(in_tsv, header = TRUE, sep = "\t", check.names = FALSE)
unknown <- setdiff(unique(sv_percentage$link_seq_category), signature_levels)
if (length(unknown) > 0) stop("Unexpected link_seq_category values: ", paste(unknown, collapse = ", "))

sv_percentage <- sv_percentage %>%
    mutate(sv_percentage = (sv_yes / total) * 100,
           link_seq_category = factor(link_seq_category, levels = signature_levels))

p <- ggplot(sv_percentage, aes(x = link_seq_category)) +
    geom_col(aes(y = 100, fill = "Without SV support"), width = 0.5) +
    geom_col(aes(y = sv_percentage, fill = "With SV support"), width = 0.5) +
    scale_x_discrete(labels = signature_labels) +
    scale_y_continuous(limits = c(0, 100), breaks = c(0, 25, 50, 75, 100),
                       expand = expansion(mult = c(0, 0.02))) +
    scale_fill_manual(values = c("With SV support" = "#1f78b4",
                                 "Without SV support" = "#f1f2f2"),
                      breaks = c("With SV support", "Without SV support")) +
    labs(x = NULL, y = "Percentage of junctions (%)", fill = NULL) +
    theme_classic(base_size = 9, base_family = "Arial") +
    theme(axis.text = element_text(color = "black"),
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
          axis.line = element_line(color = "black", linewidth = 0.4),
          axis.ticks = element_line(color = "black", linewidth = 0.4),
          legend.position = "bottom",
          legend.text = element_text(size = 8),
          legend.key.size = unit(8, "pt"),
          legend.margin = margin(0, 0, 0, 0))

ggsave(out_pdf, plot = p, width = 2.6, height = 3.2, units = "in", device = cairo_pdf)
