# Figure 7g: MET expression (counts per million) per chordoma patient.
# Chord20c is highlighted in red, all other patients in gray.
# Usage: Rscript met_expression_barplot.R [MET_expression.cpm.txt] [met_expression_barplot.pdf]
# Input: wide table, first column `Gene` (MET), one column per patient (CPM)
suppressMessages({library(ggplot2); library(dplyr); library(tidyr)})

args <- commandArgs(trailingOnly = TRUE)
in_txt  <- if (length(args) >= 1) args[1] else "MET_expression.cpm.txt"
out_pdf <- if (length(args) >= 2) args[2] else "met_expression_barplot.pdf"

highlight <- "Chord20c"

data <- read.delim(in_txt, header = TRUE, sep = "\t", check.names = FALSE) %>%
    pivot_longer(-Gene, names_to = "patient", values_to = "cpm") %>%
    mutate(patient = sub("^(.)", "\\U\\1", patient, perl = TRUE))   # chord8b -> Chord8b
stopifnot(highlight %in% data$patient)
data$patient <- factor(data$patient, levels = data$patient[order(-data$cpm)])
data$fill <- ifelse(data$patient == highlight, "highlight", "other")

p <- ggplot(data, aes(x = patient, y = cpm, fill = fill)) +
    geom_col(width = 0.6) +
    scale_fill_manual(values = c(highlight = "#e24b4a", other = "#909cac"), guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Patient", y = "Counts per million", title = "MET expression level") +
    theme_bw(base_family = "Arial") +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "black", linewidth = 0.5),
          axis.title = element_text(size = 12, color = "black"),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 10, color = "black"),
          axis.text.y = element_text(size = 10, color = "black"),
          axis.ticks = element_line(color = "black"),
          plot.title = element_text(size = 13, hjust = 0.5))

ggsave(out_pdf, plot = p, width = max(2.6, 0.32 * nrow(data) + 1.2), height = 3.5,
       units = "in", device = cairo_pdf)
