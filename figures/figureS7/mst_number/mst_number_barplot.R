# Figure S7a: number of MSTs per chordoma cell line (log10 axis); light bar = all MSTs,
# dark bar = MSTs with >2 segments (overlaid from the axis so bar tops stay honest).
# Usage: Rscript mst_number_barplot.R [mst_number_barplot.tsv] [mst_number_barplot.pdf]
# Input columns: sample, label, two_segments, more_than_two_segments, total
suppressMessages({library(ggplot2); library(dplyr)})

args <- commandArgs(trailingOnly = TRUE)
in_tsv  <- if (length(args) >= 1) args[1] else "mst_number_barplot.tsv"
out_pdf <- if (length(args) >= 2) args[2] else "mst_number_barplot.pdf"

light <- "#ecd5bd"; dark <- "#b07a45"

counts <- read.delim(in_tsv, header = TRUE, sep = "\t", check.names = FALSE) %>%
    arrange(desc(total))
counts$label <- factor(counts$label, levels = counts$label)

bars <- bind_rows(
    counts %>% transmute(label, n = total, group = "2 segments"),
    counts %>% transmute(label, n = more_than_two_segments, group = ">2 segments")
) %>% filter(n > 0)
bars$group <- factor(bars$group, levels = c("2 segments", ">2 segments"))

p <- ggplot(bars, aes(x = label, y = n, fill = group)) +
    geom_col(position = "identity", width = 0.6) +
    geom_text(data = counts, aes(x = label, y = total, label = total),
              inherit.aes = FALSE, vjust = -0.3, size = 3.5) +
    scale_fill_manual(values = c("2 segments" = light, ">2 segments" = dark),
                      breaks = c(">2 segments", "2 segments"), name = NULL) +
    scale_y_log10(breaks = c(1, 10, 100, 1000), labels = c("1", "10", "100", "1000"),
                  expand = expansion(mult = c(0, 0.12))) +
    coord_cartesian(ylim = c(1, NA)) +
    labs(x = NULL, y = "The number of MSTs", title = "MST number distribution") +
    theme_bw(base_family = "Arial") +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "black", linewidth = 0.5),
          axis.title = element_text(size = 12, color = "black"),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 10, color = "black"),
          axis.text.y = element_text(size = 10, color = "black"),
          axis.ticks = element_line(color = "black"),
          legend.position = "top",
          legend.background = element_blank(),
          legend.key.size = unit(0.35, "cm"),
          legend.text = element_text(size = 9),
          legend.margin = margin(0, 0, 0, 0),
          plot.title = element_text(size = 13, hjust = 0.5))

ggsave(out_pdf, plot = p, width = max(2.6, 0.32 * nrow(counts) + 1.2), height = 3.5,
       units = "in", device = cairo_pdf)
