# Figure S2e: number of MSTs per GIAB reference sample (HG002/HG004/HG005),
# stacked by segment count (2 segments vs >2 segments).
# Usage: Rscript mst_number_barplot.R [mst_number_barplot.tsv] [mst_number_barplot.pdf]
# Input columns: cell_name, two_segments, more_than_two_segments, total
suppressMessages({library(ggplot2); library(dplyr); library(tidyr)})

args <- commandArgs(trailingOnly = TRUE)
in_tsv  <- if (length(args) >= 1) args[1] else "mst_number_barplot.tsv"
out_pdf <- if (length(args) >= 2) args[2] else "mst_number_barplot.pdf"

tsv <- read.delim(in_tsv, header = TRUE, sep = "\t", check.names = FALSE)

counts <- tsv %>%
    select(cell_name, `2 segments` = two_segments, `>2 segments` = more_than_two_segments, total) %>%
    pivot_longer(c(`2 segments`, `>2 segments`), names_to = "segment_group", values_to = "n")
order_lv <- tsv %>% arrange(desc(total)) %>% pull(cell_name)
counts$cell_name <- factor(counts$cell_name, levels = order_lv)
counts$segment_group <- factor(counts$segment_group, levels = c("2 segments", ">2 segments"))  # first level on top

totals <- counts %>% distinct(cell_name, total)
p <- ggplot(counts, aes(x = cell_name, y = n, fill = segment_group)) +
    geom_bar(stat = "identity", position = "stack", width = 0.6) +
    geom_text(data = totals, aes(x = cell_name, y = total, label = total),
              inherit.aes = FALSE, vjust = -0.3, size = 4) +
    scale_fill_manual(values = c("2 segments" = "#c3cad4", ">2 segments" = "#5e6b7d"),
                      breaks = c("2 segments", ">2 segments"), name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.1))) +
    labs(x = "Sample", y = "Number of MSTs", title = "MST numbers by sample") +
    theme_bw(base_family = "Arial") +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "black", linewidth = 0.5),
          axis.title = element_text(size = 13, color = "black"),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 11, color = "black"),
          axis.text.y = element_text(size = 11, color = "black"),
          axis.ticks = element_line(color = "black"),
          legend.position = c(0.72, 0.85),
          legend.background = element_blank(),
          legend.key.size = unit(0.4, "cm"),
          legend.text = element_text(size = 10),
          plot.title = element_text(size = 14, hjust = 0.5))

# When no sample has a >2-segment MST, the legend key for it would be empty:
# drop the legend and state it directly in the panel instead.
if (sum(tsv$more_than_two_segments) == 0) {
    p <- p + theme(legend.position = "none") +
        annotate("text", x = nlevels(counts$cell_name) + 0.4, y = max(totals$total),
                 label = "All MSTs have\n2 segments", hjust = 1, vjust = 1,
                 size = 3.6, family = "Arial", lineheight = 0.9)
}

ggsave(out_pdf, plot = p, width = 3.2, height = 3.5, units = "in", device = cairo_pdf)
