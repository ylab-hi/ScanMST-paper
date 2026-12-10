# Horizontal bar chart of link subcategory counts (log10 x) for Gene-Neo and
# Intra-Gene adjacent segment pairs.
# Usage: Rscript link_subcategories_barplot.R [link_subcategories_distribution.tsv] [link_subcategories_distribution.pdf]
# Input columns: link_subcategory, count
suppressMessages({library(ggplot2); library(dplyr)})

args <- commandArgs(trailingOnly = TRUE)
in_tsv  <- if (length(args) >= 1) args[1] else "link_subcategories_distribution.tsv"
out_pdf <- if (length(args) >= 2) args[2] else "link_subcategories_distribution.pdf"

subcategory_counts <- read.delim(in_tsv, header = TRUE, sep = "\t") %>% arrange(count)

desired_order <- c("3prime-neo-exon", "5prime-neo-exon", "tandem-exon", "dispersed-exon",
                   "novel-exon-insertion", "exon-recombination")
extra <- setdiff(subcategory_counts$link_subcategory, desired_order)
if (length(extra) > 0) warning("Subcategories not in desired order: ", paste(extra, collapse = ", "))
subcategory_counts$link_subcategory <- factor(subcategory_counts$link_subcategory, levels = desired_order)

colors <- c(
    "3prime-neo-exon" = "#8dd3c7",
    "5prime-neo-exon" = "#8dd3c7",
    "tandem-exon" = "#fdb462",
    "dispersed-exon" = "#fdb462",
    "exon-recombination" = "#fdb462",
    "novel-exon-insertion" = "#fdb462"
)

p <- ggplot(subcategory_counts,
            aes(x = count, y = reorder(link_subcategory, -as.numeric(link_subcategory)),
                fill = link_subcategory)) +
    geom_bar(stat = "identity", width = 0.5) +
    geom_text(aes(label = count), hjust = 0.1, size = 4, color = "black") +
    labs(x = "Count", y = "Link Subcategory", title = "Distribution of Link Subcategories") +
    scale_fill_manual(values = colors) +
    scale_x_log10() +
    theme_minimal(base_family = "Arial") +
    theme(axis.title = element_text(size = 16, color = "black"),
          axis.text.y = element_text(size = 14, color = "black"),
          axis.text.x = element_text(size = 14, color = "black"),
          axis.line.x = element_line(color = "black"),
          axis.line.y = element_line(color = "black"),
          axis.ticks.x = element_line(color = "black"),
          axis.ticks.y = element_line(color = "black"),
          plot.margin = margin(5, 5, 5, 5),
          legend.position = "none",
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank())

ggsave(out_pdf, plot = p, width = 10, height = 6, units = "in", device = cairo_pdf)
