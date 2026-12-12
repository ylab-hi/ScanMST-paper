# Figure S7b (right): donut of transcript segment link annotation categories
# (tg_pair_category) pooled over all cell lines. Boxed "Category (xx.x%)" labels sit
# outside the ring with leader lines.
# Usage: Rscript segment_link_annotation_donut.R [segment_link_annotation_donut.tsv] [segment_link_annotation_donut.pdf]
# Input columns: tg_pair_category, count, ratio
suppressMessages({library(ggplot2); library(dplyr)})

args <- commandArgs(trailingOnly = TRUE)
in_tsv  <- if (length(args) >= 1) args[1] else "segment_link_annotation_donut.tsv"
out_pdf <- if (length(args) >= 2) args[2] else "segment_link_annotation_donut.pdf"

data <- read.delim(in_tsv, header = TRUE, sep = "\t")

desired_tg_order <- c("Gene-Neo", "Neo-Neo", "Inter-Gene", "Intra-Gene")
colors <- c("Gene-Neo" = "#b8d7e9", "Neo-Neo" = "#d6c7da",
            "Inter-Gene" = "#a5c9a5", "Intra-Gene" = "#fdcb8c")

stopifnot(all(data$tg_pair_category %in% desired_tg_order))
df <- data %>%
    mutate(tg_pair_category = factor(tg_pair_category, levels = desired_tg_order)) %>%
    arrange(tg_pair_category) %>%
    mutate(ratio = count / sum(count))

# angles clockwise from 12 o'clock; Gene-Neo starts just right of the top
r0 <- 0.6; r1 <- 1.0; r_lab <- 1.45; start <- 0.15 * pi
df <- df %>% mutate(end = start + 2 * pi * cumsum(ratio), beg = end - 2 * pi * ratio,
                    mid = (beg + end) / 2,
                    label = sprintf("%s\n(%.1f%%)", tg_pair_category, 100 * ratio))

ring <- bind_rows(lapply(seq_len(nrow(df)), function(i) {
    a <- seq(df$beg[i], df$end[i], length.out = 100)
    data.frame(cat = df$tg_pair_category[i],
               x = c(r1 * sin(a), r0 * sin(rev(a))),
               y = c(r1 * cos(a), r0 * cos(rev(a))))
}))
lab <- df %>% mutate(x0 = r1 * sin(mid), y0 = r1 * cos(mid),
                     xs = 1.22 * sin(mid), ys = 1.22 * cos(mid),   # leader stops short of the box
                     x1 = r_lab * sin(mid), y1 = r_lab * cos(mid))

p <- ggplot() +
    geom_polygon(data = ring, aes(x, y, fill = cat), colour = "white", linewidth = 0.8) +
    geom_segment(data = lab, aes(x = x0, y = y0, xend = xs, yend = ys), linewidth = 0.3) +
    geom_label(data = lab, aes(x = x1, y = y1, label = label), size = 3.3, fill = "white",
               family = "Arial", lineheight = 0.9, label.r = unit(0, "pt"),
               label.size = 0.3, label.padding = unit(1.5, "pt")) +
    annotate("text", x = 0, y = -1.95, label = "All cell lines", size = 4.6, family = "Arial") +
    scale_fill_manual(values = colors, guide = "none") +
    coord_fixed(xlim = c(-1.9, 1.9), ylim = c(-2.05, 1.8), clip = "off") +
    theme_void(base_family = "Arial")

ggsave(out_pdf, plot = p, width = 3.4, height = 3.4, units = "in", device = cairo_pdf)
