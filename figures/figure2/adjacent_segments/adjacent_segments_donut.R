# Figure 2g: donut of adjacent segment pair categories (tg_pair_category).
# Usage: Rscript adjacent_segments_donut.R [adjacent_segments_distribution.tsv] [adjacent_segments_distribution.pdf]
# Input columns: tg_pair_category, count, ratio
suppressMessages({library(webr); library(ggplot2); library(dplyr); library(grid)})

args <- commandArgs(trailingOnly = TRUE)
in_tsv  <- if (length(args) >= 1) args[1] else "adjacent_segments_distribution.tsv"
out_pdf <- if (length(args) >= 2) args[2] else "adjacent_segments_distribution.pdf"

data <- read.delim(in_tsv, header = TRUE, sep = "\t")

desired_tg_order <- c("Gene-Neo", "Intra-Gene", "Inter-Gene", "Neo-Neo")
colors <- c("Gene-Neo" = "#b8d7e9", "Intra-Gene" = "#fdcb8c",
            "Inter-Gene" = "#a5c9a5", "Neo-Neo" = "#d6c7da")

stopifnot(all(data$tg_pair_category %in% desired_tg_order))
df <- data %>%
    transmute(tg_pair_category = factor(tg_pair_category, levels = desired_tg_order), count) %>%
    arrange(tg_pair_category)

# PieDonut has no palette argument (it calls the internal gg_color_hue());
# override it for this session only.
assignInNamespace("gg_color_hue", function(n) unname(colors[seq_len(n)]), ns = "webr")
# webr's transparent() theme draws a zero-width frame that cairo still renders
assignInNamespace("transparent", function(size = 0) theme(
    rect = element_rect(fill = "transparent", colour = NA),
    panel.background = element_rect(fill = "transparent", colour = NA),
    panel.border = element_blank(), panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()), ns = "webr")

# Category name outside the ring, percentage inside the ring.
# Slices too thin for text (< inside_min) keep name + % outside.
r0 <- 0.6; r1 <- 0.9; start <- 4 * pi / 2 - 0.3; inside_min <- 0.05
pct <- sprintf("%.1f%%", 100 * df$count / sum(df$count))
small <- df$count / sum(df$count) < inside_min
levels(df$tg_pair_category) <- ifelse(small, paste0(levels(df$tg_pair_category), "\n", pct),
                                      levels(df$tg_pair_category))

cairo_pdf(out_pdf, width = 6, height = 6, family = "Arial")
PieDonut(df, aes(tg_pair_category, count = count),
         r0 = r0, r1 = r1, start = start,
         pieAlpha = 1, color = "white", showRatioPie = FALSE,
         labelposition = 1, pieLabelSize = 4.5, showPieName = FALSE, family = "Arial")

# percentages inside the ring: overlay a text-only ggplot with the same layout
# as PieDonut's (theme_no_axes + coord_fixed + limits +-1.5), so coordinates match
end <- cumsum(df$count) / sum(df$count) * 2 * pi + start
mid <- end - (df$count / sum(df$count)) * pi
rad <- (r0 + r1) / 2
lab <- data.frame(x = rad * sin(mid), y = rad * cos(mid), pct = pct)[!small, ]
r3 <- 1.2 + 0.3
overlay <- ggplot() + ggforce::theme_no_axes() + coord_fixed() +
    geom_text(aes(x, y, label = pct), data = lab, size = 4.5, family = "Arial") +
    webr:::transparent() + xlim(r3 * c(-1, 1)) + ylim(r3 * c(-1, 1))
print(overlay, vp = viewport(height = 1, width = 1))
grid.text("Transcript\nsegment link\nannotation", x = 0.5, y = 0.5,
          gp = gpar(fontsize = 16, fontfamily = "Arial", fontface = "plain"))
invisible(dev.off())
