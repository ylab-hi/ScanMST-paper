# Figure 2e: donut of MST-derived peptides by transcript segment category.
# Usage: Rscript peptide_distribution_donut.R [peptide_distribution_donut.tsv] [peptide_distribution_donut.pdf]
# Input columns: category, count, percentage
suppressMessages({library(ggplot2); library(dplyr)})

args <- commandArgs(trailingOnly = TRUE)
in_tsv  <- if (length(args) >= 1) args[1] else "peptide_distribution_donut.tsv"
out_pdf <- if (length(args) >= 2) args[2] else "peptide_distribution_donut.pdf"

data <- read.delim(in_tsv, header = TRUE, sep = "\t", check.names = FALSE)

colors <- c("Canonical segment" = "#4292c6", "Splice-variant segment" = "#41ab5d",
            "Gene-fusion segment" = "#fd8d3c", "Neo-segment" = "#6e778f",
            "Segment-segment junction" = "#9467bd", "Multi-segment junction" = "#c5b0d5")

unknown <- setdiff(data$category, names(colors))
if (length(unknown) > 0) stop("Unknown category(s): ", paste(unknown, collapse = ", "))

lv <- names(colors)[names(colors) %in% data$category]
df <- data %>%
    transmute(category = factor(category, levels = lv), count) %>%
    arrange(category) %>%
    mutate(percentage = count / sum(count) * 100,
           ymax = cumsum(percentage),
           ymin = c(0, head(ymax, n = -1)),
           labelPosition = (ymax + ymin) / 2,
           label = paste0(count, " (", round(percentage), "%)"))

p <- ggplot(df, aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 3.4, fill = category)) +
    geom_rect(color = "white", linewidth = 1) +
    geom_text(x = 4.55, aes(y = labelPosition, label = label), size = 4.5, family = "Arial") +
    scale_fill_manual(values = colors[lv], name = NULL) +
    coord_polar(theta = "y", start = 0, direction = 1) +
    xlim(c(2, 4.8)) +
    theme_void(base_family = "Arial") +
    theme(plot.title = element_text(size = 16, hjust = 0.5),
          legend.text = element_text(size = 12),
          legend.key.size = unit(0.45, "cm")) +
    labs(title = "MST-derived peptides")

cairo_pdf(out_pdf, width = 7.5, height = 5, family = "Arial")
print(p)
invisible(dev.off())
