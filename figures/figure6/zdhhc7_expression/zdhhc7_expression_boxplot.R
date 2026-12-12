# Figure 6c: ZDHHC7 mRNA expression across prostate cancer cell lines.
# Usage: Rscript zdhhc7_expression_boxplot.R [zdhhc7_expression_boxplot.tsv] [zdhhc7_expression_boxplot.pdf]
# Input columns: ID, group, Treatment, Batch, mRNA
suppressMessages({library(ggplot2); library(dplyr)})

args <- commandArgs(trailingOnly = TRUE)
in_tsv  <- if (length(args) >= 1) args[1] else "zdhhc7_expression_boxplot.tsv"
out_pdf <- if (length(args) >= 2) args[2] else "zdhhc7_expression_boxplot.pdf"

data <- read.delim(in_tsv, header = TRUE, sep = "\t", check.names = FALSE)

group_colors <- c(
    "VCaP"  = "#FC8D62",
    "PC3"   = "#FFA500",
    "DU145" = "#9ACD32",
    "LNCaP" = "#9370DB",
    "22RV1" = "#FF1493"
)

unknown <- setdiff(unique(data$group), names(group_colors))
if (length(unknown) > 0) stop("Unknown group(s): ", paste(unknown, collapse = ", "))

order_lv <- data %>%
    group_by(group) %>%
    summarise(mean_mRNA = mean(mRNA, na.rm = TRUE), .groups = "drop") %>%
    arrange(mean_mRNA) %>%
    pull(group)
data$group <- factor(data$group, levels = order_lv)

p <- ggplot(data, aes(x = group, y = mRNA, color = group)) +
    stat_boxplot(geom = "errorbar", width = 0.3, linewidth = 0.6) +
    geom_boxplot(
        fill = NA,
        alpha = 1,
        outlier.shape = NA,
        linewidth = 0.6,
        width = 0.6
    ) +
    geom_jitter(
        position = position_jitter(width = 0.2, height = 0, seed = 42),
        alpha = 0.6,
        size = 3.5,
        stroke = 0
    ) +
    scale_color_manual(values = group_colors) +
    scale_y_continuous(
        limits = c(0, max(data$mRNA, na.rm = TRUE) * 1.1),
        breaks = seq(0, 6, by = 2)
    ) +
    labs(
        x = "Cell line",
        y = expression("Expression level (log"[2]*" TPM)"),
        color = "group",
        title = "ZDHHC7 expression across cell lines"
    ) +
    theme_minimal(base_family = "Arial") +
    theme(
        axis.text.x = element_text(angle = 0, hjust = 0.5, size = 12, color = "black"),
        axis.text.y = element_text(size = 12, color = "black"),
        axis.title = element_text(size = 14, hjust = 0.5, color = "black"),
        axis.ticks = element_line(color = "black", linewidth = 0.4),
        axis.ticks.length = unit(0.15, "cm"),
        axis.line = element_line(color = "black", linewidth = 0.3),
        legend.position = "none",
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA),
        panel.border = element_blank(),
        plot.title = element_text(size = 14, hjust = 0.5, color = "black")
    )

ggsave(out_pdf, plot = p, width = 5.5, height = 4.5, units = "in", device = cairo_pdf)
