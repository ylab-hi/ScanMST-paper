# Figure 4f: natural vs effective distance of ICTL/ICRL junctions per SV-induced mechanism.
#   natural distance   = |breakpoint_source - breakpoint_target| in the reference genome
#   effective distance = |junction breakpoint - SV breakpoint| summed over both ends (rearranged genome)
# Paired t-test (effective vs natural, raw distances, one observation per junction) per mechanism.
# Usage: Rscript natural_vs_effective_distance_boxplot.R [natural_vs_effective_distance.tsv] [natural_vs_effective_distance.pdf]
# Input columns: mechanism, effective_distance, natural_distance
suppressMessages({library(ggplot2); library(dplyr); library(tidyr)})

args <- commandArgs(trailingOnly = TRUE)
in_tsv  <- if (length(args) >= 1) args[1] else "natural_vs_effective_distance.tsv"
out_pdf <- if (length(args) >= 2) args[2] else "natural_vs_effective_distance.pdf"

mech_levels <- c("splicing", "readthrough")
mech_labels <- c("SV-induced\nsplicing", "SV-induced\nreadthrough")

f_data <- read.delim(in_tsv, header = TRUE, sep = "\t", check.names = FALSE)
unknown <- setdiff(unique(f_data$mechanism), mech_levels)
if (length(unknown) > 0) stop("Unexpected mechanism values: ", paste(unknown, collapse = ", "))

stars <- function(p) {
    if (is.na(p)) return("NA")
    if (p < 1e-4) return("****")
    if (p < 1e-3) return("***")
    if (p < 1e-2) return("**")
    if (p < 0.05) return("*")
    "ns"
}

ttest <- do.call(rbind, lapply(mech_levels, function(mech) {
    d <- f_data %>% filter(mechanism == mech)
    p_val <- if (nrow(d) >= 2) t.test(d$effective_distance, d$natural_distance, paired = TRUE)$p.value else NA_real_
    data.frame(mechanism = mech, n = nrow(d), p_value = p_val, label = stars(p_val))
}))
ttest$mechanism <- factor(ttest$mechanism, levels = mech_levels, labels = mech_labels)

plot_data <- f_data %>%
    pivot_longer(c(effective_distance, natural_distance),
                 names_to = "distance_type", values_to = "distance_value") %>%
    mutate(distance_value = ifelse(distance_value == 0, 1, distance_value),
           mechanism = factor(mechanism, levels = mech_levels, labels = mech_labels),
           distance_type = factor(distance_type,
                                  levels = c("effective_distance", "natural_distance"),
                                  labels = c("E", "N")))

y_br <- max(plot_data$distance_value, na.rm = TRUE) * 2.5
bracket <- data.frame(mechanism = ttest$mechanism, label = ttest$label,
                      x1 = 1, x2 = 2, y = y_br, y_tip = y_br / 2.5, y_text = y_br * 1.6)
y_breaks <- 10^seq(0, 8, 2)
log_labels <- function(b) parse(text = ifelse(b == 1, "1", paste0("10^", log10(b))))

p <- ggplot(plot_data, aes(x = distance_type, y = distance_value, color = distance_type)) +
    geom_boxplot(fill = NA, linewidth = 0.5, width = 0.5, outlier.size = 0.6) +
    geom_segment(data = bracket, aes(x = x1, xend = x2, y = y, yend = y),
                 inherit.aes = FALSE, linewidth = 0.3) +
    geom_segment(data = bracket, aes(x = x1, xend = x1, y = y, yend = y_tip),
                 inherit.aes = FALSE, linewidth = 0.3) +
    geom_segment(data = bracket, aes(x = x2, xend = x2, y = y, yend = y_tip),
                 inherit.aes = FALSE, linewidth = 0.3) +
    geom_text(data = bracket, aes(x = (x1 + x2) / 2, y = y_text, label = label),
              inherit.aes = FALSE, size = 7 / .pt, family = "Arial", fontface = "bold") +
    facet_wrap(~mechanism) +
    scale_y_log10(breaks = y_breaks, labels = log_labels,
                  expand = expansion(mult = c(0.04, 0.04))) +
    scale_x_discrete(labels = c(E = expression(italic(E)), N = expression(italic(N)))) +
    scale_color_manual(values = c(E = "#F8766D", N = "#00BFC4"),
                       labels = c(E = expression(italic(E) * ": effective distance"),
                                  N = expression(italic(N) * ": natural distance"))) +
    labs(title = "Natural Distance vs Effective Distance", y = "Distance (log10)",
         x = "Distance type", color = NULL) +
    theme_bw(base_size = 9, base_family = "Arial") +
    theme(plot.title = element_text(hjust = 0.5, size = 9),
          axis.text = element_text(color = "black"),
          axis.ticks = element_line(color = "black", linewidth = 0.4),
          panel.border = element_rect(color = "black", linewidth = 0.5),
          panel.grid = element_blank(),
          strip.text = element_text(size = 8, face = "bold", color = "black",
                                    margin = margin(2, 2, 2, 2)),
          strip.background = element_rect(fill = "#b5cae3", color = "black", linewidth = 0.5),
          legend.position = "bottom",
          legend.text = element_text(size = 7),
          legend.key.size = unit(8, "pt"),
          legend.margin = margin(0, 0, 0, 0))

ggsave(out_pdf, plot = p, width = 2.9, height = 3.4, units = "in", device = cairo_pdf)
