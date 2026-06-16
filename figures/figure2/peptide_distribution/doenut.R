library("webr")
library("ggplot2")
library("dplyr")

# Create your data
data <- data.frame(
    category = c("Canonical segment", "Splice-variant segment", "Gene-fusion segment", "Neo-segment", "Segment-segment junction"),
    count = c(96, 84, 10, 59, 3)
)

# Calculate percentages and cumulative positions
data <- data %>%
    mutate(
        percentage = count / sum(count) * 100,
        ymax = cumsum(percentage),
        ymin = c(0, head(ymax, n = -1)),
        labelPosition = (ymax + ymin) / 2,
        label = paste0(category, "\n", count, " (", round(percentage, 0), "%)")
    )


ggplot(data, aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 3.4, fill = category)) +
    geom_rect(color = "white", size = 1) +
    geom_text(x = 3.75, aes(y = labelPosition, label = label), size = 6) +
    scale_fill_manual(values = c("Canonical segment" = "#4292c6", "Splice-variant segment" = "#41ab5d", "Gene-fusion segment"="#fd8d3c","Neo-segment"="#6e778f","Segment-segment junction"="#9467bd")) +
    coord_polar(theta = "y") +
    xlim(c(2, 4)) +
    theme_void() +
    theme(
        plot.title = element_text(size = 16, hjust = 0.5)
    ) +
    labs(title = "Distribution by Category")
