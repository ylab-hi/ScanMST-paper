
library("ggplot2")
library("dplyr")
library("ggcharts")

data <- read.delim("./data/combined_path_length.txt", header=TRUE, sep="\t");

# Create a histogram of path length, y-axis as count instead of density
pdf("path_length_distribution.pdf", width = 6, height = 6);
#pdf("path_length_distribution.pdf", width = 6, height = 6);

# use log scale for y-axis
# calculate the total number of count of element in each path length

ggplot(data, aes(x = path_length)) +
    geom_histogram(aes(y = ..count..), binwidth = 0.5, fill = "#41ab5d", color = "white", center = 0) +
    #geom_density(color = "#7995C4", size = 1) +
    labs(x = "Path Length", y = "Count", title="The distribution of path length") + 
    scale_y_log10() +
    scale_x_continuous(breaks = seq(0, max(data$path_length), by = 1)) + # Force integer axis breaks
    theme_bw() +
    theme(panel.grid.major = element_blank(), 
          panel.grid.minor = element_blank(), 
          axis.title.y =  element_text(size=16), 
          axis.title.x = element_text(size=16),
          axis.text.x = element_text(angle = 0, face = "bold", size = 14), 
          axis.text.y = element_text(face = "bold",size = 14),
          legend.text = element_text(size = 13),
          legend.title = element_text(size = 13),
          plot.title = element_text(size = 20, hjust = 0.5))
dev.off()

