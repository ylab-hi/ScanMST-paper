
library("ggplot2")
library("dplyr")
library("ggcharts")


#################################################################################################
data <- read.delim("./data/combined_TSG_stats.txt", header=TRUE, sep="\t");
# calculate the number of gene_ids for every cell_name
cell_data <- data %>%
    group_by(cell_name) %>%
    summarise(graph_number = n_distinct(gene_id)) %>%
    ungroup()

# make a barplot on graph_number using cell_data, ordered by graph_number descending
cell_data$cell_name <- factor(cell_data$cell_name, levels = cell_data$cell_name[order(-cell_data$graph_number)])
# make a barplot on graph_number using cell_data, showing the graph_number for each cell_name above the bar

pdf("graph_number_distribution.pdf", width = 8, height = 5);
ggplot(cell_data, aes(x = cell_name, y = graph_number)) +
    geom_bar(stat = "identity", fill = "#909cac", color = "white", width = 0.5) +
    geom_text(aes(label = graph_number), vjust = -0.2, size = 5.5) + # Add labels
    labs(x = "Cell Name", y = "Graph Number", title="The distribution of graph number") + 
    theme_bw() +
    theme(panel.grid.major = element_blank(), 
          panel.grid.minor = element_blank(), 
          axis.title.y =  element_text(size=16), 
          axis.title.x = element_text(size=16),
          axis.text.x = element_text(angle = 0, face = "bold", size = 14), 
          axis.text.y = element_text(face = "bold",size = 14),
          legend.text = element_text(size = 13),
          legend.title = element_text(size = 13),
          axis.line.x.top = element_blank(),  # Remove top
          axis.line.y.right = element_blank(), # Remove right
          plot.title = element_text(size = 20, hjust = 0.5))
dev.off();