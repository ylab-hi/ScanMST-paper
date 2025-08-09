library("webr")
library("ggplot2")
library("dplyr")

data <- read.delim("../data/combined_adjacentTGs.txt", header=TRUE, sep="\t");

# Specify the desired order for tg_pair_category
desired_tg_order <- c("Gene-Neo", "Intra-Gene", "Inter-Gene", "Neo-Neo") # Replace with your actual categories and desired order

# Convert tg_pair_category to a factor with the specified levels
data$tg_pair_category <- factor(data$tg_pair_category, levels = desired_tg_order)


df <- data %>% group_by(tg_pair_category) %>% summarise(count = n())


pdf("adjacent_segments_distribution.pdf", width = 6, height = 6);
PieDonut(df,aes(tg_pair_category,count=count),title="Distribution of adjacent segments", 
         r0=0.6, r1=0.9, start=4*pi/2-0.3, labelposition=5, labelpositionThreshold=0.5, donutLabelSize=4, pieLabelSize = 5, explodeDonut=TRUE)

dev.off()

