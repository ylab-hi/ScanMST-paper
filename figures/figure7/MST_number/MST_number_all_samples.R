library("ggplot2")
library("dplyr")

# 1. Read data
all_data <- read.delim("MST_counts.txt", header = TRUE, sep = "\t")

# 2. Split and order each group descending by MST_Count
patient_data <- all_data %>% filter(Type == "Patient") %>% arrange(-MST_Count)
cell_line_data <- all_data %>% filter(Type == "Cell_line") %>% arrange(-MST_Count)

patient_data$Sample <- factor(patient_data$Sample, levels = patient_data$Sample)
cell_line_data$Sample <- factor(cell_line_data$Sample, levels = cell_line_data$Sample)

# 3. Common theme
common_theme <- theme_bw() +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.title.y = element_text(size = 16),
          axis.title.x = element_text(size = 16),
          axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 14),
          axis.text.y = element_text(face = "bold", size = 14),
          legend.text = element_text(size = 13),
          legend.title = element_text(size = 13),
          axis.line.x.top = element_blank(),
          axis.line.y.right = element_blank(),
          plot.title = element_text(size = 20, hjust = 0.5))

# 4. Patient figure
pdf("MST_number_patients.pdf", width = 10, height = 5)
ggplot(patient_data, aes(x = Sample, y = MST_Count)) +
    geom_bar(stat = "identity", fill = "#909cac", color = "white", width = 0.6) +
    geom_text(aes(label = MST_Count), vjust = -0.2, size = 4.5) +
    scale_y_log10(breaks = c(1, 10, 100, 1000),
                  labels = c("1", "10", "100", "1000"),
                  expand = expansion(mult = c(0, 0.15))) +
    labs(x = "Sample", y = "MST Number", title = "MST Number Distribution (Patients)") +
    common_theme
dev.off()

# 5. Cell line figure
pdf("MST_number_cell_lines.pdf", width = 4.5, height = 5)
ggplot(cell_line_data, aes(x = Sample, y = MST_Count)) +
    geom_bar(stat = "identity", fill = "#d4a373", color = "white", width = 0.6) +
    geom_text(aes(label = MST_Count), vjust = -0.2, size = 4.5) +
    scale_y_log10(breaks = c(1, 10, 100, 1000),
                  labels = c("1", "10", "100", "1000"),
                  expand = expansion(mult = c(0, 0.15))) +
    labs(x = "Sample", y = "MST Number", title = "MST Number Distribution") +
    common_theme
dev.off()
