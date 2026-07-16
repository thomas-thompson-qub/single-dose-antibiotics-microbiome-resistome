# Close all devices
while(dev.cur() > 1) {
  dev.off()
}

# Load the required packages
library(pheatmap)
library(RColorBrewer)
library(readr)
library(ggplot2)

# Import data
df = read.csv(file="Documents/Stephen Kelly/Oral antibiotics/oral_antibiotics_data_R/7.Heatmap_class_relative.csv", row.names=1, check.names=F, stringsAsFactors=F)

# Check what you imported
head(df)
dim(df)

# Take a log of values accounting for zeroes
df <- log2(df + 0.01)

# Select a color palette
myColors <- brewer.pal(n = 11, name = "RdBu")
myColors <- colorRampPalette(myColors)(50)
myColors <- rev(myColors)

# Create a vector of treatment information
treatment <- c(rep("Untreated", 3), rep("Amoxicillin", 3), rep("Levofloxacin", 3), rep("Vancomycin", 3))
names(treatment) <- c(paste("S", 21:32, sep = ""))

# Define colors for the treatments
annotation_colors <- c("Untreated" = "grey", 
                "Amoxicillin" = "#F8766D", 
                "Levofloxacin" = "#00BF7D", 
                "Vancomycin" = "#00B0F6")

# Create a data frame for annotations
annotation <- data.frame(Treatment = treatment)


# Create the heatmap
heatmap_plot <- pheatmap(df,
                         color = myColors, 
                         cluster_cols = FALSE, 
                         cluster_rows = TRUE, 
                         show_rownames = TRUE, 
                         show_colnames = TRUE,
                         annotation_col = annotation,  # Add the treatment annotation
                         annotation_colors = list(Treatment = annotation_colors),  # Define colors for the treatments
                         fontsize = 14,  # Adjust the font size
                         fontsize_row = 14,  # Adjust the row name font size
                         fontsize_col = 14)  # Adjust the column name font size
heatmap_plot
ggsave("Documents/R/SK/IV_antibiotics/Figure_7.png", plot = heatmap_plot$gtable, width = 10, height = 6, dpi = 300)

