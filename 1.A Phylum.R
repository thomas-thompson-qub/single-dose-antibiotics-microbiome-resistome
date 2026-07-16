# =========================
# Phylum plot — same look as original, but grouped by treatment
# =========================

# ---- Packages ----
library(tidyverse)
library(readr)
library(RColorBrewer)

# ---- Paths ----
path_csv <- "~/Documents/Stephen Kelly/Oral antibiotics/oral_antibiotics_data_R/1.Phylum.csv"
out_png  <- "Documents/R/SK/Randox/Figure_1_grouped.png"
out_svg  <- "Documents/R/SK/Randox/Figure_1_grouped.svg"

# ---- Read phylum data (expects: Sample, Phylum, Abundance) ----
df <- read_csv(path_csv, show_col_types = FALSE) |>
  mutate(
    Sample    = as.character(Sample),
    Phylum    = as.character(Phylum),
    Abundance = readr::parse_number(as.character(Abundance))
  )

# ---- Define treatment groups inline (edit if yours differ) ----
group_map <- tibble(
  Sample = c("S21","S22","S23",  "S24","S25","S26",  "S27","S28","S29",  "S30","S31","S32"),
  Group  = c(rep("Untreated",3), rep("Amoxicillin",3), rep("Levofloxacin",3), rep("Vancomycin",3))
) |>
  # control facet order left→right here
  mutate(Group = factor(Group, levels = c("Untreated","Amoxicillin","Levofloxacin","Vancomycin")))

# ---- Join groups; sanity check ----
df <- df |> left_join(group_map, by = "Sample")
if (any(is.na(df$Group))) {
  stop("Some samples are missing from group_map: ",
       paste(df |> filter(is.na(Group)) |> distinct(Sample) |> pull(), collapse = ", "))
}

# ---- Convert to % if needed ----
if (max(df$Abundance, na.rm = TRUE) <= 1.2) {
  df <- df |> mutate(Abundance = Abundance * 100)
}

# ---- Keep original “feel”: alphabetical phylum order & Spectral palette ----
# (This matches ggplot's default for character columns in your original script.)
phylum_levels <- sort(unique(df$Phylum))
df <- df |> mutate(Phylum = factor(Phylum, levels = phylum_levels))

# Sample order within each group follows how they are listed in group_map
sample_levels <- group_map$Sample
df <- df |> mutate(Sample = factor(Sample, levels = sample_levels))

# ---- Palette (same Spectral ramp length as # of phyla) ----
pal <- colorRampPalette(brewer.pal(11, "Spectral"))(nlevels(df$Phylum))
names(pal) <- levels(df$Phylum)

# ---- Plot ----
p <- ggplot(df, aes(x = Sample, y = Abundance, fill = Phylum)) +
  geom_col(colour = "black") +
  scale_fill_manual(values = pal, drop = FALSE) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 100), expand = c(0, 0)) +
  facet_grid(~ Group, scales = "free_x", space = "free_x") +
  labs(x = "Sample Number", y = "Relative Abundance (%)", fill = "Phylum") +
  theme_classic() +
  theme(
    axis.text.x  = element_text(angle = 90, size = 14, colour = "black",
                                vjust = 0.5, hjust = 1, face = "bold"),
    axis.title.y = element_text(size = 16, face = "bold"),
    axis.title.x = element_text(colour = "black", size = 16, face = "bold"),
    axis.text.y  = element_text(colour = "black", size = 12, face = "bold"),
    legend.title = element_text(size = 16, face = "bold"),
    legend.text  = element_text(size = 12, face = "bold", colour = "black"),
    strip.background = element_rect(fill = "white", colour = "black"),
    strip.text = element_text(size = 14, face = "bold")
  )

print(p)

# ---- Save ----
ggsave(out_png, plot = p, width = 10, height = 6, dpi = 300, bg = "white")
ggsave(out_svg, plot = p, width = 10, height = 6, bg = "white")
