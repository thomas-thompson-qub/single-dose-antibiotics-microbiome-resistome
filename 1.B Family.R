# =========================
# Family plot (Top-N per group, union across groups) — styled like your Phylum plot
# =========================
# Input format expected (1.B_family.xlsx):
# - Column 1 = Family names
# - Row 1    = treatment group labels for each sample column
# - Remaining rows = abundances (0–1, 0–100, or strings like "12%")

# ---- Packages ----
library(tidyverse)
library(readxl)
library(readr)
library(RColorBrewer)

# ---- User params ----
path_xlsx <- "~/Documents/Stephen Kelly/Oral antibiotics/oral_antibiotics_data_R/1.B_family.xlsx"
out_prefix <- "Figure_Family_TopN_UnionByGroup"
top_n <- 15     # keep top N families *within each Group*; take the union across groups

# ---- Read sheet ----
raw_tab <- read_excel(path_xlsx, sheet = 1)

# Sample columns are everything except the first (Family names live there)
sample_cols <- names(raw_tab)[-1]

# Row 1 holds the treatment group labels for each sample column
sample_meta <- tibble(
  Sample = sample_cols,
  Group  = unlist(raw_tab[1, -1]) |> as.character()
)

# ---- Wide -> long ----
df_long <- raw_tab[-1, ] |>
  rename(Family = 1) |>
  pivot_longer(
    cols = all_of(sample_cols),
    names_to = "Sample",
    values_to = "Abundance"
  ) |>
  mutate(
    # robust numeric parse (handles "12%" or 12 or 0.12)
    Abundance = readr::parse_number(as.character(Abundance)),
    Sample    = factor(Sample, levels = sample_cols),
    Family    = as.character(Family)
  ) |>
  left_join(sample_meta, by = "Sample")

# Put everything in percentage units [0, 100]
if (max(df_long$Abundance, na.rm = TRUE) <= 1.2) {
  df_long <- df_long |> mutate(Abundance = Abundance * 100)
}

# ---- Add residual so each sample sums to 100% (kept inside "Other") ----
residual <- df_long |>
  group_by(Sample, Group) |>
  summarise(Abundance = pmax(100 - sum(Abundance, na.rm = TRUE), 0), .groups = "drop") |>
  mutate(Family = "Other")

df_long <- bind_rows(df_long, residual)

# ---- Top-N per Group, then take the UNION across groups (Option A) ----
rank_by_group <- df_long |>
  filter(Family != "Other") |>
  group_by(Group, Family) |>
  summarise(mean_abund = mean(Abundance, na.rm = TRUE), .groups = "drop") |>
  group_by(Group) |>
  slice_max(order_by = mean_abund, n = top_n, with_ties = FALSE)

keep <- unique(rank_by_group$Family)

df_plot <- df_long |>
  mutate(Family = if_else(Family %in% keep, Family, "Other")) |>
  group_by(Sample, Group, Family) |>
  summarise(Abundance = sum(Abundance, na.rm = TRUE), .groups = "drop") |>
  # legend/stack order: kept families ranked by overall mean, then Other last
  mutate(Sample = factor(Sample, levels = sample_cols))

levs <- df_plot |>
  filter(Family != "Other") |>
  group_by(Family) |>
  summarise(mean_abund = mean(Abundance, na.rm = TRUE), .groups = "drop") |>
  arrange(desc(mean_abund)) |>
  pull(Family)

df_plot <- df_plot |>
  mutate(Family = factor(Family, levels = c(levs, "Other")))

# ---- Palette to match your Phylum plot (Spectral), last color assigned to "Other" ----
n_fam <- nlevels(df_plot$Family)
spectral_pal <- colorRampPalette(brewer.pal(11, "Spectral"))(n_fam)
names(spectral_pal) <- levels(df_plot$Family)

# ---- Plot (same aesthetics/vibe as your Phylum figure) ----
p <- ggplot(df_plot, aes(x = Sample, y = Abundance, fill = Family)) +
  geom_col(colour = "black") +
  scale_fill_manual(values = spectral_pal, drop = FALSE) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 100), expand = c(0, 0)) +
  facet_grid(~ Group, scales = "free_x", space = "free_x") +
  labs(x = "Sample Number", y = "Relative Abundance (%)", fill = "Family") +
  theme_classic() +
  theme(
    axis.text.x  = element_text(angle = 90, size = 14, colour = "black",
                                vjust = 0.5, hjust = 1, face = "bold"),
    axis.title.y = element_text(size = 16, face = "bold"),
    axis.title.x = element_text(colour = "black", size = 16, face = "bold"),
    axis.text.y  = element_text(colour = "black", size = 12, face = "bold"),
    legend.title = element_text(size = 16, face = "bold"),
    legend.text  = element_text(size = 12, face = "bold", colour = "black")
  )

print(p)

# ---- Save (same sizing as your Phylum figure) ----
ggsave(paste0(out_prefix, ".png"), plot = p, width = 10, height = 6, dpi = 300, bg = "white")
ggsave(paste0(out_prefix, ".svg"), plot = p, width = 10, height = 6, bg = "white")
