# ===============================
# Figure 5 — ARG class composition
# ===============================

# Packages
suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(janitor)
  library(stringr)
  library(RColorBrewer)
  library(scales)
  library(grid)          # for unit()
})

# Paths
infile        <- "Documents/Stephen Kelly/Oral antibiotics/AMR_2/amr_genesummary_by_drugclass.xlsx"
out_dir       <- "Documents/Stephen Kelly/Oral antibiotics/AMR_2"
outplot_comp  <- file.path(out_dir, "Figure_5_ARG_class_composition_100pct.png")
outplot_abs   <- file.path(out_dir, "Figure_5b_ARG_class_counts_abs.png")
outcsv_long   <- file.path(out_dir, "Figure_5_long_counts.csv")
outcsv_comp   <- file.path(out_dir, "Figure_5_composition_table.csv")

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# -------- Helpers --------
map_treatment <- function(sample_chr){
  # Map S21–S32 (or strings containing those) to treatments (3 per group)
  num <- readr::parse_number(sample_chr)
  dplyr::case_when(
    num %in% 21:23 ~ "Untreated",
    num %in% 24:26 ~ "Amoxicillin",
    num %in% 27:29 ~ "Levofloxacin",
    num %in% 30:32 ~ "Vancomycin",
    TRUE ~ NA_character_
  )
}

# Palette for ARG classes (expands to however many classes exist)
make_class_palette <- function(n){
  colorRampPalette(brewer.pal(11, "Spectral"))(max(11, n))
}

# -------- Load + normalise layout --------
raw <- read_excel(infile)
df  <- raw |> clean_names()

# Detect layout:
# A) wide matrix: first column = class, remaining columns = samples (S21..)
# B) tidy wide-by-class: has 'sample' column, classes are other columns
# C) already long: columns like sample/arg_class/count

has_sample_col <- "sample" %in% names(df)
looks_matrix   <- any(grepl("^s?\\d+", names(df), ignore.case = TRUE))

# Case C: already long?
is_already_long <- has_sample_col && any(grepl("^(drug|class|arg.*class|antibiotic.*class)$",
                                               names(df), ignore.case = TRUE)) &&
  any(grepl("^(count|value|abundance)$",
            names(df), ignore.case = TRUE))

if (is_already_long) {
  # Standardise column names
  nm <- names(df)
  class_col <- nm[grepl("^(drug|class|arg.*class|antibiotic.*class)$", nm, ignore.case = TRUE)][1]
  count_col <- nm[grepl("^(count|value|abundance)$", nm, ignore.case = TRUE)][1]
  df_long <- df |>
    rename(
      arg_class = !! rlang::sym(class_col),
      count     = !! rlang::sym(count_col)
    ) |>
    mutate(sample = as.character(sample))
} else if (!has_sample_col && looks_matrix) {
  # Case A: matrix (class in first/label column; sample names across columns)
  poss_class <- names(df)[1]
  poss_match <- names(df)[grepl("^(drug|class|arg.*class|antibiotic.*class)$",
                                names(df), ignore.case = TRUE)]
  if (length(poss_match) > 0) poss_class <- poss_match[1]
  
  df_long <- df |>
    rename(arg_class = !! rlang::sym(poss_class)) |>
    pivot_longer(cols = -arg_class, names_to = "sample", values_to = "count") |>
    mutate(sample = as.character(sample))
} else if (has_sample_col) {
  # Case B: wide-by-class, one row per sample
  id_cols   <- c("sample","treatment")
  class_cols <- setdiff(names(df), id_cols)
  df_long <- df |>
    mutate(sample = as.character(sample)) |>
    pivot_longer(all_of(class_cols), names_to = "arg_class", values_to = "count")
} else {
  stop("Could not recognise the file layout. Please show me names(df) and head(df).")
}

# Coerce counts, add treatment and ordering helpers
df_long <- df_long |>
  mutate(
    count      = suppressWarnings(as.numeric(count)),
    count      = replace_na(count, 0),
    sample_raw = sample,
    sample_num = readr::parse_number(sample_raw),
    treatment  = map_treatment(sample_raw)
  )

# Guard: require treatment mapping success
stopifnot(!any(is.na(df_long$treatment)))

# Order samples within treatment by numeric ID while preserving original labels
sample_levels <- df_long |>
  distinct(treatment, sample_raw, sample_num) |>
  arrange(treatment, sample_num) |>
  pull(sample_raw)

df_long <- df_long |>
  mutate(
    sample    = factor(sample_raw, levels = sample_levels),
    treatment = factor(treatment, levels = c("Untreated","Amoxicillin","Levofloxacin","Vancomycin"))
  ) |>
  select(sample, treatment, arg_class, count)

# Save the tidy long counts table (supplement-friendly)
readr::write_csv(df_long, outcsv_long)

# -------- Composition (100% stacked) --------
comp_tbl <- df_long |>
  group_by(sample, treatment) |>
  mutate(total_count = sum(count, na.rm = TRUE),
         prop = if_else(total_count > 0, count / total_count, 0)) |>
  ungroup()

# Order ARG classes in legend by global abundance
arg_order <- comp_tbl |>
  group_by(arg_class) |>
  summarise(tot = sum(prop), .groups = "drop") |>
  arrange(desc(tot)) |>
  pull(arg_class)

comp_tbl <- comp_tbl |>
  mutate(arg_class = factor(arg_class, levels = arg_order))

# Palette
class_palette <- make_class_palette(nlevels(comp_tbl$arg_class))

# Plot — composition (100% stacked)
p_comp <- ggplot(comp_tbl, aes(x = sample, y = prop, fill = arg_class)) +
  geom_col(position = "fill", width = 0.85, colour = "black", size = 0.15) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  scale_fill_manual(values = class_palette, name = "ARG class", drop = FALSE) +
  facet_grid(. ~ treatment, scales = "free_x", space = "free_x") +
  labs(title = "ARG class composition by sample (100% stacked)",
       x = "Sample", y = "Class composition (%)") +
  theme_classic(base_size = 12) +
  theme(axis.text.x  = element_text(angle = 90, vjust = 0.5, hjust = 1, face = "bold"),
        strip.background = element_rect(fill = "white", colour = NA),
        strip.text = element_text(face = "bold"),
        panel.spacing.x = unit(8, "pt"))
print(p_comp)
ggsave(outplot_comp, p_comp, width = 11, height = 5.5, dpi = 300)

# Save composition table (per cell proportions)
readr::write_csv(comp_tbl, outcsv_comp)

# -------- Optional absolute stacked counts --------
p_abs <- ggplot(df_long, aes(x = sample, y = count, fill = arg_class)) +
  geom_col(width = 0.85, colour = "black", size = 0.15) +
  scale_fill_manual(values = class_palette, name = "ARG class", drop = FALSE) +
  facet_grid(. ~ treatment, scales = "free_x", space = "free_x") +
  labs(title = "ARG class counts by sample (absolute)",
       x = "Sample",
       y = "ARG count (multi-class genes counted in each relevant class)") +
  theme_classic(base_size = 12) +
  theme(axis.text.x  = element_text(angle = 90, vjust = 0.5, hjust = 1, face = "bold"),
        strip.background = element_rect(fill = "white", colour = NA),
        strip.text = element_text(face = "bold"))
# Save if you want the absolute counts view too:
# ggsave(outplot_abs, p_abs, width = 11, height = 5.5, dpi = 300)

# ===============================
# end
# ===============================
