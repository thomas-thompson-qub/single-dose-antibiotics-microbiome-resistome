# =========================
# Figure 4 – Overall ARGs per million (normalised)
# =========================

# 0) Packages
library(tidyverse)
library(readxl)
library(janitor)
library(stringr)

# 1) Paths
infile  <- "Documents/Stephen Kelly/Oral antibiotics/AMR_2/overall_args.xlsx"
outplot <- "Documents/Stephen Kelly/Oral antibiotics/AMR_2/Figure_4_overall_ARGs_per_million.png"
outcsv  <- "Documents/Stephen Kelly/Oral antibiotics/AMR_2/Figure_4_summary_stats.csv"

# 2) Colours (match your scheme)
my_colours <- c(Untreated="grey", Amoxicillin="#F8766D",
                Levofloxacin="#00BF7D", Vancomycin="#00B0F6")

# 3) Load + clean
overall <- read_excel(infile) |> 
  clean_names()

# Expect columns: sample, ar_gs (raw ARG count), sequences (reads), args_per_million.
# If args_per_million has a different header, rename here:
if (!"args_per_million" %in% names(overall)) {
  cand <- names(overall)[str_detect(names(overall), "(per.?million|cpm|norm)", negate = FALSE)]
  stopifnot(length(cand) > 0)
  names(overall)[names(overall) == cand[1]] <- "args_per_million"
}

# Coerce sample to character, then map treatment by sample number
overall <- overall |>
  mutate(
    sample     = as.character(sample),
    sample_num = readr::parse_number(sample),
    treatment  = case_when(
      sample_num %in% 21:23 ~ "Untreated",
      sample_num %in% 24:26 ~ "Amoxicillin",
      sample_num %in% 27:29 ~ "Levofloxacin",
      sample_num %in% 30:32 ~ "Vancomycin",
      TRUE ~ NA_character_
    ),
    # set factor orders for nice plotting
    sample    = factor(sample, levels = paste0("S", 21:32)),
    treatment = factor(treatment, levels = c("Untreated","Amoxicillin","Levofloxacin","Vancomycin"))
  )

# Sanity check
stopifnot(!any(is.na(overall$treatment)))

# 4) Summary stats (mean ± SD per group)
summary_df <- overall |>
  group_by(treatment) |>
  summarise(
    mean_cpm = mean(args_per_million, na.rm = TRUE),
    sd_cpm   = sd(args_per_million,   na.rm = TRUE),
    n        = dplyr::n(),
    .groups  = "drop"
  )

# Save numeric summary (useful for Methods/Supplement)
readr::write_csv(summary_df, outcsv)

# 5) Plot (mean bar + per-sample points; SD whiskers optional)
p4 <- ggplot(summary_df, aes(treatment, mean_cpm, fill = treatment)) +
  geom_col(width = 0.7, colour = "black", size = 0.25) +
  # comment this next geom_errorbar out if you don't want SD whiskers
  geom_errorbar(aes(ymin = mean_cpm - sd_cpm, ymax = mean_cpm + sd_cpm),
                width = 0.2, linewidth = 0.4) +
  geom_jitter(data = overall,
              aes(treatment, args_per_million),
              width = 0.08, height = 0,
              size = 2.2, shape = 21, stroke = 0.25,
              colour = "black", fill = "white") +
  scale_fill_manual(values = my_colours, guide = "none") +
  labs(
    title = "Overall ARG abundance (normalised)",
    y     = "ARGs per million reads (mapped to contigs)",
    x     = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x  = element_text(angle = 90, vjust = 0.5, hjust = 1, face = "bold"),
    axis.title.y = element_text(face = "bold")
  )

print(p4)
ggsave(outplot, p4, width = 8, height = 5, dpi = 300)

# ---- end ----
