library("phyloseq")
library("ggplot2")
library("readxl")
library("dplyr")
library("tibble")
library("readr")
library("vegan")   # NEW: stats

# Define the color palette
my_colours <- c("Untreated" = "grey",
                "Amoxicillin" = "#F8766D",
                "Levofloxacin" = "#00BF7D",
                "Vancomycin" = "#00B0F6")

# ----- Load data -----
abundance <- read_excel("~/Documents/Stephen Kelly/Oral antibiotics/oral_antibiotics_data_R/3.family_beta.xlsx", sheet = "abundance")
samples_df <- read_excel("~/Documents/Stephen Kelly/Oral antibiotics/oral_antibiotics_data_R/3.family_beta.xlsx", sheet = "sample")

# Ensure desired order for plotting/stats
samples_df$Type <- factor(samples_df$Type,
                          levels = c("Untreated","Amoxicillin","Levofloxacin","Vancomycin"))

abundance_mat <- abundance %>% tibble::column_to_rownames("Family") %>% as.matrix()
samples_df    <- samples_df %>% tibble::column_to_rownames("sample")

ABU     <- otu_table(abundance_mat, taxa_are_rows = TRUE)
SAMPLES <- sample_data(samples_df)

data_phylo <- phyloseq(ABU, SAMPLES)
data_phylo

# Relative abundance
mpra <- transform_sample_counts(data_phylo, function(x) x / sum(x))

# ----- Distances + PCoA plots -----
# Bray-Curtis
DistBC <- distance(mpra, method = "bray")
ordBC  <- ordinate(mpra, method = "PCoA", distance = DistBC)

BC_plot  <- plot_scree(ordBC, "Scree Plot: Bray-Curtis PCoA")
BC_plot

BC_plot2 <- plot_ordination(mpra, ordBC, color = "Type") +
  ggtitle("PCoA: Bray-Curtis") + theme_minimal() +
  geom_point(size = 4)

BC_plot2

BC_plot3 <- BC_plot2 +
  scale_color_manual(values = my_colours) +
  stat_ellipse(aes(group = Type)) +
  theme(plot.background = element_rect(fill = "white"),
        panel.background = element_rect(fill = "white"))
BC_plot3

ggsave("~/Documents/Stephen Kelly/Oral antibiotics/oral_antibiotics_data_R/Figure_3_1_new.png", width = 10, height = 6, dpi = 300)

# Jaccard (presence/absence)
DistJaccard <- distance(mpra, method = "jaccard", binary = TRUE)  # <-- IMPORTANT
ordJaccard  <- ordinate(mpra, method = "PCoA", distance = DistJaccard)

JD_plot1 <- plot_scree(ordJaccard, "Scree Plot: Jaccard PCoA")
JD_plot1

JD_plot2 <- plot_ordination(mpra, ordJaccard, color = "Type") +
  ggtitle("PCoA: Jaccard (presence/absence)") + theme_minimal() +
  geom_point(size = 4)
JD_plot2

JD_plot3 <- JD_plot2 +
  scale_color_manual(values = my_colours) +
  stat_ellipse(aes(group = Type)) +
  theme(plot.background = element_rect(fill = "white"),
        panel.background = element_rect(fill = "white"))
JD_plot3

ggsave("~/Documents/Stephen Kelly/Oral antibiotics/oral_antibiotics_data_R/Figure_3_2_new.png", width = 10, height = 6, dpi = 300)

# =========================
# NEW: Statistics for the Discussion
# =========================
set.seed(1)
out_dir <- "Documents/R/SK/IV_antibiotics/results_fig3"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
meta <- data.frame(sample_data(mpra))

# --- Overall PERMANOVA (adonis2) ---
adon_bc <- adonis2(DistBC ~ Type, data = meta, permutations = 9999, by = "margin")
adon_j  <- adonis2(DistJaccard ~ Type, data = meta, permutations = 9999, by = "margin")
tab_bc  <- as.data.frame(adon_bc)
tab_j   <- as.data.frame(adon_j)

# Save full tables
write_csv(tibble::rownames_to_column(tab_bc, "Term"), file.path(out_dir, "PERMANOVA_overall_BrayCurtis.csv"))
write_csv(tibble::rownames_to_column(tab_j,  "Term"), file.path(out_dir, "PERMANOVA_overall_Jaccard.csv"))

# Paste-ready lines
bc_F  <- round(tab_bc["Type","F"], 2)
bc_R2 <- round(tab_bc["Type","R2"], 3)
bc_p  <- signif(tab_bc["Type","Pr(>F)"], 3)

j_F   <- round(tab_j["Type","F"],  2)
j_R2  <- round(tab_j["Type","R2"], 3)
j_p   <- signif(tab_j["Type","Pr(>F)"],  3)

cat("\nPERMANOVA — Bray–Curtis:",
    "pseudo-F =", bc_F, ", R2 =", bc_R2, ", p =", bc_p, "\n")
cat("PERMANOVA — Jaccard:",
    "pseudo-F =", j_F, ", R2 =", j_R2, ", p =", j_p, "\n")

# --- Pairwise PERMANOVA (pure vegan helper; BH-adjusted) ---
pairwise_permanova <- function(dist_obj, group, permutations = 9999, p.adjust.m = "BH"){
  g <- factor(group)
  levs <- levels(g)
  cmb  <- combn(levs, 2, simplify = FALSE)
  out  <- lapply(cmb, function(xx){
    idx <- g %in% xx
    g2  <- droplevels(g[idx])
    M   <- as.matrix(dist_obj)[idx, idx, drop = FALSE]
    d2  <- as.dist(M)
    ad  <- vegan::adonis2(d2 ~ g2, permutations = permutations, by = "margin")
    data.frame(
      contrast  = paste(xx, collapse = " vs "),
      F.Model   = unname(ad$F[1]),
      R2        = unname(ad$R2[1]),
      p.value   = unname(ad$`Pr(>F)`[1]),
      stringsAsFactors = FALSE, check.names = FALSE
    )
  })
  df <- do.call(rbind, out)
  df$p.adjusted <- p.adjust(df$p.value, method = p.adjust.m)
  df[order(df$p.adjusted, df$p.value), ]
}

pw_bc <- pairwise_permanova(DistBC,      meta$Type, permutations = 9999)
pw_j  <- pairwise_permanova(DistJaccard, meta$Type, permutations = 9999)

write_csv(pw_bc, file.path(out_dir, "PERMANOVA_pairwise_BrayCurtis.csv"))
write_csv(pw_j,  file.path(out_dir, "PERMANOVA_pairwise_Jaccard.csv"))

# Convenience getters (BH-adjusted p vs Untreated)
get_pw <- function(df, a, b){
  pat1 <- paste0("^", a, " vs ", b, "$"); pat2 <- paste0("^", b, " vs ", a, "$")
  df |>
    dplyr::filter(grepl(pat1, contrast) | grepl(pat2, contrast)) |>
    dplyr::slice(1) |>
    dplyr::pull(p.adjusted) |>
    signif(3)
}
A_vs_U_BC <- get_pw(pw_bc, "Amoxicillin","Untreated")
L_vs_U_BC <- get_pw(pw_bc, "Levofloxacin","Untreated")
V_vs_U_BC <- get_pw(pw_bc, "Vancomycin","Untreated")

A_vs_U_J  <- get_pw(pw_j,  "Amoxicillin","Untreated")
L_vs_U_J  <- get_pw(pw_j,  "Levofloxacin","Untreated")
V_vs_U_J  <- get_pw(pw_j,  "Vancomycin","Untreated")

cat("\nPairwise PERMANOVA (BH) vs Untreated — Bray–Curtis:",
    "AMX p_adj =", A_vs_U_BC, "; LFX p_adj =", L_vs_U_BC, "; VAN p_adj =", V_vs_U_BC, "\n")
cat("Pairwise PERMANOVA (BH) vs Untreated — Jaccard:",
    "AMX p_adj =", A_vs_U_J,  "; LFX p_adj =", L_vs_U_J,  "; VAN p_adj =", V_vs_U_J,  "\n")

# --- Dispersion (betadisper) ---
bd_bc <- betadisper(DistBC,      meta$Type)
bd_j  <- betadisper(DistJaccard, meta$Type)

pt_bc <- permutest(bd_bc, pairwise = TRUE, permutations = 9999)
pt_j  <- permutest(bd_j,  pairwise = TRUE, permutations = 9999)

# Save dispersion outputs
capture.output({
  cat("\n=== betadisper (Bray–Curtis) ===\n"); print(anova(bd_bc)); print(TukeyHSD(bd_bc))
  cat("\nPermutational test:\n"); print(pt_bc)
}, file = file.path(out_dir, "Dispersion_BrayCurtis.txt"))
capture.output({
  cat("\n=== betadisper (Jaccard) ===\n"); print(anova(bd_j)); print(TukeyHSD(bd_j))
  cat("\nPermutational test:\n"); print(pt_j)
}, file = file.path(out_dir, "Dispersion_Jaccard.txt"))

bd_p_BC <- signif(pt_bc$tab[1,"Pr(>F)"], 3)
bd_p_J  <- signif(pt_j$tab[1,"Pr(>F)"],  3)
cat("\nbetadisper p-values — Bray–Curtis:", bd_p_BC, " | Jaccard:", bd_p_J, "\n")

# --- Which antibiotic is closest to Untreated? (mean between-group distance) ---
mean_between_group <- function(dist_obj, groups){
  M <- as.matrix(dist_obj)
  lv <- unique(groups)
  combs <- t(combn(lv, 2))
  out <- apply(combs, 1, function(x){
    g1 <- which(groups == x[1]); g2 <- which(groups == x[2])
    mean(M[g1, g2, drop = FALSE])
  })
  tibble(group1 = combs[,1], group2 = combs[,2], mean_distance = out)
}
mb_bc <- mean_between_group(DistBC,      meta$Type)
mb_j  <- mean_between_group(DistJaccard, meta$Type)

write_csv(mb_bc, file.path(out_dir, "Mean_between_group_distances_BrayCurtis.csv"))
write_csv(mb_j,  file.path(out_dir, "Mean_between_group_distances_Jaccard.csv"))

unt_bc <- mb_bc %>% dplyr::filter(group1=="Untreated" | group2=="Untreated") %>%
  dplyr::mutate(other = ifelse(group1=="Untreated", group2, group1)) %>%
  dplyr::arrange(mean_distance)
unt_j  <- mb_j  %>% dplyr::filter(group1=="Untreated" | group2=="Untreated") %>%
  dplyr::mutate(other = ifelse(group1=="Untreated", group2, group1)) %>%
  dplyr::arrange(mean_distance)

write_csv(unt_bc, file.path(out_dir, "Untreated_distance_rank_BrayCurtis.csv"))
write_csv(unt_j,  file.path(out_dir, "Untreated_distance_rank_Jaccard.csv"))

bc_LFX <- unt_bc %>% dplyr::filter(other=="Levofloxacin") %>% dplyr::pull(mean_distance)
bc_AMX <- unt_bc %>% dplyr::filter(other=="Amoxicillin")  %>% dplyr::pull(mean_distance)
bc_VAN <- unt_bc %>% dplyr::filter(other=="Vancomycin")   %>% dplyr::pull(mean_distance)

j_LFX  <- unt_j  %>% dplyr::filter(other=="Levofloxacin") %>% dplyr::pull(mean_distance)
j_AMX  <- unt_j  %>% dplyr::filter(other=="Amoxicillin")  %>% dplyr::pull(mean_distance)
j_VAN  <- unt_j  %>% dplyr::filter(other=="Vancomycin")   %>% dplyr::pull(mean_distance)

cat("\nMean distance to Untreated — Bray–Curtis:",
    "LFX =", signif(bc_LFX,3), "; AMX =", signif(bc_AMX,3), "; VAN =", signif(bc_VAN,3), "\n")
cat("Mean distance to Untreated — Jaccard:",
    "LFX =", signif(j_LFX,3),  "; AMX =", signif(j_AMX,3),  "; VAN =", signif(j_VAN,3),  "\n")

# ----- Optional: If you want NMDS stress values, add -----
ordNMDS_BC <- ordinate(mpra, method = "NMDS", distance = DistBC, trymax = 200)
ordNMDS_J  <- ordinate(mpra, method = "NMDS", distance = DistJaccard, trymax = 200)
cat("\nNMDS stress — Bray–Curtis:", signif(ordNMDS_BC$stress,3),
     "| Jaccard:", signif(ordNMDS_J$stress,3), "\n")
