# ---------- ARG β-diversity stats for Figure 6 ----------
library(vegan)

# Ensure label order + trim whitespace
samples_df$Type <- factor(trimws(samples_df$Type),
                          levels = c("Untreated","Amoxicillin","Levofloxacin","Vancomycin"))
SAMPLES <- sample_data(samples_df)
data_phylo <- phyloseq(ABU, SAMPLES)
mpra <- transform_sample_counts(data_phylo, function(x) x/sum(x))
meta <- data.frame(sample_data(mpra))

# Distances
DistBC <- phyloseq::distance(mpra, method="bray")
DistJ  <- phyloseq::distance(mpra, method="jaccard", binary=TRUE)  # presence/absence

# Overall PERMANOVA
set.seed(1)
adon_bc <- adonis2(DistBC ~ Type, data=meta, permutations=9999, by="margin")
adon_j  <- adonis2(DistJ  ~ Type, data=meta, permutations=9999, by="margin")
tab_bc  <- as.data.frame(adon_bc); tab_j <- as.data.frame(adon_j)

bc_F  <- round(tab_bc["Type","F"], 2)
bc_R2 <- round(tab_bc["Type","R2"], 3)
bc_p  <- signif(tab_bc["Type","Pr(>F)"], 3)
j_F   <- round(tab_j ["Type","F"],  2)
j_R2  <- round(tab_j ["Type","R2"], 3)
j_p   <- signif(tab_j ["Type","Pr(>F)"],  3)

cat("\nARG PERMANOVA — Bray–Curtis:",
    "pseudo-F =", bc_F, ", R2 =", bc_R2, ", p =", bc_p, "\n")
cat("ARG PERMANOVA — Jaccard:",
    "pseudo-F =", j_F, ", R2 =", j_R2, ", p =", j_p, "\n")

# Pairwise PERMANOVA (pure vegan; BH)
pairwise_permanova <- function(dist_obj, group, permutations=9999, p.adjust.m="BH"){
  g <- factor(group); cmb <- combn(levels(g), 2, simplify=FALSE)
  out <- lapply(cmb, function(xx){
    idx <- g %in% xx; d2 <- as.dist(as.matrix(dist_obj)[idx, idx, drop=FALSE])
    ad <- adonis2(d2 ~ droplevels(g[idx]), permutations=permutations, by="margin")
    data.frame(contrast=paste(xx, collapse=" vs "),
               F.Model=unname(ad$F[1]),
               R2=unname(ad$R2[1]),
               p.value=unname(ad$`Pr(>F)`[1]))
  })
  df <- do.call(rbind, out); df$p.adjusted <- p.adjust(df$p.value, method=p.adjust.m); df
}
pw_bc <- pairwise_permanova(DistBC, meta$Type)
pw_j  <- pairwise_permanova(DistJ,  meta$Type)

get_pw <- function(df, a, b){
  pat1 <- paste0("^",a," vs ",b,"$"); pat2 <- paste0("^",b," vs ",a,"$")
  signif(df$p.adjusted[grepl(pat1, df$contrast) | grepl(pat2, df$contrast)][1], 3)
}
AMX_U_BC <- get_pw(pw_bc,"Amoxicillin","Untreated"); LFX_U_BC <- get_pw(pw_bc,"Levofloxacin","Untreated"); VAN_U_BC <- get_pw(pw_bc,"Vancomycin","Untreated")
AMX_U_J  <- get_pw(pw_j, "Amoxicillin","Untreated"); LFX_U_J  <- get_pw(pw_j, "Levofloxacin","Untreated"); VAN_U_J  <- get_pw(pw_j, "Vancomycin","Untreated")

cat("\nARG pairwise vs Untreated — Bray–Curtis (BH): AMX",AMX_U_BC,", LFX",LFX_U_BC,", VAN",VAN_U_BC,"\n")
cat(  "ARG pairwise vs Untreated — Jaccard (BH):     AMX",AMX_U_J, ", LFX",LFX_U_J, ", VAN",VAN_U_J, "\n")

# Dispersion
bd_bc <- betadisper(DistBC, meta$Type); bd_j <- betadisper(DistJ, meta$Type)
pt_bc <- permutest(bd_bc, permutations=9999); pt_j <- permutest(bd_j, permutations=9999)
bd_p_BC <- signif(pt_bc$tab[1,"Pr(>F)"],3); bd_p_J <- signif(pt_j$tab[1,"Pr(>F)"],3)
cat("\nARG betadisper p-values — Bray–Curtis:", bd_p_BC, "| Jaccard:", bd_p_J, "\n")

# Save outputs
out_dir <- "~/Documents/Stephen Kelly/Oral antibiotics/oral_antibiotics_data_R/results_fig6"
dir.create(out_dir, showWarnings=FALSE, recursive=TRUE)
readr::write_csv(tibble::rownames_to_column(tab_bc,"Term"), file.path(out_dir,"PERMANOVA_overall_BrayCurtis_ARG.csv"))
readr::write_csv(tibble::rownames_to_column(tab_j,"Term"),  file.path(out_dir,"PERMANOVA_overall_Jaccard_ARG.csv"))
readr::write_csv(pw_bc, file.path(out_dir,"PERMANOVA_pairwise_BrayCurtis_ARG.csv"))
readr::write_csv(pw_j,  file.path(out_dir,"PERMANOVA_pairwise_Jaccard_ARG.csv"))
capture.output({print(anova(bd_bc)); print(pt_bc)}, file=file.path(out_dir,"Dispersion_BrayCurtis_ARG.txt"))
capture.output({print(anova(bd_j)); print(pt_j)},  file=file.path(out_dir,"Dispersion_Jaccard_ARG.txt"))
