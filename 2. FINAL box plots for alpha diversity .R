# =========================
# Figure 2 — Alpha diversity: Wilcoxon, Permutation t, and Conover (many-to-one vs Untreated)
# Outputs:
#   Figures (Wilcoxon):   Figure_2_A_shannon_wilcox.png,    Figure_2_B_simpson_wilcoxon.png
#   Figures (Perm t):     Figure_2_A_shannon_perm.png,      Figure_2_B_simpson_perm.png
#   Figures (Conover):    Figure_2_A_shannon_conover.png,   Figure_2_B_simpson_conover.png
#   Tables:               Alpha_pairwise_Wilcoxon_vs_Untreated_BH.csv
#                         Alpha_pairwise_PermT_vs_Untreated_BH.csv
#                         Alpha_pairwise_Conover_vs_Untreated_BH.csv
# =========================

# ---- Packages ----
library(phyloseq)
library(tidyverse)
library(readxl)
library(ggpubr)    # stat_pvalue_manual
library(rstatix)   # wilcox_effsize
library(coin)      # kruskal_test (perm), wilcox_test (exact)
library(PMCMRplus) # Conover many-one post-hoc

set.seed(1)

# ---- Paths ----
file_path <- "~/Documents/Stephen Kelly/Oral antibiotics/oral_antibiotics_data_R/2.family.xlsx"
out_dir   <- "~/Documents/Stephen Kelly/Oral antibiotics/oral_antibiotics_data_R"

out_wilcox_a <- file.path(out_dir, "Figure_2_A_shannon_wilcox.png")
out_wilcox_b <- file.path(out_dir, "Figure_2_B_simpson_wilcoxon.png")
out_perm_a   <- file.path(out_dir, "Figure_2_A_shannon_perm.png")
out_perm_b   <- file.path(out_dir, "Figure_2_B_simpson_perm.png")
out_cono_a   <- file.path(out_dir, "Figure_2_A_shannon_conover.png")
out_cono_b   <- file.path(out_dir, "Figure_2_B_simpson_conover.png")

# ---- Load phyloseq ----
otu_mat     <- read_excel(file_path, sheet = "abundance") %>% column_to_rownames("otu") %>% as.matrix()
tax_mat     <- read_excel(file_path, sheet = "taxa")      %>% column_to_rownames("otu") %>% as.matrix()
samples_df  <- read_excel(file_path, sheet = "sample")    %>% column_to_rownames("sample")

ps <- phyloseq(otu_table(otu_mat, taxa_are_rows = TRUE),
               tax_table(tax_mat),
               sample_data(samples_df))

sample_data(ps)$Type <- factor(sample_data(ps)$Type,
                               levels = c("Untreated","Amoxicillin","Levofloxacin","Vancomycin"))

# ---- Tidy alpha table ----
meta_df  <- sample_data(ps) %>% data.frame() %>% rownames_to_column("Sample")
alpha_tbl <- estimate_richness(ps, measures = c("Shannon","Simpson")) %>%
  rownames_to_column("Sample") %>%
  left_join(meta_df, by = "Sample") %>%
  mutate(Type = factor(Type, levels = levels(sample_data(ps)$Type))) %>%
  pivot_longer(c(Shannon, Simpson), names_to = "Metric", values_to = "Value") %>%
  filter(!is.na(Value), !is.na(Type))
alpha_tbl$Type <- droplevels(alpha_tbl$Type)

# ---- Omnibus KW (permutation; robust caption) ----
kw_exact <- alpha_tbl %>%
  group_by(Metric) %>%
  summarise(
    p_kw = as.numeric(coin::pvalue(
      coin::kruskal_test(Value ~ as.factor(Type),
                         data = cur_data(),
                         distribution = coin::approximate(nresample = 99999))
    )),
    .groups = "drop"
  ) %>%
  mutate(p_fmt = paste0("K–W (perm) p=", formatC(p_kw, digits = 3, format = "f")))
subtitle_for <- function(metric) kw_exact %>% filter(Metric==metric) %>% pull(p_fmt)

# ---- Pairwise vs Untreated (exact Wilcoxon, BH) ----
pairwise_vs_control_wilcox <- function(df_metric){
  ctrl  <- "Untreated"
  comps <- c("Amoxicillin","Levofloxacin","Vancomycin")
  bind_rows(lapply(comps, function(g){
    sub <- df_metric %>% filter(Type %in% c(ctrl, g)) %>% mutate(Type = droplevels(Type))
    p_raw <- tryCatch(
      as.numeric(pvalue(coin::wilcox_test(Value ~ Type, data = sub, distribution = "exact"))),
      error = function(e) as.numeric(pvalue(coin::wilcox_test(Value ~ Type, data = sub, distribution = "asymptotic")))
    )
    eff   <- rstatix::wilcox_effsize(sub, Value ~ Type, ref.group = ctrl)
    tibble(group1 = ctrl, group2 = g, p = p_raw, effsize = eff$effsize)
  })) %>%
    mutate(
      p_adj  = p.adjust(p, method = "BH"),
      p_lab  = paste0("p=", formatC(p_adj, digits = 3, format = "f")),
      stars  = case_when(p_adj < 1e-4 ~ "****", p_adj < 1e-3 ~ "***",
                         p_adj < 1e-2 ~ "**",   p_adj < 0.05 ~ "*", TRUE ~ "ns")
    )
}

stats_shannon_wx <- alpha_tbl %>% filter(Metric=="Shannon") %>% pairwise_vs_control_wilcox()
stats_simpson_wx <- alpha_tbl %>% filter(Metric=="Simpson") %>% pairwise_vs_control_wilcox()

# ---- Pairwise vs Untreated (Permutation Welch t-test, BH) ----
perm_p <- function(x, y, B = 100000){
  obs <- abs(mean(x) - mean(y)) / sqrt(var(x)/length(x) + var(y)/length(y))
  z   <- c(x,y); n1 <- length(x); n <- length(z); cnt <- 0L
  for (b in seq_len(B)){
    g  <- sample.int(n, n1); xb <- z[g]; yb <- z[-g]
    tb <- abs(mean(xb) - mean(yb)) / sqrt(var(xb)/length(xb) + var(yb)/length(yb))
    if (tb >= obs) cnt <- cnt + 1L
  }
  (cnt + 1) / (B + 1)
}
pairwise_vs_control_perm <- function(df_metric){
  ctrl  <- "Untreated"
  comps <- c("Amoxicillin","Levofloxacin","Vancomycin")
  map_df(comps, function(g){
    x <- df_metric %>% filter(Type==ctrl) %>% pull(Value)
    y <- df_metric %>% filter(Type==g)    %>% pull(Value)
    tibble(group1=ctrl, group2=g, p=perm_p(x,y, B=100000))
  }) %>% mutate(p_adj = p.adjust(p, "BH"),
                p_lab = paste0("p=", formatC(p_adj, 3, format="f")))
}
stats_shannon_pm <- alpha_tbl %>% filter(Metric=="Shannon") %>% pairwise_vs_control_perm()
stats_simpson_pm <- alpha_tbl %>% filter(Metric=="Simpson") %>% pairwise_vs_control_perm()

# ---- Pairwise vs Untreated (Conover many-to-one, BH) ----
pairwise_vs_control_conover <- function(df_metric){
  df_metric <- droplevels(df_metric)
  df_metric$Type <- relevel(df_metric$Type, ref = "Untreated")
  fit <- PMCMRplus::kwManyOneConoverTest(Value ~ Type, data = df_metric,
                                         p.adjust.method = "BH",
                                         alternative = "two.sided", g = "Untreated")
  pv <- as.data.frame(fit$p.value)
  pv$group2 <- rownames(pv)
  pv %>%
    transmute(group1 = "Untreated",
              group2 = group2,
              p_adj  = as.numeric(`Untreated`)) %>%
    filter(group2 != "Untreated") %>%
    mutate(p_lab = paste0("p=", formatC(p_adj, 3, format="f")))
}
stats_shannon_cn <- alpha_tbl %>% filter(Metric=="Shannon") %>% pairwise_vs_control_conover()
stats_simpson_cn <- alpha_tbl %>% filter(Metric=="Simpson") %>% pairwise_vs_control_conover()

# ---- Save post-hoc tables ----
bind_rows(
  stats_shannon_wx %>% mutate(Metric="Shannon", Method="Wilcoxon"),
  stats_simpson_wx %>% mutate(Metric="Simpson", Method="Wilcoxon")
) %>%
  select(Method, Metric, group1, group2, p, p_adj) %>%
  write.csv(file.path(out_dir, "Alpha_pairwise_Wilcoxon_vs_Untreated_BH.csv"), row.names = FALSE)

bind_rows(
  stats_shannon_pm %>% mutate(Metric="Shannon", Method="Permutation_t"),
  stats_simpson_pm %>% mutate(Metric="Simpson", Method="Permutation_t")
) %>%
  select(Method, Metric, group1, group2, p, p_adj) %>%
  write.csv(file.path(out_dir, "Alpha_pairwise_PermT_vs_Untreated_BH.csv"), row.names = FALSE)

bind_rows(
  stats_shannon_cn %>% mutate(Metric="Shannon", Method="Conover_many_one"),
  stats_simpson_cn %>% mutate(Metric="Simpson", Method="Conover_many_one")
) %>%
  select(Method, Metric, group1, group2, p_adj) %>%
  write.csv(file.path(out_dir, "Alpha_pairwise_Conover_vs_Untreated_BH.csv"), row.names = FALSE)

# ---- Bracket placement helper (with roomier spacing for dense labels) ----
place_brackets <- function(df_metric, stats,
                           order = c("Amoxicillin","Levofloxacin","Vancomycin"),
                           base_pad = 0.08, step = 0.10, top_extra = 0.08, bottom_pad = 0.03) {
  df_metric <- df_metric %>% mutate(Type = droplevels(Type))
  r   <- range(df_metric$Value, na.rm = TRUE); rng <- diff(r)
  gmx <- df_metric %>% group_by(Type) %>% summarise(gmax = max(Value, na.rm = TRUE), .groups="drop")
  stats <- stats %>% mutate(group2 = factor(group2, levels = order)) %>% arrange(group2)
  if(nrow(stats)){
    pos <- mapply(function(g2, i){
      y0 <- max(gmx$gmax[gmx$Type %in% c("Untreated", as.character(g2))])
      y0 + (base_pad + (i-1)*step) * rng
    }, stats$group2, seq_len(nrow(stats)))
    stats$y.position <- pos
    ylim_top <- max(pos) + top_extra * rng
  } else {
    ylim_top <- r[2] + 0.08*rng
  }
  ylim_bot <- r[1] - bottom_pad * rng
  list(stats = stats, ylim = c(ylim_bot, ylim_top))
}

# ---- Compute bracket positions PER METHOD (do not stack methods together) ----
sh_wx <- place_brackets(alpha_tbl %>% filter(Metric=="Shannon"), stats_shannon_wx)
sp_wx <- place_brackets(alpha_tbl %>% filter(Metric=="Simpson"), stats_simpson_wx)

sh_pm <- place_brackets(alpha_tbl %>% filter(Metric=="Shannon"), stats_shannon_pm,
                        base_pad=0.10, step=0.12, top_extra=0.10)
sp_pm <- place_brackets(alpha_tbl %>% filter(Metric=="Simpson"), stats_simpson_pm,
                        base_pad=0.10, step=0.12, top_extra=0.10)

sh_cn <- place_brackets(alpha_tbl %>% filter(Metric=="Shannon"), stats_shannon_cn,
                        base_pad=0.10, step=0.12, top_extra=0.10)
sp_cn <- place_brackets(alpha_tbl %>% filter(Metric=="Simpson"), stats_simpson_cn,
                        base_pad=0.10, step=0.12, top_extra=0.10)

# ---- Aesthetics ----
my_colours <- c(Untreated="grey", Amoxicillin="#F8766D",
                Levofloxacin="#00BF7D", Vancomycin="#00B0F6")

base_theme <- theme_minimal() +
  theme(
    axis.text.x  = element_text(angle=90, size=14, colour="black", vjust=0.5, hjust=1),
    axis.text.y  = element_text(colour="black", size=12, face="bold"),
    axis.title.y = element_text(size=16, face="bold"),
    axis.title.x = element_text(colour="black", size=16, face="bold"),
    legend.title = element_text(size=16, face="bold"),
    legend.text  = element_text(size=12, face="bold", colour="black"),
    plot.background  = element_rect(fill="white"),
    panel.background = element_rect(fill="white"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border     = element_rect(colour="black", fill=NA, size=1),
    plot.margin      = margin(t = 14, r = 12, b = 10, l = 10)
  )

LABEL_MODE <- "p_lab"   # change to "stars" if you want even shorter labels

# ---- Base plotting function (NO BRACKETS) ----
base_plot <- function(df_metric, metric_title){
  ggplot(df_metric, aes(x=Type, y=Value, colour=Type)) +
    geom_boxplot(size=1, fill="white") +
    geom_jitter(size=2, colour="black", width=0.3) +
    scale_color_manual(values=my_colours, drop=FALSE) +
    labs(x="Treatment", y="Alpha Diversity Measure", colour="Treatment",
         title=metric_title, subtitle = subtitle_for(metric_title)) +
    base_theme
}

df_shan <- alpha_tbl %>% filter(Metric=="Shannon")
df_simp <- alpha_tbl %>% filter(Metric=="Simpson")

# ---- Plots (each method built from the clean base) ----
# Wilcoxon
p_shannon_wx <- base_plot(df_shan, "Shannon") +
  ggpubr::stat_pvalue_manual(sh_wx$stats, label=LABEL_MODE,
                             xmin="group1", xmax="group2", y.position="y.position",
                             tip.length=0.01, bracket.size=0.7, size=4.2) +
  coord_cartesian(ylim = sh_wx$ylim, clip = "off")

p_simpson_wx <- base_plot(df_simp, "Simpson") +
  ggpubr::stat_pvalue_manual(sp_wx$stats, label=LABEL_MODE,
                             xmin="group1", xmax="group2", y.position="y.position",
                             tip.length=0.01, bracket.size=0.7, size=4.2) +
  coord_cartesian(ylim = sp_wx$ylim, clip = "off")

# Permutation t
p_shannon_pm <- base_plot(df_shan, "Shannon") +
  ggpubr::stat_pvalue_manual(sh_pm$stats, label=LABEL_MODE,
                             xmin="group1", xmax="group2", y.position="y.position",
                             tip.length=0.01, bracket.size=0.7, size=4.2) +
  coord_cartesian(ylim = sh_pm$ylim, clip = "off")

p_simpson_pm <- base_plot(df_simp, "Simpson") +
  ggpubr::stat_pvalue_manual(sp_pm$stats, label=LABEL_MODE,
                             xmin="group1", xmax="group2", y.position="y.position",
                             tip.length=0.01, bracket.size=0.7, size=4.2) +
  coord_cartesian(ylim = sp_pm$ylim, clip = "off")

# Conover–Dunnett
p_shannon_cn <- base_plot(df_shan, "Shannon") +
  ggpubr::stat_pvalue_manual(sh_cn$stats, label=LABEL_MODE,
                             xmin="group1", xmax="group2", y.position="y.position",
                             tip.length=0.01, bracket.size=0.7, size=4.2) +
  coord_cartesian(ylim = sh_cn$ylim, clip = "off")

p_simpson_cn <- base_plot(df_simp, "Simpson") +
  ggpubr::stat_pvalue_manual(sp_cn$stats, label=LABEL_MODE,
                             xmin="group1", xmax="group2", y.position="y.position",
                             tip.length=0.01, bracket.size=0.7, size=4.2) +
  coord_cartesian(ylim = sp_cn$ylim, clip = "off")

# ---- Save all ----
ggsave(out_wilcox_a, p_shannon_wx, width=10, height=6, dpi=300, bg="white")
ggsave(out_wilcox_b, p_simpson_wx, width=10, height=6, dpi=300, bg="white")
ggsave(out_perm_a,   p_shannon_pm, width=10, height=6, dpi=300, bg="white")
ggsave(out_perm_b,   p_simpson_pm, width=10, height=6, dpi=300, bg="white")
ggsave(out_cono_a,   p_shannon_cn, width=10, height=6, dpi=300, bg="white")
ggsave(out_cono_b,   p_simpson_cn, width=10, height=6, dpi=300, bg="white")

# ---- Console summary ----
message("\nKruskal–Wallis (perm) p-values:")
print(kw_exact)

message("\nWilcoxon (exact) vs Untreated, BH:")
print(bind_rows(stats_shannon_wx %>% mutate(Metric="Shannon"),
                stats_simpson_wx %>% mutate(Metric="Simpson")) %>%
        select(Metric, group2, p_adj))

message("\nPermutation Welch t vs Untreated, BH:")
print(bind_rows(stats_shannon_pm %>% mutate(Metric="Shannon"),
                stats_simpson_pm %>% mutate(Metric="Simpson")) %>%
        select(Metric, group2, p_adj))

message("\nConover many-to-one vs Untreated, BH:")
print(bind_rows(stats_shannon_cn %>% mutate(Metric="Shannon"),
                stats_simpson_cn %>% mutate(Metric="Simpson")) %>%
        select(Metric, group2, p_adj))
