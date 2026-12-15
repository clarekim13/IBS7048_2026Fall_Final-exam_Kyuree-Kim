## =====================================================================
## IBS7048 2026 Fall - Final exam
## Does a high-fiber diet change the gut microbiome?
##
## Run from the repository root (the folder that contains data/):
##   source("scripts/final_analysis.R")      or
##   Rscript scripts/final_analysis.R
## Writes figures to figures/ and tables to results/.
## =====================================================================

## ---- 0. Packages and folders ----------------------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(ggrepel)
  library(Biostrings)
  library(DECIPHER)
  library(phangorn)
  library(ape)
  library(phyloseq)
  library(vegan)
})

data_dir <- "data"
dir.create("figures", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

## Shared plot settings
base <- theme_classic(base_size = 9) +
  theme(axis.text = element_text(size = 7, colour = "black"),
        plot.title = element_text(size = 9),
        legend.text = element_text(size = 8),
        legend.title = element_text(size = 8),
        strip.background = element_blank(),
        plot.tag = element_text(face = "bold", size = 10))
batch_lab <- labeller(batch = function(x) paste("Batch", x))


## =====================================================================
## Problem 1. Study design and community composition
## =====================================================================

## ---- 1a. Read data, check IDs, match by ID ----------------------------
d    <- readRDS(file.path(data_dir, "exam_data.rds"))
dna  <- readDNAStringSet(file.path(data_dir, "asv.fasta"))
cnt  <- d$counts          # samples in rows, ASVs in columns (supplied order)
meta <- d$metadata
tax  <- d$taxonomy

ids <- list(counts_samples = rownames(cnt), metadata = rownames(meta),
            counts_ASVs = colnames(cnt), taxonomy = rownames(tax),
            fasta = names(dna))
id_check <- data.frame(
  object  = names(ids),
  n       = sapply(ids, length),
  unique  = sapply(ids, function(x) !anyDuplicated(x)),
  missing = sapply(ids, function(x) sum(is.na(x) | x == ""))
)
print(id_check, row.names = FALSE)

match_check <- data.frame(
  comparison = c("counts rows vs metadata", "counts cols vs taxonomy",
                 "counts cols vs FASTA"),
  same_set   = c(setequal(rownames(cnt), rownames(meta)),
                 setequal(colnames(cnt), rownames(tax)),
                 setequal(colnames(cnt), names(dna))),
  same_order = c(identical(rownames(cnt), rownames(meta)),
                 identical(colnames(cnt), rownames(tax)),
                 identical(colnames(cnt), names(dna)))
)
print(match_check, row.names = FALSE)
stopifnot(all(id_check$unique), all(match_check$same_set))
write_csv(id_check,    "results/Table1a_id_check.csv")
write_csv(match_check, "results/Table1a_id_match.csv")

## Same IDs, different order -> reorder everything by ID
meta <- meta[rownames(cnt), , drop = FALSE]
tax  <- tax[colnames(cnt), , drop = FALSE]
dna  <- dna[colnames(cnt)]
stopifnot(identical(rownames(cnt), rownames(meta)),
          identical(colnames(cnt), rownames(tax)),
          identical(colnames(cnt), names(dna)))

meta$sample     <- rownames(meta)
meta$diet       <- relevel(factor(meta$diet),  ref = "Control")
meta$batch      <- relevel(factor(meta$batch), ref = "A")
meta$depth      <- rowSums(cnt)
meta$log2_depth <- log2(meta$depth)

cat("Count table:", nrow(cnt), "samples x", ncol(cnt), "ASVs;",
    sum(cnt), "reads\n")
cat("Reads per sample:", min(meta$depth), "-", max(meta$depth),
    "| median", median(meta$depth), "\n")
print(addmargins(table(Diet = meta$diet, Batch = meta$batch)))

depth_tab <- meta %>% group_by(diet, batch) %>%
  summarise(n = n(), median_depth = median(depth), min_depth = min(depth),
            max_depth = max(depth), .groups = "drop")
write_csv(depth_tab, "results/Table1a_depth_by_diet_batch.csv")

## ---- 1b. Figure 1 ---------------------------------------------------
rel <- sweep(cnt, 1, rowSums(cnt), "/")
fam <- t(rowsum(t(rel), tax$Family))                 # mice x families
fam_mean <- sort(colMeans(fam), decreasing = TRUE)
top6 <- names(fam_mean)[1:6]
write_csv(tibble(Family = names(fam_mean), mean_rel_abund = fam_mean),
          "results/Table1b_family_mean_relabund.csv")

fam_long <- as.data.frame(fam) %>%
  rownames_to_column("sample") %>%
  pivot_longer(-sample, names_to = "Family", values_to = "rel") %>%
  mutate(Family = if_else(Family %in% top6, Family, "Other")) %>%
  group_by(sample, Family) %>%
  summarise(rel = sum(rel), .groups = "drop") %>%
  left_join(meta, by = "sample") %>%
  mutate(Family = factor(Family, levels = c(top6, "Other")))

fam_group <- fam_long %>% group_by(diet, batch, Family) %>%
  summarise(mean_pct = round(mean(rel) * 100, 1), .groups = "drop") %>%
  pivot_wider(names_from = Family, values_from = mean_pct)
write_csv(fam_group, "results/Table1b_family_by_diet_batch.csv")

ord <- fam_long %>% filter(Family == top6[1]) %>%
  arrange(diet, batch, desc(rel)) %>% pull(sample)
fam_long$sample <- factor(fam_long$sample, levels = ord)

pal <- setNames(c("#0072B2", "#E69F00", "#009E73", "#CC79A7",
                  "#56B4E9", "#D55E00", "grey75"), c(top6, "Other"))

p1a <- ggplot(meta, aes(diet, depth, shape = diet)) +
  geom_point(position = position_jitter(width = 0.12, height = 0, seed = 7048),
             size = 1.6, alpha = 0.8, colour = "grey20") +
  stat_summary(fun = median, geom = "crossbar", width = 0.45, linewidth = 0.4) +
  facet_wrap(~ batch, labeller = batch_lab) +
  scale_y_log10(breaks = c(3000, 5000, 10000, 20000),
                labels = c("3k", "5k", "10k", "20k")) +
  scale_shape_manual(values = c(Control = 16, Fiber = 17), guide = "none") +
  labs(x = NULL, y = "Reads per sample (log scale)",
       title = "Read depth is ~2.5x higher in batch B than in A") + base

p1b <- ggplot(fam_long, aes(sample, rel, fill = Family)) +
  geom_col(width = 0.95) +
  facet_grid(~ diet + batch, scales = "free_x", space = "free_x",
             labeller = batch_lab) +
  scale_fill_manual(values = pal) +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent) +
  labs(x = "Mouse (one bar each)", y = "Relative abundance",
       title = "Family composition per mouse, top 6 families by mean relative abundance") +
  base + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, size = 5),
               legend.key.size = unit(3, "mm"))

fig1 <- p1a / p1b + plot_layout(heights = c(1, 1.5)) +
  plot_annotation(tag_levels = "a")
ggsave("figures/Figure1.png", fig1, width = 7.2, height = 6.2, dpi = 400)


## =====================================================================
## Problem 2. Alpha diversity and a statistical model
## =====================================================================

## ---- 2a. Richness, Shannon, Figure 2 -------------------------------
meta$richness <- rowSums(cnt > 0)                          # >= 1 read
meta$shannon  <- apply(rel, 1, function(x) { x <- x[x > 0]; -sum(x * log(x)) })

alpha_diet <- meta %>% group_by(diet) %>%
  summarise(n = n(),
            richness_mean = mean(richness), richness_sd = sd(richness),
            richness_median = median(richness),
            shannon_mean = mean(shannon), shannon_sd = sd(shannon),
            shannon_median = median(shannon))
alpha_diet_batch <- meta %>% group_by(diet, batch) %>%
  summarise(n = n(), richness_mean = mean(richness),
            shannon_mean = mean(shannon), median_depth = median(depth),
            .groups = "drop")
print(alpha_diet); print(alpha_diet_batch)
write_csv(alpha_diet,       "results/Table2a_alpha_by_diet.csv")
write_csv(alpha_diet_batch, "results/Table2a_alpha_by_diet_batch.csv")
cat("cor(richness, log2 depth):", round(cor(meta$richness, meta$log2_depth), 2),
    "| cor(Shannon, log2 depth):", round(cor(meta$shannon, meta$log2_depth), 2), "\n")

bcol <- c(A = "#0072B2", B = "#D55E00")
bshp <- c(A = 16, B = 17)
alpha_plot <- function(y, ylab, ttl) {
  ggplot(meta, aes(diet, .data[[y]])) +
    stat_summary(fun = median, geom = "crossbar", width = 0.5, linewidth = 0.4) +
    geom_point(aes(colour = batch, shape = batch),
               position = position_jitter(width = 0.15, height = 0, seed = 7048),
               size = 1.8, alpha = 0.85) +
    scale_colour_manual(values = bcol, name = "Batch") +
    scale_shape_manual(values = bshp, name = "Batch") +
    labs(x = NULL, y = ylab, title = ttl) + base
}
fig2 <- (alpha_plot("richness", "Observed ASV richness",
                    "Richness: Fiber slightly higher overall") |
         alpha_plot("shannon", "Shannon diversity (ln)", "Shannon: Fiber lower")) +
  plot_layout(guides = "collect") + plot_annotation(tag_levels = "a")
ggsave("figures/Figure2.png", fig2, width = 7.2, height = 3.2, dpi = 400)

## ---- 2b. Two linear models ------------------------------------------
m1 <- lm(richness ~ diet, data = meta)
m2 <- lm(richness ~ diet + batch + log2_depth, data = meta)

## ---- 2c. Coefficients, CIs, residual plot ---------------------------
coef_table <- function(m) {
  data.frame(term = names(coef(m)), estimate = coef(m), confint(m),
             p = summary(m)$coefficients[, "Pr(>|t|)"],
             r2 = summary(m)$r.squared, row.names = NULL,
             check.names = FALSE)
}
print(coef_table(m1)); print(coef_table(m2))
write_csv(coef_table(m1), "results/Table2c_model1_diet_only.csv")
write_csv(coef_table(m2), "results/Table2c_model2_adjusted.csv")
print(shapiro.test(resid(m2)))

rd <- data.frame(fitted = fitted(m2), resid = resid(m2), batch = meta$batch)
pS1a <- ggplot(rd, aes(fitted, resid)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE,
              colour = "grey50", linewidth = 0.5) +
  geom_point(aes(colour = batch, shape = batch), size = 1.8) +
  scale_colour_manual(values = bcol, name = "Batch") +
  scale_shape_manual(values = bshp, name = "Batch") +
  labs(x = "Fitted richness", y = "Residual",
       title = "Residuals vs fitted: no clear pattern") + base
pS1b <- ggplot(rd, aes(sample = resid)) +
  stat_qq(size = 1.5) + stat_qq_line(colour = "grey40") +
  labs(x = "Theoretical quantile", y = "Sample quantile",
       title = "Normal Q-Q of residuals") + base
figS1 <- (pS1a | pS1b) + plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a")
ggsave("figures/FigureS1.png", figS1, width = 7.2, height = 3.2, dpi = 400)


## =====================================================================
## Problem 3. From ASV sequences to a phylogenetic tree
## =====================================================================

## ---- 3a. Align -> JC69 distances -> NJ -> midpoint root -------------
set.seed(7048)
aln  <- AlignSeqs(dna, anchor = NA, verbose = FALSE)
phy  <- phyDat(as(aln, "matrix"), type = "DNA")
dm   <- dist.ml(phy, model = "JC69")
tree <- NJ(dm)

neg <- tree$edge.length < 0
cat("Alignment length:", unique(width(aln)),
    "| edges:", length(tree$edge.length), "| negative:", sum(neg), "\n")
tree$edge.length[neg] <- 0               # negative branch lengths set to 0

tree_r <- midpoint(tree)
write.tree(tree_r, "results/asv_tree_rooted.nwk")

## ---- 3b. Checks and Figure 3 ----------------------------------------
tree_check <- data.frame(
  check = c("rooted", "branch lengths finite", "branch lengths >= 0",
            "tips match count table", "n tips", "n ASVs in counts"),
  value = c(is.rooted(tree_r), all(is.finite(tree_r$edge.length)),
            all(tree_r$edge.length >= 0),
            setequal(tree_r$tip.label, colnames(cnt)),
            Ntip(tree_r), ncol(cnt))
)
print(tree_check, row.names = FALSE)
stopifnot(is.rooted(tree_r), all(is.finite(tree_r$edge.length)),
          all(tree_r$edge.length >= 0),
          setequal(tree_r$tip.label, colnames(cnt)))

ps <- phyloseq(otu_table(cnt, taxa_are_rows = FALSE),
               tax_table(as.matrix(tax)), phy_tree(tree_r))
cat("phyloseq ntaxa:", ntaxa(ps), "| nsamples:", nsamples(ps), "\n")
stopifnot(ntaxa(ps) == ncol(cnt))
write_csv(rbind(tree_check,
                data.frame(check = "phyloseq ntaxa after combining",
                           value = ntaxa(ps))),
          "results/Table3b_tree_checks.csv")

phylum <- tax[tree_r$tip.label, "Phylum"]
lev    <- names(sort(table(phylum), decreasing = TRUE))
pcol   <- setNames(c("#0072B2", "#D55E00", "#009E73", "#CC79A7",
                     "#6B3FA0")[seq_along(lev)], lev)
png("figures/Figure3.png", width = 7.2, height = 9, units = "in", res = 400)
par(mar = c(3, 1, 2, 1))
plot(tree_r, type = "phylogram", cex = 0.6, font = 1,
     tip.color = pcol[phylum], label.offset = 0.003, edge.width = 0.8)
title("Midpoint-rooted NJ tree of 64 ASVs (JC69 distances)",
      adj = 0, cex.main = 0.9, font.main = 1)
add.scale.bar(x = 0, y = -0.5, length = 0.05, cex = 0.7, lwd = 1.2)
text(0.025, -1.8, "substitutions per site", cex = 0.65, xpd = NA)
legend("right", legend = paste0(lev, " (", table(phylum)[lev], ")"),
       text.col = pcol[lev], col = pcol[lev], pch = 15, bty = "n",
       cex = 0.75, title = "Phylum (n ASVs)", title.col = "black")
dev.off()


## =====================================================================
## Problem 4. Beta diversity and the evidence for a diet effect
## =====================================================================

## ---- 4a. Distances --------------------------------------------------
D_bc <- vegdist(rel, method = "bray")
set.seed(7048); D_wu <- UniFrac(ps, weighted = TRUE, normalized = TRUE)
set.seed(7048); D_uu <- UniFrac(ps, weighted = FALSE)      # presence = >= 1 read
Ds <- list(BrayCurtis = D_bc, wUniFrac = D_wu, uUniFrac = D_uu)

## ---- 4b. PCoA, negative eigenvalues, Figure 4 ------------------------
eig_tab <- map_dfr(names(Ds), function(n) {
  e <- cmdscale(Ds[[n]], k = nrow(meta) - 1, eig = TRUE)$eig
  tibble(distance = n, n_negative = sum(e < -1e-10),
         neg_over_pos = sum(abs(e[e < 0])) / sum(e[e > 0]),
         axis1_pct = 100 * e[1] / sum(e[e > 0]),
         axis2_pct = 100 * e[2] / sum(e[e > 0]))
})
print(eig_tab)
write_csv(eig_tab, "results/Table4b_pcoa_eigenvalues.csv")

ttl  <- c(BrayCurtis = "Bray–Curtis", wUniFrac = "Weighted UniFrac",
          uUniFrac = "Unweighted UniFrac")
dcol <- c(Control = "#7F7F7F", Fiber = "#009E73")
pcoa_plot <- function(D, title) {
  pc  <- cmdscale(D, k = 2, eig = TRUE)
  pct <- round(100 * pc$eig[1:2] / sum(pc$eig[pc$eig > 0]), 1)
  df  <- data.frame(PC1 = pc$points[, 1], PC2 = pc$points[, 2],
                    meta[rownames(pc$points), c("diet", "batch")])
  ggplot(df, aes(PC1, PC2, colour = diet)) +
    stat_ellipse(aes(group = diet), type = "t", level = 0.68,
                 linewidth = 0.4, show.legend = FALSE) +
    geom_point(aes(shape = batch), size = 1.8, alpha = 0.9) +
    scale_colour_manual(values = dcol, name = "Diet") +
    scale_shape_manual(values = bshp, name = "Batch") +
    labs(x = paste0("PCoA 1 (", pct[1], "%)"),
         y = paste0("PCoA 2 (", pct[2], "%)"), title = title) +
    base + theme(aspect.ratio = 1)
}
fig4 <- wrap_plots(lapply(names(Ds), function(n) pcoa_plot(Ds[[n]], ttl[[n]])),
                   nrow = 1) +
  plot_layout(guides = "collect") + plot_annotation(tag_levels = "a")
ggsave("figures/Figure4.png", fig4, width = 7.2, height = 2.8, dpi = 400)

## ---- 4c. PERMANOVA: batch -> log2 depth -> diet, within batch -------
run_permanova <- function(D) {
  m <- meta[labels(D), , drop = FALSE]          # align metadata to matrix
  stopifnot(identical(labels(D), rownames(m)))
  set.seed(7048)
  adonis2(D ~ batch + log2_depth + diet, data = m, by = "terms",
          permutations = 999, strata = m$batch)
}
perm <- lapply(Ds, run_permanova)
print(perm)
for (n in names(perm)) {
  write_csv(rownames_to_column(as.data.frame(perm[[n]]), "term"),
            paste0("results/Table4c_permanova_", n, ".csv"))
}
diet_tab <- map_dfr(names(perm), function(n) {
  tibble(distance = n, pseudo_F = perm[[n]]["diet", "F"],
         R2 = perm[[n]]["diet", "R2"], p = perm[[n]]["diet", "Pr(>F)"])
})
print(diet_tab)
write_csv(diet_tab, "results/Table4c_permanova_diet_summary.csv")

## Term-order demonstration (diet entered first)
set.seed(7048)
perm_order <- adonis2(D_wu ~ diet + batch + log2_depth, data = meta,
                      by = "terms", permutations = 999, strata = meta$batch)
write_csv(rownames_to_column(as.data.frame(perm_order), "term"),
          "results/Table4c_permanova_wUniFrac_diet_first.csv")

## ---- 4d. Dispersion (weighted UniFrac) -------------------------------
bd <- betadisper(D_wu, meta[labels(D_wu), "diet"])
set.seed(7048)
bd_test <- permutest(bd, permutations = 999)            # unrestricted
print(bd_test)
disp_tab <- tibble(
  Control_mean_dist = mean(bd$distances[meta[labels(D_wu), "diet"] == "Control"]),
  Fiber_mean_dist   = mean(bd$distances[meta[labels(D_wu), "diet"] == "Fiber"]),
  F = bd_test$tab["Groups", "F"], p = bd_test$tab["Groups", "Pr(>F)"])
write_csv(disp_tab, "results/Table4d_betadisper.csv")

## ---- 4e. One rarefaction to minimum depth ---------------------------
cnt_orig  <- d$counts                                  # supplied order
min_depth <- min(rowSums(cnt_orig))
set.seed(7048)
rar <- rrarefy(cnt_orig, sample = min_depth)           # without replacement
cat("Rarefied to", min_depth, "reads; ASVs with 0 reads:",
    sum(colSums(rar) == 0), "\n")
ps_r <- phyloseq(otu_table(rar, taxa_are_rows = FALSE), phy_tree(tree_r))
set.seed(7048); D_uu_r <- UniFrac(ps_r, weighted = FALSE)
perm_r <- run_permanova(D_uu_r)                         # log2 ORIGINAL depth
print(perm_r)
write_csv(rownames_to_column(as.data.frame(perm_r), "term"),
          "results/Table4e_permanova_rarefied_uUniFrac.csv")
rar_cmp <- tibble(
  version  = c("not rarefied", "rarefied once"),
  pseudo_F = c(perm$uUniFrac["diet", "F"],      perm_r["diet", "F"]),
  R2       = c(perm$uUniFrac["diet", "R2"],     perm_r["diet", "R2"]),
  p        = c(perm$uUniFrac["diet", "Pr(>F)"], perm_r["diet", "Pr(>F)"]))
print(rar_cmp)
write_csv(rar_cmp, "results/Table4e_rarefied_vs_unrarefied.csv")


## =====================================================================
## Problem 5. Differential abundance (family CLR)
## =====================================================================

## ---- 5a. Family counts -> +0.5 -> ln -> centre within mouse ----------
famc <- t(rowsum(t(cnt), tax$Family))
cat("Zero family counts:", sum(famc == 0), "of", length(famc), "\n")
lc  <- log(famc + 0.5)
clr <- lc - rowMeans(lc)

## ---- 5b. One model per family + BH ----------------------------------
res <- map_dfr(colnames(clr), function(f) {
  fit <- lm(clr[, f] ~ diet + batch + log2_depth, data = meta)
  ci  <- confint(fit)["dietFiber", ]
  tibble(Family = f, beta = unname(coef(fit)["dietFiber"]),
         lwr = ci[1], upr = ci[2],
         p = summary(fit)$coefficients["dietFiber", "Pr(>|t|)"])
}) %>%
  mutate(q = p.adjust(p, method = "BH")) %>%
  arrange(q)
print(res, n = Inf)
cat("Families with q < 0.05:", sum(res$q < 0.05), "\n")
write_csv(res, "results/Table5_family_clr_models.csv")

## ---- 5c. exp(beta) and Figure 5 -------------------------------------
top <- res$Family[1]
cat(top, "exp(beta):", round(exp(res$beta[1]), 2),
    "(95% CI", round(exp(res$lwr[1]), 2), "-", round(exp(res$upr[1]), 2), ")\n")

res$sig <- res$q < 0.05
p5a <- ggplot(res, aes(beta, -log10(q))) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey50") +
  geom_vline(xintercept = 0, colour = "grey85") +
  geom_point(aes(colour = sig), size = 2) +
  geom_text_repel(data = filter(res, sig), aes(label = Family),
                  size = 2.8, seed = 7048) +
  scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = "#D55E00"),
                      guide = "none") +
  labs(x = "Fiber coefficient (CLR units)", y = expression(-log[10](q)),
       title = "2 of 17 families differ at q < 0.05") + base
df5 <- data.frame(clr = clr[, top], meta[rownames(clr), c("diet", "batch")])
p5b <- ggplot(df5, aes(diet, clr)) +
  geom_boxplot(outlier.shape = NA, width = 0.5) +
  geom_point(aes(colour = batch, shape = batch),
             position = position_jitter(width = 0.12, height = 0, seed = 7048),
             size = 1.6) +
  scale_colour_manual(values = c(A = "#0072B2", B = "#E69F00"), name = "Batch") +
  scale_shape_manual(values = bshp, name = "Batch") +
  labs(x = NULL, y = paste(top, "CLR"), title = paste(top, "higher in Fiber")) +
  base
fig5 <- (p5a | p5b) + plot_layout(widths = c(1.3, 1)) +
  plot_annotation(tag_levels = "a")
ggsave("figures/Figure5.png", fig5, width = 7.2, height = 3.2, dpi = 400)


## =====================================================================
## Problem 6. Worked number for 6b
## =====================================================================
ratio_6b <- (0.15 * 0.5) / (0.10 * 1)
cat("6b Fiber-to-Control ratio of cells per gram:", ratio_6b, "\n")


## =====================================================================
## Session information (package versions)
## =====================================================================
writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
cat("Done. Figures in figures/, tables in results/.\n")
