## 0. Packages
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("phyloseq", quietly = TRUE)) BiocManager::install("phyloseq", update = FALSE, ask = FALSE)
for (p in c("vegan", "ape", "tidyverse", "patchwork")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
suppressPackageStartupMessages({
  library(vegan); library(phyloseq); library(ape); library(tidyverse); library(patchwork)
})

## 1. Data, tree, metadata
data_dir <- "C:/Users/user/Downloads"
d    <- readRDS(file.path(data_dir, "exam_data.rds"))
cnt0 <- d$counts                                   # supplied order (used in 4e)
tree <- read.tree(file.path(data_dir, "asv_tree_rooted.nwk"))

cnt  <- cnt0
meta <- d$metadata[rownames(cnt), , drop = FALSE]
meta$diet  <- relevel(factor(meta$diet),  ref = "Control")
meta$batch <- relevel(factor(meta$batch), ref = "A")
meta$depth      <- rowSums(cnt)
meta$log2_depth <- log2(meta$depth)

stopifnot(setequal(tree$tip.label, colnames(cnt)), is.rooted(tree))

## 4a. Distances ---------------------------------------------------------
rel  <- cnt / rowSums(cnt)
D_bc <- vegdist(rel, method = "bray")              # Bray-Curtis on relative abundance

ps <- phyloseq(otu_table(cnt, taxa_are_rows = FALSE), phy_tree(tree))
cat("ntaxa:", ntaxa(ps), "| nsamples:", nsamples(ps), "\n")   # 64 and 48

set.seed(7048); D_wu <- UniFrac(ps, weighted = TRUE, normalized = TRUE)
set.seed(7048); D_uu <- UniFrac(ps, weighted = FALSE)        # presence = >= 1 read

Ds <- list(BrayCurtis = D_bc, wUniFrac = D_wu, uUniFrac = D_uu)
sapply(Ds, function(D) identical(labels(D), rownames(meta)))

## 4b. PCoA + negative eigenvalues + Figure 4 ---------------------------
for (n in names(Ds)) {
  e <- cmdscale(Ds[[n]], k = nrow(meta) - 1, eig = TRUE)$eig
  cat(n, "| negative eigenvalues:", sum(e < -1e-10),
      "| |neg| / pos:", round(sum(abs(e[e < 0])) / sum(e[e > 0]), 3),
      "| axis1 %:", round(100 * e[1] / sum(e[e > 0]), 1),
      "| axis2 %:", round(100 * e[2] / sum(e[e > 0]), 1), "\n")
}

ttl  <- c(BrayCurtis = "Bray–Curtis", wUniFrac = "Weighted UniFrac", uUniFrac = "Unweighted UniFrac")
dcol <- c(Control = "#7F7F7F", Fiber = "#009E73")
bshp <- c(A = 16, B = 17)
base <- theme_classic(base_size = 9) +
  theme(axis.text = element_text(size = 7, colour = "black"),
        plot.title = element_text(size = 9),
        plot.tag = element_text(face = "bold", size = 10), aspect.ratio = 1)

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
         y = paste0("PCoA 2 (", pct[2], "%)"), title = title) + base
}
fig4 <- wrap_plots(lapply(names(Ds), function(n) pcoa_plot(Ds[[n]], ttl[[n]])), nrow = 1) +
  plot_layout(guides = "collect") + plot_annotation(tag_levels = "a")
print(fig4)
ggsave(file.path(data_dir, "Figure4.png"), fig4, width = 7.2, height = 2.8, dpi = 400)

## 4c. PERMANOVA: batch -> log2 depth -> diet, permutations within batch -----
run_permanova <- function(D) {
  m <- meta[labels(D), , drop = FALSE]             # align metadata to matrix order
  stopifnot(identical(labels(D), rownames(m)))
  set.seed(7048)
  adonis2(D ~ batch + log2_depth + diet, data = m, by = "terms",
          permutations = 999, strata = m$batch)
}
perm <- lapply(Ds, run_permanova)
perm                                                # full tables

## Diet row only
diet_tab <- t(sapply(perm, function(a) c(F = a["diet", "F"], R2 = a["diet", "R2"],
                                         p = a["diet", "Pr(>F)"])))
round(diet_tab, 3)

## Term order demo (diet first)
set.seed(7048)
adonis2(D_wu ~ diet + batch + log2_depth, data = meta, by = "terms",
        permutations = 999, strata = meta$batch)

## 4d. Dispersion for weighted UniFrac ------------------------------------
bd <- betadisper(D_wu, meta[labels(D_wu), "diet"])
set.seed(7048)
permutest(bd, permutations = 999)                   # unrestricted
tapply(bd$distances, meta[labels(D_wu), "diet"], mean)

## 4e. Rarefy once to minimum depth, unweighted UniFrac again ------------
min_depth <- min(rowSums(cnt0))
set.seed(7048)
rar <- rrarefy(cnt0, sample = min_depth)            # without replacement
cat("min depth:", min_depth, "| new depths:", unique(rowSums(rar)),
    "| ASVs with 0 reads after rarefying:", sum(colSums(rar) == 0), "\n")

ps_r <- phyloseq(otu_table(rar, taxa_are_rows = FALSE), phy_tree(tree))
set.seed(7048); D_uu_r <- UniFrac(ps_r, weighted = FALSE)

perm_r <- run_permanova(D_uu_r)                     # uses log2 of ORIGINAL depth
perm_r
rbind(not_rarefied = diet_tab["uUniFrac", ],
      rarefied     = c(F = perm_r["diet", "F"], R2 = perm_r["diet", "R2"],
                       p = perm_r["diet", "Pr(>F)"]))
