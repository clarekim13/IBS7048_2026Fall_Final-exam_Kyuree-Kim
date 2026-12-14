## 0. Packages
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
for (p in c("Biostrings", "DECIPHER", "phyloseq")) {
  if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p, update = FALSE, ask = FALSE)
}
for (p in c("ape", "phangorn")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
suppressPackageStartupMessages({
  library(Biostrings); library(DECIPHER); library(phangorn); library(ape); library(phyloseq)
})

## 1. Data, matched by ID
data_dir <- "C:/Users/user/Downloads"
d   <- readRDS(file.path(data_dir, "exam_data.rds"))
dna <- readDNAStringSet(file.path(data_dir, "asv.fasta"))
cnt <- d$counts
tax <- d$taxonomy[colnames(cnt), , drop = FALSE]
dna <- dna[colnames(cnt)]                     # same order as the count table
range(width(dna))                             # 232-234 bp

## 3a. Align -> JC69 distances -> NJ -> fix negatives -> midpoint root ----
set.seed(7048)
aln <- AlignSeqs(dna, anchor = NA, verbose = FALSE)
unique(width(aln))                            # alignment length

phy <- phyDat(as(aln, "matrix"), type = "DNA")
dm  <- dist.ml(phy, model = "JC69")           # Jukes-Cantor distances
range(dm); any(!is.finite(dm))

tree <- NJ(dm)

## Negative branch lengths: count, show, set to 0
neg <- tree$edge.length < 0
cat("Edges:", length(tree$edge.length), "| negative:", sum(neg), "\n")
if (any(neg)) print(tree$edge.length[neg])
tree$edge.length[neg] <- 0

tree_r <- midpoint(tree)
write.tree(tree_r, file.path(data_dir, "asv_tree_rooted.nwk"))

## 3b. Checks --------------------------------------------------------------
cat("Rooted:", is.rooted(tree_r), "\n")
cat("All branch lengths finite:", all(is.finite(tree_r$edge.length)), "\n")
cat("All branch lengths >= 0:", all(tree_r$edge.length >= 0), "\n")
cat("Tips:", Ntip(tree_r), "| ASVs in counts:", ncol(cnt), "\n")
cat("Tips not in counts:", length(setdiff(tree_r$tip.label, colnames(cnt))),
    "| counts not in tips:", length(setdiff(colnames(cnt), tree_r$tip.label)), "\n")
stopifnot(is.rooted(tree_r),
          all(is.finite(tree_r$edge.length)),
          all(tree_r$edge.length >= 0),
          setequal(tree_r$tip.label, colnames(cnt)),
          Ntip(tree_r) == ncol(cnt))

## Combine with counts and check the ASV count again
ps <- phyloseq(otu_table(cnt, taxa_are_rows = FALSE),
               tax_table(as.matrix(tax)),
               phy_tree(tree_r))
cat("phyloseq ntaxa:", ntaxa(ps), "| nsamples:", nsamples(ps), "\n")
stopifnot(ntaxa(ps) == ncol(cnt))

## Figure 3: rooted tree, ASV IDs, scale bar, phylum colours
phylum <- tax[tree_r$tip.label, "Phylum"]
lev    <- names(sort(table(phylum), decreasing = TRUE))
pcol   <- setNames(c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#6B3FA0")[seq_along(lev)], lev)

draw_tree <- function() {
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
}
draw_tree()                                                   # show in RStudio
png(file.path(data_dir, "Figure3.png"), width = 7.2, height = 9, units = "in", res = 400)
draw_tree()
dev.off()
