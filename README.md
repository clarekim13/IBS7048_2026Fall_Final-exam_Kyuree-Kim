# IBS7048 2026 Fall – Final exam: high-fiber diet and the mouse gut microbiome

Reproducible R analysis for the final exam (simulated counts, 48 mice, Control vs Fiber, extraction batches A/B).

## Repository layout

```
data/                     supplied data (exam_data.rds, asv.fasta, README.txt)
scripts/final_analysis.R  the whole analysis, Problems 1–6
figures/                  Figure1–Figure5 and FigureS1 (residual plot)
results/                  rooted Newick tree, results tables (.csv), sessionInfo.txt
```

| File | Content |
|---|---|
| `figures/Figure1.png` | Read depth by diet within batch; family composition per mouse (top 6 + Other) |
| `figures/Figure2.png` | Observed ASV richness and Shannon diversity by diet, coloured by batch |
| `figures/FigureS1.png` | Residuals vs fitted and normal Q-Q plot for richness model 2 |
| `figures/Figure3.png` | Midpoint-rooted NJ tree (JC69), tips coloured by phylum |
| `figures/Figure4.png` | PCoA of Bray–Curtis, weighted UniFrac and unweighted UniFrac |
| `figures/Figure5.png` | Volcano plot of family CLR models; Muribaculaceae CLR by diet |
| `results/asv_tree_rooted.nwk` | Rooted tree in Newick format |
| `results/Table1a_*.csv` | ID checks, read depth by diet and batch |
| `results/Table1b_*.csv` | Family mean relative abundance |
| `results/Table2a_*.csv` | Alpha-diversity group summaries |
| `results/Table2c_*.csv` | Richness models 1 (diet only) and 2 (diet + batch + log2 depth) |
| `results/Table3b_tree_checks.csv` | Tree checks (rooted, finite, nonnegative, tips match counts) |
| `results/Table4b_pcoa_eigenvalues.csv` | Negative eigenvalues and axis percentages |
| `results/Table4c_*.csv` | PERMANOVA tables and diet summary |
| `results/Table4d_betadisper.csv` | Dispersion test (weighted UniFrac) |
| `results/Table4e_*.csv` | PERMANOVA after one rarefaction; comparison with unrarefied |
| `results/Table5_family_clr_models.csv` | Family CLR models with Benjamini–Hochberg q-values |
| `results/sessionInfo.txt` | Exact R and package versions used |

## How to reproduce

1. Clone or download this repository and open R in the repository root (the folder that contains `data/`).
2. Install the packages once:
   ```r
   install.packages(c("tidyverse", "patchwork", "vegan", "ape", "phangorn", "ggrepel"))
   if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
   BiocManager::install(c("phyloseq", "Biostrings", "DECIPHER"))
   ```
3. Run:
   ```r
   source("scripts/final_analysis.R")
   ```
   or `Rscript scripts/final_analysis.R` from a terminal. A full run takes under a minute.

**Run order:** there is only one script, so run `scripts/final_analysis.R` from top to bottom (Problems 1 → 6).
It writes every figure to `figures/` and every table to `results/`.

## Seeds

| Step | Seed |
|---|---|
| Sequence alignment (Problem 3a) | `set.seed(7048)` before `DECIPHER::AlignSeqs` |
| UniFrac distances (Problem 4a, 4e) | `set.seed(7048)` before each `phyloseq::UniFrac` call |
| PERMANOVA, 999 permutations within batch (4c, 4e) | `set.seed(7048)` before each `adonis2` |
| Dispersion test, 999 unrestricted permutations (4d) | `set.seed(7048)` before `permutest` |
| Single rarefaction to minimum depth (4e) | `set.seed(7048)` immediately before `vegan::rrarefy` |
| Jittered points and label placement in figures | `seed = 7048` |

## Main methods

- **IDs:** samples and ASVs matched by ID across counts, metadata, taxonomy and FASTA (same sets, different order → reordered by ID).
- **Alpha diversity:** observed richness = ASVs with ≥ 1 read; Shannon with natural log; `lm(richness ~ diet)` and `lm(richness ~ diet + batch + log2_depth)` with Control and batch A as references.
- **Tree:** DECIPHER `AlignSeqs` → phangorn `dist.ml` (JC69) → `NJ` → negative branch lengths set to 0 → `midpoint` root.
- **Distances:** Bray–Curtis on relative abundances; normalized weighted and unweighted UniFrac (phyloseq) on counts; presence = ≥ 1 read. PCoA by `cmdscale`, no correction for negative eigenvalues; axis % = eigenvalue / sum of positive eigenvalues.
- **PERMANOVA:** `adonis2(D ~ batch + log2_depth + diet, by = "terms", permutations = 999, strata = batch)`.
- **Differential abundance:** family counts + 0.5 → natural log → centred within each mouse (CLR); `lm(clr ~ diet + batch + log2_depth)` per family; Benjamini–Hochberg q-values.

## Package versions

| Package | Version |
|---|---|
| R | 4.6.1 |
| tidyverse | 2.0.0 |
| ggplot2 | 4.0.3 |
| patchwork | 1.3.2 |
| ggrepel | 0.9.8 |
| vegan | 2.7.6 |
| ape | 5.8.1 |
| phangorn | 2.12.1 |
| phyloseq | 1.56.0 |
| Biostrings | 2.80.0 |
| DECIPHER | 3.8.0 |

Full details: `results/sessionInfo.txt` 
