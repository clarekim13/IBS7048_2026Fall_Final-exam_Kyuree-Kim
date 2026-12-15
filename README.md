# IBS7048 2026 Final exam

Reproducible R analysis for the final exam

## Repository layout

```
data/                     supplied data (exam_data.rds, asv.fasta, README.txt)
scripts/final_analysis.R  the whole analysis, Problems 1–6
figures/                  Figure1–Figure5 and FigureS1 (residual plot)
results/                  rooted Newick tree, results tables, sessionInfo.txt
```

| File | Content |
|---|---|
| `figures/Figure1.png` | Read depth by diet and batch; family composition per mouse |
| `figures/Figure2.png` | Observed richness and Shannon diversity by diet |
| `figures/FigureS1.png` | Residuals vs fitted and Q-Q plot (richness model 2) |
| `figures/Figure3.png` | Midpoint-rooted NJ tree coloured by phylum |
| `figures/Figure4.png` | PCoA: Bray–Curtis, weighted and unweighted UniFrac |
| `figures/Figure5.png` | Volcano plot; Muribaculaceae CLR by diet |
| `results/asv_tree_rooted.nwk` | Rooted tree (Newick) |
| `results/Table2_model1.csv`, `Table2_model2.csv` | Richness models |
| `results/Table4c_permanova_*.csv` | PERMANOVA tables |
| `results/Table4d_betadisper.txt` | Dispersion test |
| `results/Table4e_permanova_rarefied_unweighted.csv` | PERMANOVA after one rarefaction |
| `results/Table5_family_clr_models.csv` | Family CLR models with BH q-values |
| `results/sessionInfo.txt` | R and package versions |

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
   or `Rscript scripts/final_analysis.R` from a terminal.

**Run order:** there is only one script, so run `scripts/final_analysis.R` from top to bottom (Problems 1 → 6).
It writes every figure to `figures/` and every table to `results/`.

## Seeds

| Step | Seed |
|---|---|
| Tree alignment (Problem 3a) | `set.seed(7048)` before `AlignSeqs` |
| UniFrac distances (Problem 4a) | `set.seed(7048)` before each call |
| PERMANOVA, 999 permutations within batch (4c, 4e) | `set.seed(7048)` before each `adonis2` |
| Dispersion test, 999 permutations (4d) | `set.seed(7048)` before `permutest` |
| Single rarefaction to minimum depth (4e) | `set.seed(7048)` immediately before `vegan::rrarefy` |
| Jittered points and label placement in figures | `seed = 7048` |

## Main methods

- Tree: DECIPHER `AlignSeqs` → phangorn `dist.ml` (JC69) → `NJ` → negative branch lengths set to 0 → `midpoint` root.
- Distances: Bray–Curtis on relative abundances; normalized weighted and unweighted UniFrac (phyloseq) on counts; presence = ≥ 1 read.
- PERMANOVA: `adonis2(D ~ batch + log2_depth + diet, by = "terms", permutations = 999, strata = batch)`.
- Differential abundance: family counts + 0.5 → natural log → centred within each mouse (CLR); `lm(clr ~ diet + batch + log2_depth)` per family; Benjamini–Hochberg q-values.

## Package versions

| Package | Version |
|---|---|
| R | [4.6.1] |
| tidyverse | [2.0.0] |
| patchwork | [1.3.2] |
| vegan | [2.7.6] |
| ape | [5.8.1] |
| phangorn | [2.12.1] |
| ggrepel | [0.9.8] |
| phyloseq | [1.56.0] |
| Biostrings | [2.80.2] |
| DECIPHER | [3.8.1] |

Full details: `results/sessionInfo.txt` 
