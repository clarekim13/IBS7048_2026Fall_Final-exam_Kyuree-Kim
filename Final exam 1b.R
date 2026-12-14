## 0. Packages
for (p in c("tidyverse", "patchwork", "scales")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
suppressPackageStartupMessages({ library(tidyverse); library(patchwork) })

## 1. Read data and match by ID
data_dir <- "C:/Users/user/Downloads"
d    <- readRDS(file.path(data_dir, "exam_data.rds"))
cnt  <- d$counts
meta <- d$metadata[rownames(cnt), , drop = FALSE]   # match samples by ID
tax  <- d$taxonomy[colnames(cnt), , drop = FALSE]   # match ASVs by ID
meta$sample <- rownames(meta)
meta$depth  <- rowSums(cnt)

## Median depth by batch and diet (numbers for the answer)
meta %>% group_by(batch, diet) %>%
  summarise(n = n(), median_depth = median(depth), .groups = "drop") %>%
  print()

## 2. Relative abundance per mouse, summed to family
rel <- sweep(cnt, 1, rowSums(cnt), "/")
fam <- t(rowsum(t(rel), tax$Family))                # mice x families

## Rank families by mean relative abundance across mice
fam_mean <- sort(colMeans(fam), decreasing = TRUE)
print(round(fam_mean * 100, 1))
top6 <- names(fam_mean)[1:6]

## Top 6 + Other, long format
fam_long <- as.data.frame(fam) %>%
  rownames_to_column("sample") %>%
  pivot_longer(-sample, names_to = "Family", values_to = "rel") %>%
  mutate(Family = if_else(Family %in% top6, Family, "Other")) %>%
  group_by(sample, Family) %>%
  summarise(rel = sum(rel), .groups = "drop") %>%
  left_join(meta, by = "sample") %>%
  mutate(Family = factor(Family, levels = c(top6, "Other")))

## Group means in % (numbers for the answer)
fam_long %>% group_by(diet, batch, Family) %>%
  summarise(mean_pct = round(mean(rel) * 100, 1), .groups = "drop") %>%
  pivot_wider(names_from = Family, values_from = mean_pct) %>%
  print(width = Inf)

## Order mice within each group by the most abundant family
ord <- fam_long %>% filter(Family == top6[1]) %>%
  arrange(diet, batch, desc(rel)) %>% pull(sample)
fam_long$sample <- factor(fam_long$sample, levels = ord)

## 3. Plot settings
pal <- setNames(c("#0072B2", "#E69F00", "#009E73", "#CC79A7",
                  "#56B4E9", "#D55E00", "grey75"), c(top6, "Other"))
base <- theme_classic(base_size = 9) +
  theme(axis.text = element_text(size = 7, colour = "black"),
        strip.background = element_blank(),
        plot.tag = element_text(face = "bold", size = 10))
batch_lab <- labeller(batch = function(x) paste("Batch", x))

## Panel a: read depth by diet within each batch
pA <- ggplot(meta, aes(x = diet, y = depth, shape = diet)) +
  geom_point(position = position_jitter(width = 0.12, height = 0, seed = 7048),
             size = 1.6, alpha = 0.8, colour = "grey20") +
  stat_summary(fun = median, geom = "crossbar", width = 0.45, linewidth = 0.4) +
  facet_wrap(~ batch, labeller = batch_lab) +
  scale_y_log10(breaks = c(3000, 5000, 10000, 20000),
                labels = c("3k", "5k", "10k", "20k")) +
  scale_shape_manual(values = c(Control = 16, Fiber = 17), guide = "none") +
  labs(x = NULL, y = "Reads per sample (log scale)",
       title = "Read depth is ~2.5x higher in batch B than in A") +
  base

## Panel b: one stacked bar per mouse, grouped by diet and batch
pB <- ggplot(fam_long, aes(x = sample, y = rel, fill = Family)) +
  geom_col(width = 0.95) +
  facet_grid(~ diet + batch, scales = "free_x", space = "free_x",
             labeller = batch_lab) +
  scale_fill_manual(values = pal) +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent) +
  labs(x = "Mouse (one bar each)", y = "Relative abundance",
       title = "Family composition per mouse, top 6 families by mean relative abundance") +
  base +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, size = 5),
        legend.key.size = unit(3, "mm"))

## 4. Combine and save
fig1 <- pA / pB + plot_layout(heights = c(1, 1.5)) +
  plot_annotation(tag_levels = "a")
print(fig1)
ggsave(file.path(data_dir, "Figure1.png"), fig1,
       width = 7.2, height = 6.2, dpi = 400)
