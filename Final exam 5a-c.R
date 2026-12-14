for (p in c("tidyverse", "patchwork", "ggrepel")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
suppressPackageStartupMessages({ library(tidyverse); library(patchwork); library(ggrepel) })

data_dir <- "C:/Users/user/Downloads"
d    <- readRDS(file.path(data_dir, "exam_data.rds"))
cnt  <- d$counts
tax  <- d$taxonomy[colnames(cnt), , drop = FALSE]
meta <- d$metadata[rownames(cnt), , drop = FALSE]
meta$diet  <- relevel(factor(meta$diet),  ref = "Control")
meta$batch <- relevel(factor(meta$batch), ref = "A")
meta$log2_depth <- log2(rowSums(cnt))

## 5a. Family counts -> +0.5 -> ln -> centre within mouse (CLR)
famc <- t(rowsum(t(cnt), tax$Family))          # mice x 17 families
sum(famc == 0)                                  # zero counts
sort(colSums(famc == 0), decreasing = TRUE)     # zeros per family
lc  <- log(famc + 0.5)
clr <- lc - rowMeans(lc)

## 5b. One model per family + BH
res <- map_dfr(colnames(clr), function(f) {
  fit <- lm(clr[, f] ~ diet + batch + log2_depth, data = meta)
  ci  <- confint(fit)["dietFiber", ]
  tibble(Family = f,
         beta = unname(coef(fit)["dietFiber"]), lwr = ci[1], upr = ci[2],
         p = summary(fit)$coefficients["dietFiber", "Pr(>|t|)"])
}) %>%
  mutate(q = p.adjust(p, method = "BH")) %>%
  arrange(q)
print(res, n = Inf)
sum(res$q < 0.05)

## 5c. exp(beta) for the smallest-q family
top <- res$Family[1]
exp(c(beta = res$beta[1], lwr = res$lwr[1], upr = res$upr[1]))

## Figure 5
base <- theme_classic(base_size = 9) +
  theme(axis.text = element_text(size = 7, colour = "black"),
        plot.title = element_text(size = 9),
        plot.tag = element_text(face = "bold", size = 10))
res$sig <- res$q < 0.05

pa <- ggplot(res, aes(beta, -log10(q))) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey50") +
  geom_vline(xintercept = 0, colour = "grey85") +
  geom_point(aes(colour = sig), size = 2) +
  geom_text_repel(data = filter(res, sig), aes(label = Family), size = 2.8, seed = 7048) +
  scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = "#D55E00"), guide = "none") +
  labs(x = "Fiber coefficient (CLR units)", y = expression(-log[10](q)),
       title = "2 of 17 families differ at q < 0.05") + base

df <- data.frame(clr = clr[, top], meta[rownames(clr), c("diet", "batch")])
pb <- ggplot(df, aes(diet, clr)) +
  geom_boxplot(outlier.shape = NA, width = 0.5) +
  geom_point(aes(colour = batch, shape = batch),
             position = position_jitter(width = 0.12, height = 0, seed = 7048), size = 1.6) +
  scale_colour_manual(values = c(A = "#0072B2", B = "#E69F00"), name = "Batch") +
  scale_shape_manual(values = c(A = 16, B = 17), name = "Batch") +
  labs(x = NULL, y = paste(top, "CLR"), title = paste(top, "higher in Fiber")) + base

fig5 <- (pa | pb) + plot_layout(widths = c(1.3, 1)) + plot_annotation(tag_levels = "a")
print(fig5)
ggsave(file.path(data_dir, "Figure5.png"), fig5, width = 7.2, height = 3.2, dpi = 400)
