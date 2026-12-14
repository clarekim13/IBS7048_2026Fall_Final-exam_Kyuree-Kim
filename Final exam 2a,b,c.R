## 0. Packages
for (p in c("tidyverse", "patchwork")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
suppressPackageStartupMessages({ library(tidyverse); library(patchwork) })

## 1. Data, matched by ID
data_dir <- "C:/Users/user/Downloads"
d    <- readRDS(file.path(data_dir, "exam_data.rds"))
cnt  <- d$counts
meta <- d$metadata[rownames(cnt), , drop = FALSE]
meta$sample     <- rownames(meta)
meta$depth      <- rowSums(cnt)
meta$log2_depth <- log2(meta$depth)

## Reference levels: Control and A
meta$diet  <- relevel(factor(meta$diet),  ref = "Control")
meta$batch <- relevel(factor(meta$batch), ref = "A")

## 2a. Alpha diversity --------------------------------------------------
meta$richness <- rowSums(cnt > 0)                     # ASVs with >= 1 read
p <- cnt / rowSums(cnt)                               # relative abundance
meta$shannon <- apply(p, 1, function(x) { x <- x[x > 0]; -sum(x * log(x)) })  # natural log

## Group summaries
meta %>% group_by(diet) %>%
  summarise(n = n(),
            rich_mean = mean(richness), rich_sd = sd(richness), rich_median = median(richness),
            sh_mean = mean(shannon), sh_sd = sd(shannon), sh_median = median(shannon)) %>%
  print(width = Inf)

meta %>% group_by(diet, batch) %>%
  summarise(n = n(), rich_mean = mean(richness), sh_mean = mean(shannon),
            depth_median = median(depth), .groups = "drop") %>%
  print(width = Inf)

cor(meta$richness, meta$log2_depth)   # richness vs depth
cor(meta$shannon,  meta$log2_depth)   # Shannon vs depth

## Figure 2
base <- theme_classic(base_size = 9) +
  theme(axis.text = element_text(size = 7, colour = "black"),
        plot.title = element_text(size = 9),
        plot.tag = element_text(face = "bold", size = 10))
bcol <- c(A = "#0072B2", B = "#D55E00")
bshp <- c(A = 16, B = 17)
pos  <- position_jitter(width = 0.15, height = 0, seed = 7048)

alpha_plot <- function(y, ylab, ttl) {
  ggplot(meta, aes(x = diet, y = .data[[y]])) +
    stat_summary(fun = median, geom = "crossbar", width = 0.5, linewidth = 0.4) +
    geom_point(aes(colour = batch, shape = batch), position = pos,
               size = 1.8, alpha = 0.85) +
    scale_colour_manual(values = bcol, name = "Batch") +
    scale_shape_manual(values = bshp, name = "Batch") +
    labs(x = NULL, y = ylab, title = ttl) + base
}
pR <- alpha_plot("richness", "Observed ASV richness", "Richness: Fiber slightly higher overall")
pS <- alpha_plot("shannon",  "Shannon diversity (ln)", "Shannon: Fiber lower")
fig2 <- (pR | pS) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a")
print(fig2)
ggsave(file.path(data_dir, "Figure2.png"), fig2, width = 7.2, height = 3.2, dpi = 400)

## 2b. Two linear models ------------------------------------------------
m1 <- lm(richness ~ diet, data = meta)
m2 <- lm(richness ~ diet + batch + log2_depth, data = meta)

## 2c. Coefficients, 95% CI, p-values -----------------------------------
summary(m1)
confint(m1)
summary(m2)
confint(m2)

## Fiber coefficient side by side
fiber_tab <- rbind(
  Model1 = c(coef(m1)["dietFiber"], confint(m1)["dietFiber", ],
             p = summary(m1)$coefficients["dietFiber", "Pr(>|t|)"]),
  Model2 = c(coef(m2)["dietFiber"], confint(m2)["dietFiber", ],
             p = summary(m2)$coefficients["dietFiber", "Pr(>|t|)"])
)
print(round(fiber_tab, 3))

## Depth: change in richness for a doubling of reads (= +1 in log2 depth)
coef(m2)["log2_depth"]
confint(m2)["log2_depth", ]

## Residual checks (Model 2)
shapiro.test(resid(m2))
tapply(resid(m2), meta$batch, sd)

## Figure S1: residuals vs fitted + normal Q-Q
rd <- data.frame(fitted = fitted(m2), resid = resid(m2), batch = meta$batch)
pa <- ggplot(rd, aes(fitted, resid)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE,
              colour = "grey50", linewidth = 0.5) +
  geom_point(aes(colour = batch, shape = batch), size = 1.8) +
  scale_colour_manual(values = bcol, name = "Batch") +
  scale_shape_manual(values = bshp, name = "Batch") +
  labs(x = "Fitted richness", y = "Residual",
       title = "Residuals vs fitted: no clear pattern") + base
pb <- ggplot(rd, aes(sample = resid)) +
  stat_qq(size = 1.5) + stat_qq_line(colour = "grey40") +
  labs(x = "Theoretical quantile", y = "Sample quantile",
       title = "Normal Q-Q of residuals") + base
figS1 <- (pa | pb) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a")
print(figS1)
ggsave(file.path(data_dir, "FigureS1.png"), figS1, width = 7.2, height = 3.2, dpi = 400)
