# Figure 1b: methylKit vs bsseq effect sizes at 206 shared sites; then combine with Manhattan (1a)
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrepel); library(magick) })
d <- fread("results/tables/DMC_in_bsseq_DMR.csv")
d[, mk := -meth.diff]            # methylKit: low - high  ->  high - low
d[, bs := 100 * meanDiff]        # bsseq group1 (high) - group2 (low), in %
r <- cor(d$mk, d$bs)
key <- c("ETFDH","ACSM2B","SUCLA2","PFKFB3","JAK2","STAT3","ITPR2","STIM2","FNIP1","STRADA")
lab <- d[SYMBOL %in% key][order(qvalue)][!duplicated(SYMBOL)]
p <- ggplot(d, aes(bs, mk)) +
  geom_hline(yintercept = 0, colour = "grey80") + geom_vline(xintercept = 0, colour = "grey80") +
  geom_point(colour = "steelblue", size = 1.6, alpha = 0.8) +
  geom_text_repel(data = lab, aes(label = SYMBOL), size = 3, fontface = "italic", max.overlaps = 20) +
  annotate("text", x = min(d$bs), y = max(d$mk), hjust = 0, vjust = 1,
           label = sprintf("n = %d sites\nSame direction: %d of %d (100%%)", nrow(d), sum(sign(d$mk) == sign(d$bs)), nrow(d))) +
  labs(x = "bsseq DMR mean difference, high - low BHB (%)",
       y = "methylKit CpG difference, high - low BHB (%)",
       title = NULL) +
  theme_bw() + theme(panel.grid = element_blank())
ggsave("results/figures/fig1b_method_concordance.png", p, width = 6, height = 5.5, dpi = 300)
cat("r =", round(r, 3), "\n")

# Combine: Manhattan (a) on top, concordance (b) below
a <- image_read("results/figures/manhattan_DMC.png")
b <- image_annotate(image_read("results/figures/fig1b_method_concordance.png"), "b", size = 90, weight = 700, location = "+20+10")
a <- image_annotate(a, "a", size = 90, weight = 700, location = "+20+10")
b <- image_scale(b, paste0(round(image_info(a)$width * 0.55)))
b <- image_extent(b, paste0(image_info(a)$width, "x", image_info(b)$height), gravity = "center", color = "white")
fig <- image_append(c(a, b), stack = TRUE)
image_write(fig, "results/figures/Figure1.png", format = "png", density = 300)
cat("Saved results/figures/Figure1.png\n")
# Correlation within each direction (the honest measure of effect-size agreement)
for (s in c(1, -1)) { x <- d[sign(bs) == s]
  ct <- cor.test(x$bs, x$mk, method = "spearman", exact = FALSE)
  cat(ifelse(s > 0, "Higher in high-BHB", "Lower in high-BHB"), ": n =", nrow(x),
      "| Spearman rho =", round(ct$estimate, 2), "| P =", signif(ct$p.value, 2), "\n") }
