# Explore genome-wide differential CpG methylation (GSE175855, 4 high- vs 4 low-BHB dams' calves)
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })

cg <- fread("data/processed/GSE175855_all_CG_analysis.csv.gz")
setnames(cg, 1, "id")
cg[, chr := as.character(chr)]
cat("CpGs tested:", nrow(cg), "\n")

# Significant DMCs: q < 0.01 and |difference| >= 20 %
sig <- cg[qvalue < 0.01 & abs(meth.diff) >= 20]
cat("DMCs (q<0.01, |diff|>=20%):", nrow(sig),
    "| higher in group 1:", sum(sig$meth.diff > 0),
    "| lower in group 1:", sum(sig$meth.diff < 0), "\n")
fwrite(sig, "results/tables/DMC_q0.01_diff20.csv")

# Manhattan plot (autosomes 1-29 and X)
auto <- c(as.character(1:29), "X")
m <- cg[chr %in% auto]
m[, chr := factor(chr, levels = auto)]
setorder(m, chr, start)
off <- m[, .(len = max(start)), by = chr][, offset := cumsum(shift(as.numeric(len), fill = 0))]
m <- merge(m, off[, .(chr, offset)], by = "chr")
m[, pos := start + offset][, logq := -log10(pmax(qvalue, 1e-300))]
ax <- m[, .(mid = (min(pos) + max(pos)) / 2), by = chr]

p1 <- ggplot(m, aes(pos, logq, colour = as.integer(chr) %% 2 == 0)) +
  geom_point(size = 0.3) +
  scale_colour_manual(values = c("grey35", "steelblue")) +
  geom_hline(yintercept = 2, linetype = 2, colour = "red") +
  scale_x_continuous(breaks = ax$mid, labels = ax$chr) +
  labs(x = "Chromosome", y = expression(-log[10](q)),
       title = "Differential CpG methylation in calf blood: high- vs low-BHB dams") +
  theme_bw() + theme(legend.position = "none", panel.grid = element_blank())
ggsave("results/figures/manhattan_DMC.png", p1, width = 12, height = 4, dpi = 300)

# Volcano plot
cg[, sig := qvalue < 0.01 & abs(meth.diff) >= 20]
p2 <- ggplot(cg, aes(meth.diff, -log10(pmax(qvalue, 1e-300)), colour = sig)) +
  geom_point(size = 0.3) +
  scale_colour_manual(values = c("grey70", "firebrick")) +
  labs(x = "Methylation difference (%)", y = expression(-log[10](q))) +
  theme_bw() + theme(legend.position = "none")
ggsave("results/figures/volcano_DMC.png", p2, width = 6, height = 5, dpi = 300)

# DMCs per chromosome
p3 <- ggplot(sig[chr %in% auto], aes(factor(chr, levels = auto))) +
  geom_bar(fill = "steelblue") + labs(x = "Chromosome", y = "Number of DMCs") + theme_bw()
ggsave("results/figures/DMC_per_chromosome.png", p3, width = 9, height = 4, dpi = 300)
cat("Done. Figures in results/figures/\n")
