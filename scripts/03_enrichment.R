# GO/KEGG/Reactome enrichment of DMC genes vs a background of genes near tested CpGs
suppressPackageStartupMessages({ library(data.table); library(rtracklayer)
  library(GenomicRanges); library(gprofiler2); library(ggplot2) })

# Background: protein-coding genes (+/- 5 kb) overlapping any tested CpG
gtf   <- import("reference/Bos_taurus.ARS-UCD1.2.110.gtf", feature.type = "gene")
genes <- gtf[gtf$gene_biotype == "protein_coding"]
g5k   <- suppressWarnings(trim(genes + 5000))
cg    <- fread("data/processed/GSE175855_all_CG_analysis.csv.gz")
cpg   <- GRanges(as.character(cg$chr), IRanges(cg$start, width = 1))
bg    <- unique(genes$gene_id[queryHits(suppressWarnings(findOverlaps(g5k, cpg)))])

# Foreground: genes near strict DMCs (from script 02)
fg <- intersect(unique(fread("results/tables/DMC_genes_5kb.csv")$gene_id), bg)
cat("Background genes:", length(bg), "| DMC genes:", length(fg), "\n")

res <- gost(query = fg, organism = "btaurus", custom_bg = bg, domain_scope = "custom",
            sources = c("GO:BP", "KEGG", "REAC"), correction_method = "g_SCS",
            user_threshold = 0.05)
if (is.null(res)) { cat("No significantly enriched terms at adjusted P < 0.05\n"); quit(save = "no") }

tab <- as.data.table(res$result)[, .(source, term_id, term_name, p_value, term_size, intersection_size)]
setorder(tab, p_value)
fwrite(tab, "results/tables/enrichment_gprofiler.csv")
print(head(tab, 20))

top <- head(tab, 15)
p <- ggplot(top, aes(reorder(term_name, -log10(p_value)), -log10(p_value), fill = source)) +
  geom_col() + coord_flip() + labs(x = NULL, y = expression(-log[10](adjusted~P))) + theme_bw()
ggsave("results/figures/enrichment_top15.png", p, width = 9, height = 5, dpi = 300)
cat("Done.\n")
