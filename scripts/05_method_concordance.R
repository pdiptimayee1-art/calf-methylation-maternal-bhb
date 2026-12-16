# Agreement between methylKit strict DMCs and the authors' bsseq DMRs
suppressPackageStartupMessages({ library(data.table); library(readxl); library(GenomicRanges) })
dmr <- as.data.table(read_excel("data/processed/GSE175855_DMR_DMC_by_BSSEQ_package.xlsx"))
dmc <- fread("results/tables/DMC_strict_diff40_q1e-10.csv")
gr_dmr <- GRanges(as.character(dmr$seqnames), IRanges(dmr$start, dmr$end))
gr_dmc <- GRanges(as.character(dmc$chr), IRanges(dmc$start, width = 1))
hits <- findOverlaps(gr_dmc, gr_dmr)
cat("Strict DMCs:", length(gr_dmc),
    "| inside a bsseq DMR:", length(unique(queryHits(hits))), "\n")
cat("bsseq DMRs containing >=1 strict DMC:", length(unique(subjectHits(hits))), "of", nrow(dmr), "\n")
# methylKit meth.diff = low - high; bsseq meanDiff = high - low, so signs should be opposite
pair <- data.table(mk = dmc$meth.diff[queryHits(hits)], bs = dmr$meanDiff[subjectHits(hits)])
cat("Direction agreement:", round(100 * mean(sign(pair$mk) == -sign(pair$bs)), 1), "% of", nrow(pair), "pairs\n")
cat("Correlation of effect sizes (methylKit vs -bsseq):", round(cor(pair$mk, -100 * pair$bs), 2), "\n")
out <- cbind(dmc[queryHits(hits)], dmr[subjectHits(hits), .(dmr_start = start, dmr_end = end, meanDiff, SYMBOL, annotation)])
fwrite(out, "results/tables/DMC_in_bsseq_DMR.csv")
cat("\nGenes with DMCs inside bsseq DMRs:\n"); print(sort(unique(na.omit(out$SYMBOL))))
