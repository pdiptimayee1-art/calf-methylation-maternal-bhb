# Permutation test: are strict DMCs nearer to trait QTL than random tested CpGs?
suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
set.seed(2026)
q <- fread(cmd = "grep -v '^#' reference/QTLdb_cattleARS_UCD2.gff", sep = "\t", header = FALSE, quote = "")
q[, chr := sub("^Chr\\.", "", V1)]
q[, trait := sub("^.*?Name=([^;]*).*$", "\\1", V9, perl = TRUE)]
q <- q[!is.na(V4) & !is.na(V5)]
qgr <- GRanges(q$chr, IRanges(pmax(1, q$V4 - 50000), q$V5 + 50000))   # QTL +/- 50 kb
cg  <- fread("data/processed/GSE175855_all_CG_analysis.csv.gz")
dmc <- fread("results/tables/DMC_strict_diff40_q1e-10.csv")
count_traits <- function(chr, pos) {   # number of CpGs with >= 1 QTL of each trait within 50 kb
  gr <- GRanges(as.character(chr), IRanges(pos, width = 1))
  h  <- suppressWarnings(findOverlaps(gr, qgr))
  unique(data.table(i = queryHits(h), trait = q$trait[subjectHits(h)]))[, .N, by = trait]
}
obs <- count_traits(dmc$chr, dmc$start); setnames(obs, "N", "observed")
traits <- obs[observed >= 10, trait]
nperm <- 1000
perm <- matrix(0, nperm, length(traits), dimnames = list(NULL, traits))
for (p in seq_len(nperm)) {
  s <- sample(nrow(cg), nrow(dmc))
  r <- count_traits(cg$chr[s], cg$start[s])
  m <- match(traits, r$trait); perm[p, ] <- ifelse(is.na(m), 0, r$N[m])
  if (p %% 100 == 0) cat("permutation", p, "of", nperm, "\n")
}
o <- obs[match(traits, trait), observed]
res <- data.table(trait = traits, observed = o, expected = colMeans(perm),
                  p_perm = (colSums(perm >= rep(o, each = nperm)) + 1) / (nperm + 1))
res[, fold := observed / expected][, fdr := p.adjust(p_perm, "BH")]
setorder(res, p_perm, -fold)
fwrite(res, "results/tables/QTL_permutation_test.csv")
cat("\nTraits tested:", nrow(res), "| FDR < 0.05:", sum(res$fdr < 0.05), "\n\n")
print(head(res[, .(trait, observed, expected = round(expected, 1), fold = round(fold, 2), p_perm, fdr = signif(fdr, 2))], 20))
