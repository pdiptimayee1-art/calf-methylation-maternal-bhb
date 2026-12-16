suppressPackageStartupMessages(library(data.table))
d <- fread("results/tables/DMC_in_bsseq_DMR.csv")
d <- d[!is.na(SYMBOL) & !grepl("^bta-mir|rRNA|^U[0-9]|7SK|SRP|RNaseP", SYMBOL)]
d[, diff_high_minus_low := -meth.diff]
t1 <- d[order(qvalue)][!duplicated(SYMBOL), .(Gene = SYMBOL, Chr = chr, Position = start,
        Diff_high_minus_low = round(diff_high_minus_low, 1), q = signif(qvalue, 2),
        Location = sub(" \\(.*", "", annotation))]
key <- c("ETFDH","ACSM2B","SUCLA2","PFKFB3","HACD2","HACD4","FNIP1","FNIP2","STRADA",
         "JAK2","STAT3","OSMR","MPL","ITPR2","STIM2","TRPC6","GNA14","RGS2")
fwrite(t1, "results/tables/Table1_all_concordant_genes.csv")
cat("TABLE 1 (key genes)\n"); print(t1[Gene %in% key][order(match(Gene, key))])
cat("\nAll concordant named genes:", nrow(t1), "\n")
p <- fread("results/tables/QTL_permutation_test.csv")
cat("\nTABLE 2\n"); print(p[fdr < 0.05, .(trait, observed, expected = round(expected, 1), fold = round(fold, 2), p_perm = signif(p_perm, 2), fdr = signif(fdr, 2))])
cat("\nLuteal activity:\n"); print(p[grepl("Luteal", trait)])
