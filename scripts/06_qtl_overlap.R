# CattleQTLdb QTL within 50 kb of strict DMCs (GALLO)
suppressPackageStartupMessages({ library(data.table); library(GALLO) })
dmc <- fread("results/tables/DMC_strict_diff40_q1e-10.csv")
mk  <- data.frame(CHR = as.character(dmc$chr), BP = dmc$start,
                  meth.diff = dmc$meth.diff, qvalue = dmc$qvalue)
qtl <- import_gff_gtf(db_file = "reference/QTLdb_cattleARS_UCD2.gff", file_type = "gff")
cat("QTL columns:", names(qtl), "\n")
cc <- grep("^chr$", names(qtl), ignore.case = TRUE, value = TRUE)[1]
qtl[[cc]] <- sub("^Chr\\.", "", qtl[[cc]])
cat("Chromosome column:", cc, "| examples:", head(unique(qtl[[cc]])), "\n")
hits <- find_genes_qtls_around_markers(db_file = qtl, marker_file = mk, method = "qtl",
                                       marker = "snp", interval = 50000, nThreads = 2)
fwrite(hits, "results/tables/DMC_QTL_50kb.csv")
cat("DMC-QTL pairs:", nrow(hits), "| DMCs with >=1 QTL:", nrow(unique(hits[, c("CHR","BP")])), "of", nrow(mk), "\n\n")
cat("QTL classes:\n"); print(sort(table(hits$QTL_type), decreasing = TRUE))
cat("\nTop 15 traits:\n"); print(head(sort(table(hits$Name), decreasing = TRUE), 15))
