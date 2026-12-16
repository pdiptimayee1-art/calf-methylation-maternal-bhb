# QTL enrichment (GALLO): are some traits over-represented near strict DMCs?
suppressPackageStartupMessages({ library(data.table); library(GALLO) })
qtl <- import_gff_gtf(db_file = "reference/QTLdb_cattleARS_UCD2.gff", file_type = "gff")
cc  <- grep("^chr$", names(qtl), ignore.case = TRUE, value = TRUE)[1]
qtl[[cc]] <- sub("^Chr\\.", "", qtl[[cc]])
hits <- as.data.frame(fread("results/tables/DMC_QTL_50kb.csv"))
enr <- qtl_enrich(qtl_db = qtl, qtl_file = hits, qtl_type = "Name",
                  enrich_type = "genome", padj = "fdr", nThreads = 2)
pc  <- grep("adj", names(enr), value = TRUE)[1]
enr <- enr[order(enr[[pc]]), ]
fwrite(enr, "results/tables/QTL_enrichment.csv")
cat("Columns:", names(enr), "\n")
cat("Traits enriched at FDR < 0.05:", sum(enr[[pc]] < 0.05, na.rm = TRUE), "\n\n")
print(head(enr, 15))
