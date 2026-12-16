# Annotate strict DMCs (|diff| >= 40 %, q < 1e-10) with genes within 5 kb (GALLO)
suppressPackageStartupMessages({ library(data.table); library(GALLO) })
cg  <- fread("results/tables/DMC_q0.01_diff20.csv")
dmc <- cg[abs(meth.diff) >= 40 & qvalue < 1e-10]
fwrite(dmc, "results/tables/DMC_strict_diff40_q1e-10.csv")
cat("Strict DMCs:", nrow(dmc), "\n")
mk  <- data.frame(CHR = as.character(dmc$chr), BP = dmc$start,
                  meth.diff = dmc$meth.diff, qvalue = dmc$qvalue)
gtf <- import_gff_gtf(db_file = "reference/Bos_taurus.ARS-UCD1.2.110.gtf", file_type = "gtf")
genes <- find_genes_qtls_around_markers(db_file = gtf, marker_file = mk, method = "gene",
                                        marker = "snp", interval = 5000, nThreads = 2)
fwrite(genes, "results/tables/DMC_genes_5kb.csv")
cat("DMC-gene pairs:", nrow(genes), "| unique genes:", length(unique(genes$gene_id)), "\n")
top <- genes[order(genes$qvalue), c("CHR","BP","meth.diff","qvalue","gene_name")]
print(head(unique(top), 25))
