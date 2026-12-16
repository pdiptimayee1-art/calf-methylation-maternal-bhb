# Maternal metabolic stress and calf blood DNA methylation (re-analysis of GSE175855)

Re-analysis of published whole-genome bisulfite sequencing (WGBS) results from the blood of
8 newborn Holstein calves: 4 born to dams with high blood BHB (metabolic stress) and 4 to dams
with low BHB (GEO [GSE175855](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE175855);
Zhang et al., 2022, *Epigenetics* 17:705-714).

**Question:** does maternal metabolic stress leave DNA methylation differences in the calf at birth,
and which genes and pathways are near them?

![Manhattan plot](results/figures/manhattan_DMC.png)

## What I did
1. Explored the authors' genome-wide single-CpG methylKit results (742,978 CpGs): Manhattan,
   volcano and per-chromosome plots (`scripts/01_explore_dmc.R`).
2. Chose a strict threshold, |methylation difference| >= 40 % and q < 1e-10 (the authors' volcano
   cut-offs), because with 4 vs 4 animals single-CpG q-values are likely inflated.
3. Annotated DMCs with Ensembl genes (ARS-UCD1.2, release 110) within 5 kb using GALLO
   (`scripts/02_annotate_genes.R`).
4. Tested GO:BP, KEGG and Reactome enrichment with g:Profiler against a **background of genes near
   tested CpGs**, not the whole genome (`scripts/03_enrichment.R`).

## Results
| Step | Result |
|---|---|
| CpGs tested | 742,978 |
| q < 0.01 and \|diff\| >= 20 % | 29,260 |
| Strict DMCs (q < 1e-10, \|diff\| >= 40 %) | 3,746 |
| Genes within 5 kb of strict DMCs | 1,099 (most DMCs are intergenic) |
| Enriched pathways (adj. P < 0.05) | KEGG Glutamatergic synapse; KEGG Long-term depression |

Top candidate genes include *ACSM2B* (fatty-acid activation), *ITPR2* and *STIM2* (calcium
signalling) and *DOCK4*. The two enriched KEGG pathways share G-protein and calcium-signalling
genes. Unlike the original report, metabolism pathways were not enriched with this stricter
threshold and background.

## Limitations
- Only 4 calves per group; single-CpG tests without strong overdispersion control inflate significance.
- Analysis starts from published summary statistics, not raw reads; per-calf methylation was not available.
- Blood is a mixture of cell types; cell-composition effects cannot be excluded.
- Direction was inferred, not stated in the data files: the authors' bsseq DMR table (1,861 DMRs, as in the paper) shows most promoter DMRs higher in group 1 (129 vs 69), matching the paper's "promoter DMRs mostly hypermethylated" in calves of high-BHB dams; a DMR shared with the methylKit file (TEX10) has the opposite sign, so in methylKit meth.diff = low BHB minus high BHB (negative = higher in calves of high-BHB dams).
- Associations only: no gene-expression validation.

## Next steps
Re-process raw reads (SRA SRP322041) with Bismark, model calf-level variation, overlap DMCs with
CattleQTLdb QTL, and integrate with RNA-seq from the same animals.

## Reproduce
Conda environment with methylKit, GALLO, rtracklayer, GenomicRanges, gprofiler2, data.table, ggplot2.
Run scripts in `scripts/` in order from the repository root.

*Author: Diptimayee Panda, DVM, M.V.Sc. (Animal Genetics and Breeding)*

## Raw-read pipeline demo (one calf)
To show the full WGBS workflow, 2 million read pairs from calf 2258 (high BHB, SRR14695690)
were processed with Trim Galore and Bismark against BTA19 only (`scripts/04_bismark_demo.sh`).

| QC measure | Value |
|---|---|
| Read pairs analysed | 1,983,649 |
| Mapping efficiency (BTA19 only, expected ~2-3 %) | 2.6 % |
| Duplicates removed | 3.9 % |
| CpG methylation | 67.2 % |
| CHG / CHH methylation (bisulfite conversion ~99.3 %) | 0.7 % / 0.7 % |
| BTA19 CpGs covered (>= 1 read) | 79,756 |

Coverage from this subset is too low for per-CpG statistics; it demonstrates the pipeline and QC.
Sequencing depth also varies more than six-fold between calves (74-476 M reads), which affects
which CpGs can be compared across animals.

## QTL overlap and enrichment (CattleQTLdb, ARS-UCD1.2)
Strict DMCs were overlapped with CattleQTLdb QTL within 50 kb (most QTLdb entries are single-SNP
positions) and tested for enrichment with GALLO (`scripts/06_qtl_overlap.R`, `scripts/07_qtl_enrichment.R`).
13,948 DMC-QTL pairs were found. Expected = trait QTL in database x 13,948 / 164,442.

| Trait | Class | Near DMCs | Expected | Fold | FDR |
|---|---|---|---|---|---|
| Luteal activity | Reproduction | 355 | 110 | 3.2 | 1e-87 |
| Milk potassium content | Milk | 132 | 48 | 2.8 | 5e-25 |
| Residual feed intake | Production | 79 | 42 | 1.9 | 9e-07 |
| Shear force | Meat and carcass | 403 | 247 | 1.6 | 9e-21 |
| Milk protein percentage | Milk | 1,177 | 754 | 1.6 | 2e-52 |
| Milk yield | Milk | 862 | 552 | 1.6 | 4e-38 |
| Milk fat percentage | Milk | 1,339 | 930 | 1.4 | 3e-41 |

The strongest hypergeometric enrichment was for luteal activity, but this did not survive the permutation test below;
that maternal metabolic stress may affect regions relevant to daughters' later fertility.
Caveats: QTLdb entries are not independent (many come from the same studies and regions), so
P-values are optimistic and the results are exploratory; one trait (Anti-Mullerian hormone level)
was excluded as a name-encoding artefact.

## Agreement between methods (methylKit vs bsseq)
Strict methylKit DMCs were compared with the authors' bsseq DMRs (`scripts/05_method_concordance.R`).

| Measure | Result |
|---|---|
| Strict DMCs inside a bsseq DMR | 206 of 3,746 (5.5 %) |
| bsseq DMRs containing >= 1 strict DMC | 189 of 1,861 (10 %) |
| Direction agreement | 100 % (206 pairs) |
| Effect-size correlation within each direction | Spearman rho 0.16 and 0.10 (not significant) |

The overlap is small because bsseq reports smoothed multi-CpG regions while methylKit tests single CpGs,
but where both methods detect a change they agree completely on direction (though not on the size of the difference), which
also confirms the direction inference above. The 105 genes supported by both methods include
fatty-acid and energy metabolism genes (ETFDH, ACSM2B, SUCLA2, PFKFB3, FNIP1, STRADA), JAK-STAT
cytokine signalling genes (JAK2, STAT3, OSMR, MPL) and calcium-signalling genes (ITPR2, STIM2, TRPC6)
(`results/tables/DMC_in_bsseq_DMR.csv`).

## QTL permutation test (supersedes the hypergeometric result above)
Strict DMCs were compared with 1,000 random samples of 3,746 tested CpGs (`scripts/08_qtl_permutation.R`),
counting DMCs with >= 1 QTL of each trait within 50 kb. 16 of 114 traits were significant (FDR < 0.05):
milk yield and composition (1.2-2.1 fold), body size and conformation (stature, strength, rump width,
body depth; 1.3-1.4 fold) and some health traits. Luteal activity, top in the hypergeometric test,
was not significant: its enrichment was driven by redundant QTL records.
