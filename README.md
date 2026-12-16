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
- Direction of `meth.diff` follows the authors' group coding.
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
