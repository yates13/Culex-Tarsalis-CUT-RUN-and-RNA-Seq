# Step 6: significant DiffBind sites near genes

Pairs every DiffBind site with the MAKER genes it lies near, keeps the significant ones, and adds gene names.

| Script | What it does |
|---|---|
| `06.0_Make_MAKER_gene_GTF.sh` | Builds `CtarK1_MAKER_genes.gtf` (14,713 MAKER genes, `gene_id "gene<N>"`). Run once. |
| `06.1_getGeneDistances_Culex.sh` / `06.1_getGeneDistances_Culex_Alpine.R` | Gene distances for all 24 contrasts at one FDR cutoff. |
| `06.2_Add_Gene_Names.sh` / `06.2_Add_Gene_Names_Alpine.R` | Adds gene names and annotation to every 06.1 table; checks every gene ID and coordinate. |
| `06.1_getGeneDistances_Culex_NAS.R` | NAS/Windows copy of 06.1; not used for results. |

Environment: `diffbind_env`. Submit from this folder after `mkdir -p logs`:
```
J1=$(sbatch --parsable 06.1_getGeneDistances_Culex.sh 0.1) && sbatch --dependency=afterok:$J1 06.2_Add_Gene_Names.sh
```
06.1 skips a contrast whose table exists; 06.2 stops if its output folder exists. Final run: FDR 0.1, jobs 37198387 and 37198388.

## Output

- `$RUN/06_Gene_Distances_2026-12-08_group/<contrast>_FDR_<fdr>_CtarK1_MAKER_genes_DistanceDF.csv` (and `.RDS`), from 06.1
- `$RUN/06.2_Gene_Names_2026-12-08_group/<same name>.named.csv`, from 06.2: the same rows plus annotation columns
- `named_summary.csv` in the 06.2 folder: per table, rows, unique genes, unique genes with a name

## What "near a gene" means

A site and a gene form a pair when the site lies within 2 kb of EITHER end of the gene (strand-blind) or overlaps the gene body. This is not a promoter window: a site at the 3' end or in an intron counts. (Step 7 is stricter: within 2 kb of the gene start.) Only pairs whose site has FDR <= cutoff are kept.

Rows are gene-site pairs, not genes or sites: a gene with 3 significant sites has 3 rows, and a site near 2 genes has 2 rows. Count unique `Gene ID` for genes and unique `Peak Start` + `Peak End` for sites.

## Columns of the named tables

| Column | Meaning |
|---|---|
| Chromosome, Gene Start, Gene End, Gene Orientation | MAKER gene coordinates and strand |
| Gene ID | `gene<N>`, the MAKER gene ID used everywhere in this pipeline |
| Gene Name | MAKER model name (e.g. `maker-tig00000012-exonerate_est2genome-gene-0.3`); `protein2genome` models start at the start codon, without a 5' UTR |
| Gene Function | annotation name (putative, by homology); NA = no match ("function unknown") |
| Annotation Confidence, Source, Species, Accession | how the name was assigned (SwissProt BLASTX or insect DIAMOND); Species is NA for SwissProt |
| Gene Description, Span Flag, Support Transcripts | empty in these tables |
| Peak Number | row of the site in the DiffBind CSV |
| Peak Start, Peak End, Peak Width | the DiffBind site |
| Fold Change | DiffBind log2 fold change; > 0 = higher in the first group of the contrast name |
| p-value, FDR | DiffBind (edgeR) |
| 5 Prime Dist, 3 Prime Dist | distance (bp) from the gene's 5' / 3' end (by strand) to the nearest site edge |
| Peak Inside Gene | TRUE if the site overlaps the gene body |
| Over5Prime, Over3Prime | TRUE if the site spans the gene's 5' / 3' end (then 5 Prime Dist can exceed 2 kb even though the site covers the start) |
| Peak Start Offset, Peak End Offset | site edges relative to the gene's 5' end, in the gene's direction; negative = upstream |
| Gene Width | gene length (bp) |

## Looking up one gene in every contrast

Gene names contain commas, so read the CSVs with a CSV reader, not `cut`. On a login node (light, Python only):
```
cd $RUN/06.2_Gene_Names_2026-12-08_group && python3 -c "
import csv, glob, sys
for f in sorted(glob.glob('*_FDR_0.1_*.named.csv')):
    for r in csv.DictReader(open(f)):
        if r['Gene ID'] in sys.argv[1:]:
            print(f.split('_FDR')[0], r['Gene ID'], r['Gene Function'], 'log2FC', r['Fold Change'], 'FDR', r['FDR'], '5prime_dist', r['5 Prime Dist'], 'inside', r['Peak Inside Gene'])
" gene87 gene14154
```
No line for a contrast means the gene has no significant site near it there (it may still have a peak that did not change). Keyword search instead of IDs: replace the `if` line with `if 'fatty acid synthase' in (r['Gene Function'] or '').lower():`.

## Limits to state

- Most significant sites are a peak in only one group (DiffBind tests the union of each group's own pooled peaks), which favours that group being higher.
- A site near a gene does not show that the gene's expression changed; compare with RNA-seq for that.
- Names are putative (homology); 1,956 of the 14,713 genes have none.
