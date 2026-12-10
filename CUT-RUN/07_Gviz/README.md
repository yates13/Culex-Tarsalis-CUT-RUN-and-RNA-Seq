# Step 7: Gviz genome-track figures

Figures of individual DiffBind sites near genes: gene model, coverage of both groups, pooled peaks, and the significant site shaded. They are check figures: they show what the data look like at a site; they do not test anything.

| Script | What it does |
|---|---|
| `07.0_Make_Gviz_Meta.sh` | Builds `CtarK1_Gviz_Meta_Alpine.csv` (one row per library: BAM, bigWig, pooled peaks, representative flag). Run once; rerun only if files move. |
| `07.1_Gviz_Culex.sh` / `07.1_Gviz_Culex_Alpine.R` | Figures for one contrast and one direction. |
| `07.2_Gviz_All_Contrasts_array.sh` | Runs 07.1 for all 24 contrasts x 2 directions (48 array tasks). |
| `Gvis_Analysis_SY.R` | Original NAS version; not used for results. |

Environment: `gviz_env` (`CUT-RUN/envs/gviz_env.full.yml`). Submit from this folder after `mkdir -p logs`; outputs go to `$RUN/07_Gviz` by full path.

## Running

One contrast:
```
sbatch $REPO/CUT-RUN/07_Gviz/07.1_Gviz_Culex.sh ZH BF SR D1 0.1 up 5 mean
```

| Position | Argument | Values |
|---|---|---|
| 1, 2 | target group, reference group | as in the DiffBind file name: BF SF, MP BF, ZH BF, ZH MP |
| 3 | mark | AC (H3K27ac), ME (H3K9me3), SR (SREBP) |
| 4 | day | D1 or D3 |
| 5 | FDR cutoff | 0.1 (final); 0.3 exploratory |
| 6 | direction | `up` = higher in the target group; `down` = higher in the reference group |
| 7 | topN | how many candidates to plot, best first |
| 8 | coverage | `mean` (mean of the replicates, one track per group) or `replicates` (one track per replicate) |
| 9 | gene IDs (optional) | comma-separated, e.g. `gene14154,gene4767`; plots only these (see below) |

All contrasts (top 5 per contrast and direction):
```
sbatch $REPO/CUT-RUN/07_Gviz/07.2_Gviz_All_Contrasts_array.sh 0.1 5 mean
sbatch $REPO/CUT-RUN/07_Gviz/07.2_Gviz_All_Contrasts_array.sh 0.1 5 replicates
```
Task numbers: direction = i%2, pair = (i/2)%4 (BF-SF, MP-BF, ZH-BF, ZH-MP), day = (i/8)%2, mark = i/16. Test one or two tasks first with `--array=0,15`.

## Plotting specific genes

Give the gene IDs as the 9th argument (all 8 before it are needed):
```
sbatch $REPO/CUT-RUN/07_Gviz/07.1_Gviz_Culex.sh ZH BF SR D1 0.1 up 5 mean gene14154,gene4767
```
A gene is plotted only if it is a candidate in that contrast and direction (next section). Genes that are not are listed in the job's `.out` as "Not candidates in this contrast/direction, not plotted". To see whether a gene is a candidate, look it up in `candidates.csv` of an earlier run of the same contrast:
```
grep -h 'gene14154' $RUN/07_Gviz/*/ZH_SR_d1_vs_BF_groupcall_FDR_0.1_up_*/candidates.csv
```
To check every contrast at once, use the Step 6 tables (see `06_Gene_Distances/README.md`). A gene can appear there but not here: Step 6 counts any site within 2 kb of either gene end or inside the gene; Step 7 needs the site within 2 kb of the gene start.

## How candidates are chosen

1. Significant DiffBind sites (FDR <= cutoff) in the chosen direction.
2. Kept if the site overlaps the gene's TSS +/- 2 kb (strand-aware).
3. Kept if the site lies inside a pooled MACS2 peak of the group where it is higher.
4. The 3 artifact-TSS genes (gene5911, gene2811, gene12689) are never used.
5. Ranked by FDR, then by |log2 fold change|; one row per site (its best-ranked gene), then one row per gene (its best site).

Sites with no reads in the lower group (mean concentration 0) tend to rank first; some of them look weak. `candidates.csv` lists every candidate, so pick by eye from it if the top ones are weak.

## Output

One NEW folder per run in `$RUN/07_Gviz/` (nothing is overwritten):
`<target>_<mark>_<day>_vs_<reference>_groupcall_FDR_<fdr>_<direction>_<mean|replicates>_<timestamp>/`

| File | Content |
|---|---|
| `NN_<gene>.pdf`, `.png` | one figure per plotted gene, NN = rank |
| `candidates.csv` | every candidate, ranked: gene ID and MAKER name, gene and site coordinates, strand, Fold (log2 fold change), FDR, Conc_<group> (mean log2 normalized reads), annotation (`note`, `confidence`) |
| `run_settings.txt` | contrast, cutoff, direction, topN, coverage mode, the DiffBind file, bigWigs and peak files used |
| `sessionInfo.txt` | R and package versions |

## Reading a figure

| Track (top to bottom) | Meaning |
|---|---|
| Title, line 1 | gene ID (annotation name; annotation confidence). "function unknown" = no annotation match |
| Title, line 2 | which group is higher, the contrast, log2 fold change and FDR of the shaded site |
| Axis | position on the contig (kb) |
| Genes, Transcripts | MAKER gene model; the arrow points in the direction of transcription, so the gene starts at the arrow's tail |
| Coverage | input-subtracted signal (BPM, 50 bp bins); red = target group, grey = reference group; one shared y-axis |
| Peaks | pooled MACS2 peaks of each group |
| Yellow band | the significant DiffBind site |

Window: the gene +/- 2 kb, widened if needed to show the site +/- 1 kb.

A good example has a local bump in the higher group inside the yellow band, seen in most replicates (check the `replicates` version), with the other group near zero at that spot. A difference that is the same across the whole window is the input-subtraction offset, not a change at the site.

## Changing how figures look

Settings marked `# [EDIT]` near the top of `07.1_Gviz_Culex_Alpine.R`:

| Setting | Default | Effect |
|---|---|---|
| `coverageMode` | `"mean"` | default for argument 8 |
| `covHeight` | `2` | height of each coverage track (gene, transcript and peak tracks are 1.8) |
| `siteFlank` | `1000` | bp shown on each side of the site |
| `trackColors` | `c("firebrick3", "grey30")` | coverage colours: target, reference |
| `topN`, `fdrCut`, `direction`, groups, mark, day | | defaults used when no arguments are given |

Fixed in the code (change with care): the +/- 2 kb TSS window (`promoterFlank`, `# [FIXED]`), the highlight colours (`HighlightTrack`, fill `#FFE9A8`), the figure width (10 in; height grows with the number of tracks) and PNG resolution (300 dpi) in `savePlot()`, and the title text (`title_i` in the plotting loop).

## Figure legend (template)

> Genome tracks at a significant DiffBind site near *<gene>* (<annotation>), <mark>, day <N>, <target> vs <reference>. Tracks: MAKER gene model; input-subtracted CUT&RUN coverage (BPM, 50 bp bins; mean of 3 replicates per group, or one track per replicate), <target> in red and <reference> in grey on a shared y-axis; pooled MACS2 peaks of each group. The yellow band marks the DiffBind site (edgeR, log2 fold change <x>, FDR <y>). Sites were chosen among significant sites (FDR <= 0.10) within 2 kb of the gene start that lie in a peak of the group with the higher signal.

## Limits to state

- Every candidate is a peak in the higher group by construction (DiffBind tests the union of each group's own pooled peaks), so the figures illustrate sites; they do not confirm them.
- Coverage is input-subtracted per group; a constant offset across the window can make one group look higher everywhere.
- Gene models are MAKER predictions; models from protein alignments start at the start codon, so the true TSS may lie upstream.
