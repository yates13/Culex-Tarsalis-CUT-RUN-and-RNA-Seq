# CUT-RUN run order

Every script in `CUT-RUN/`, in the order it runs, with what it waits for. Details for Steps 1-4 are in the top-level `README.md`; each script's header gives its inputs, outputs and settings. Steps 6 and 7 have their own READMEs (`06_Gene_Distances/README.md`, `07_Gviz/README.md`); the QC tables of the final run are in `QC/results_final_2026-12/`. Steps 6 and 7 have their own READMEs (`06_Gene_Distances/README.md`, `07_Gviz/README.md`); the QC tables of the final run are in `QC/results_final_2026-12/`.

`P` = the pipeline output folder (`.../Round1_Round2_With_Duplicates`). "repo folder" = the script's own folder in the repo clone (`$REPO/CUT-RUN/<step>`); those scripts write to `$P` by full path. `04.0.7`, `04.1` and `04.1.2` write relative to the folder they are submitted from, so they run from `$P/04_Deeptools`. Run `mkdir -p logs` in every folder you submit from (`logs/` is git-ignored). QC scripts exit 1 on FAIL, so a job queued behind them with `--dependency=afterok` is cancelled.

## Final settings (2026-12-08)
Genome CtarK1 (14,713 MAKER genes); reads filtered to MAPQ >= 10, proper pairs, primary, duplicates kept; same-day pooled inputs; MACS2 pooled peaks with `--slocal 2372`; DiffBind edgeR with `group1`/`group2` contrasts (`design = FALSE`, the DiffBind pre-3.0 test path); FDR <= 0.10.

## Steps

| # | Script | Run with | Submit from | After |
|---|---|---|---|---|
| **1** | `01_Cxt_FastP/01.0.1_Merge_Sequencing_Rounds.sh` | `bash` | anywhere | raw FASTQs in place |
| | `01.0.2_Md5sum_Check.sh` | `bash` (submits itself) | anywhere | 1.0.1 |
| | `01.0.3_QC_raw.sh` (QC) | `bash` | repo folder | 1.0.2 and `FastqTrimmed.txt`, so in practice after the rename |
| | `01.1_fastp_Cxt.sh` | `sbatch`, array 1-96 | repo folder | 1.0.2 |
| | `01.1_fix_sample_names.sh` | `bash` | `01.1_Cxt_fastp_out` | 1.1 |
| | `FastqTrimmed.txt` (commands in `02_Cxt_Alignment/HOW_TO_MAKE_FASTQTRIMMED_FILE`) | by hand | `$P/02_Cxt_Alignment` | rename |
| | `01.1.5_QC_fastp.sh` (QC) | `bash` | repo folder | `FastqTrimmed.txt` |
| | `01.2_multiqc_fastp.sh` | `sbatch` | repo folder | 1.1.5 |
| **2** | `02_Cxt_Alignment/02.1_runBuildCtark1Genome_alpine.sh` | `sbatch` (once) | folder containing `Cxt_Genome/` | genome FASTA |
| | `02.2_Cxt_AlignArray_Hisat.sh` | `sbatch`, array 0-95 | repo folder | Step 1, 2.1 |
| | `02.2.5_MultiQC_Hisat_aligned/MultiQC.sh` | `sbatch` | repo folder | 2.2 |
| | `02.3_runBam_array.sh` | `sbatch`, array 1-96 | repo folder | 2.2 |
| | `02.3.5_QC_align.sh` (QC) | `sbatch` | repo folder | 2.3 |
| | `02.3.1_Filter_Bams_array.sh` | `sbatch`, array 1-96 | repo folder | 2.3.5 |
| | `02.3.2_QC_filter.sh` (QC) | `sbatch` | repo folder | 2.3.1 |
| | `02.4_BamMerge_With_replicate_counts_array.sh` | `sbatch`, array 1-32 | repo folder | 2.3.2 |
| | `02.4.5_QC_merge.sh` (QC) | `sbatch` | repo folder | 2.4 |
| **3** | `03_MACS2_Peaks_New_Peaks/03.1_New_flags_Macs2_PeakCalling_with_replicate_count.sh` | `sbatch` | repo folder | 2.4.5 |
| | `03.2_QC_peaks.sh` (QC) | `bash` | repo folder | 3.1 |
| | `03.3_PerReplicate_Macs2_array.sh` (QC: per-replicate peaks) | `sbatch`, array 1-72 | repo folder | 2.3.1, 2.4.5 (pooled same-day input) |
| | `03.4_Peak_Reproducibility.sh` (QC) | `bash` on a compute node (`acompile`) | repo folder | 3.1, 3.3 |
| **4** | `04_Deeptools/04.0.4_QC_input_correlation.sh` (QC) | `sbatch` | repo folder | 2.3.2 |
| | `00_Create_Bigwigs_Individual_Bams_ARRAY.sh` | `sbatch`, array 1-72 | repo folder | 2.4.5 (pooled same-day input) |
| | `04.0.5_QC_bigwig.sh` (QC) | `bash` or `sbatch` | repo folder | 4.0 |
| | TSS BED (`00_Cxt_Genome/Bed_file_instructions.txt`), then `04.0.6_QC_tss.sh` (QC) | by hand, then `sbatch` | repo folder | 4.0.5 |
| | `04.0.7_Make_bw_chunks.sh` | `bash` | `$P/04_Deeptools` | 4.0.5 |
| | `04.1_ComputeMatrix_Individual_array.sh` | `sbatch`, array 0-3 | `$P/04_Deeptools` | 4.0.6, 4.0.7 |
| | `04.1.2_ComputeMatrix_Individual_array_RUN_THIS_AFTER.sh` | `sbatch` | `$P/04_Deeptools` | 4.1 |
| | `04.2_{BF,MP,SF,ZH}_Plot_profile_Individual_Bams_Dynamic_sample_naming.sh` | `sbatch`, one at a time | repo folder | 4.1.2 |
| | `04.3_HeatMap_Individual_Bams_By_Treatment_updated.sh "Title"` | `sbatch` | repo folder | 4.1.2 |
| | `04.2_Representative_Replicates/04.2_All_Marks_By_Day_Profile_HardCoded_Yaxis.sh` | `sbatch` | that subfolder | 4.1.2, REP_MAP set |
| | `04.3_Representative_Replicates_heat_maps/04.3_Heat_Maps.sh "Title"` | `sbatch` | that subfolder | 4.1.2, same REP_MAP |
| **5** | `05_DiffBind/05.0_DiffBind_array.sh` (runs `05.0_DiffBind_Contrasts.R <1-24>`) | `sbatch`, array 1-24 | repo folder | 2.3.1, 2.4, 3.1 |
| | `05.1_DiffBind_Summary.R <DiffBind folder> [FDR] [out folder]` | `Rscript` on a compute node | anywhere | 5.0 |
| | `05_PCA_all24_FDR01_03_2026-11-25.R`, `05_PCA_all24_shortlabels_2026-11-25.R` | `Rscript` on a compute node | anywhere | 5.0, 5.1 at FDR 0.1 and 0.3 |
| **6** | `06_Gene_Distances/06.0_Make_MAKER_gene_GTF.sh` | `bash` (once) | anywhere | OSF annotation |
| | `06.1_getGeneDistances_Culex.sh [FDR]` | `sbatch` | repo folder | 5.0, 6.0 |
| | `06.2_Add_Gene_Names.sh` | `sbatch --dependency=afterok:<6.1>` | repo folder | 6.1 |
| **7** | `07_Gviz/07.0_Make_Gviz_Meta.sh` | `bash` (once) | anywhere | 2.3.1, 3.1, 4.0, REP_MAP |
| | `07.1_Gviz_Culex.sh <target> <ref> <mark> <day> <FDR> <up/down> <topN> [mean/replicates] [gene IDs]` | `sbatch` (`--time=01:00:00` for many plots) | repo folder | 5.0, 7.0 |
| | `07.2_Gviz_All_Contrasts_array.sh [FDR] [topN] [mean/replicates]` (top genes of all 24 contrasts, both directions) | `sbatch`, array 0-47 | repo folder | 5.0, 7.0, one earlier 7.1 run (builds `reference/`) |

## What `Rebuild_From_Step2.3.1.sh` chains
Run with `bash` on a login node. It submits, each step waiting for the one before (`afterok`):
2.3.1 -> 2.3.2 QC -> 2.4 -> 2.4.5 QC -> 3.1 -> 3.2 QC; 2.3.2 QC -> 4.0.4 QC; 2.4.5 QC -> 4.0 -> 4.0.5 QC -> 4.0.6 QC -> 4.1 -> 4.1.2 -> 4.3 heatmaps.
It does NOT run: Steps 1-2.3, 3.3/3.4, the 04.0.7 chunk lists (they must already exist), the four 4.2 group profiles, the 4.2/4.3 representative figures, or Steps 5-7. Submit those by hand in the order above.

## Not part of the results chain
- `03.0_Greenscreen_Inputs.sh`: built and checked, not used.
- `config.sh`: not used yet.
- `06.1_getGeneDistances_Culex_NAS.R`, `07_Gviz/Gvis_Analysis_SY.R`: Windows/NAS originals of the Alpine scripts.
- `01_Cxt_FastP/Old_versions/`: superseded.
- `05_PCA_all18*`, `diag_BF_SR_d3_vs_SF_2026-11-25.R`, `diag_peak_origin_all18_2026-11-25.R`: diagnostics on the 2026-11-24 DiffBind run.
- `05_DiffBind/diagnostics_2026-12-07/`, `sensitivity_runs/`: DiffBind call and MAPQ / `--slocal` sensitivity checks (see their READMEs).
- `testkit/`, `QC/oneoff_checks/`: test data and one-off helpers.

## Known gaps
- Output folders have dates in their names (for example `05_DiffBind_2026-12-08_group`); later steps read those names, so change them together.
- `07_Gviz/CtarK1_Gviz_Meta_Alpine.csv` holds absolute scratch paths; rebuild it with 07.0 after moving the data.
- The HISAT2 environment needs a manual `@` fix in `Config_heavy.pl` (see `GOTCHAS.md` and `RERUN_2026-11.md`).
