# QC results of the final run (copied 2026-12-10)

Small QC tables and plots from the final run, copied from `Round1_Round2_With_Duplicates/QC/` on Alpine scratch. Large files (BAMs, bigWigs, MultiQC reports, flagstat files, count matrices) are not in the repo.

Each `<step>_qc.tsv` has one row per sample (or condition). Each `<step>_summary.txt` lists every PASS, WARN and FAIL line of that check (format and thresholds: `CUT-RUN/QC/qc_lib.sh`). A FAIL stops the pipeline; a WARN is reported and the run continues.

| File(s) | Check | Made by | Date |
|---|---|---|---|
| `raw_qc.tsv`, `raw_summary.txt` | FASTQ count = 2 x samples; every md5 checksum OK | `01_Cxt_FastP/01.0.3_QC_raw.sh` | Nov 19 |
| `fastp_qc.tsv`, `fastp_summary.txt` | trimmed R1/R2 and fastp report for every sample; reads after filtering vs the target median | `01_Cxt_FastP/01.1.5_QC_fastp.sh` | Dec 2 |
| `align_qc.tsv`, `align_summary.txt` | HISAT2 alignment rate, mapped and properly paired % | `02_Cxt_Alignment/02.3.5_QC_align.sh` | Nov 19 |
| `filter_qc.tsv`, `filter_summary.txt` | filtered BAM + index per sample, intact; reads kept after the MAPQ >= 10 / proper-pair / primary filter | `02_Cxt_Alignment/02.3.2_QC_filter.sh` | Nov 20 |
| `merge_qc.tsv`, `merge_summary.txt` | one merged BAM per condition; replicate count matches; merged reads = sum of replicates | `02_Cxt_Alignment/02.4.5_QC_merge.sh` | Nov 20 |
| `peaks_qc.tsv`, `peaks_summary.txt` | a peak file per condition with > 0 peaks; MACS2 control is the same-day input | `03_MACS2_Peaks_New_Peaks/03.2_QC_peaks.sh` | Nov 20 |
| `peak_reproducibility.tsv` | pooled peaks that overlap peaks in >= 1, >= 2 and all 3 replicates (report only) | `03_MACS2_Peaks_New_Peaks/03.4_Peak_Reproducibility.sh` | Nov 27 |
| `input_correlation/` (`inputs_pearson.tab`, `inputs_spearman.tab`, `input_trio_summary.tsv`, two heatmaps) | agreement of the 24 input libraries (10 kb bins) | `04_Deeptools/04.0.4_QC_input_correlation.sh` | Nov 20 |
| `bigwig_qc.tsv`, `bigwig_summary.txt` | a non-empty bigWig per treatment library; the input subtracted is the same-day pooled input | `04_Deeptools/04.0.5_QC_bigwig.sh` | Nov 20 |
| `tss_qc.tsv`, `tss_summary.txt` | TSS file rows are 1 bp with a strand; every TSS contig is in the BAM header | `04_Deeptools/04.0.6_QC_tss.sh` | Nov 24 |
| `Mt_fraction_filtered.tsv` | share of filtered reads on the mitochondrial contig, per library | one-off `samtools idxstats` check (not scripted in the repo) | Dec 2 |

Not copied: `inputs_10kb_counts.tab` and `inputs_10kb.npz` (14 MB, the bin counts behind the input correlation), the hidden contig lists, the rebuild job-ID notes and `QC/oneoff_checks/`.

Main findings: no step FAILs; the alignment check WARNs for SF-AC-D1-R1 (8.3% aligned); median HISAT2 alignment 43.6%. SF-AC-D1-R1, MP-AC-D3-R1, BF-ME-D3-R3 and MP-ME-D1-R2 are flagged in the PI deck; all 96 libraries were kept.
