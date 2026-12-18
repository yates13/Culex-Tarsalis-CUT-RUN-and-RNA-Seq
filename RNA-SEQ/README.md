# RNA-SEQ: *Culex tarsalis* midgut RNA-seq (Alpine)

RNA-seq paired with the CUT&RUN data in `../CUT-RUN/`. Groups: BF (blood-fed), SF (sugar-fed), MP and ZH (RVFV-exposed), at D1 and D3; 24 libraries (sample names `<GROUP>-RNA-<DAY>-<REP>-Cxt_`). The analysis follows the RNA-seq methods of Ogg et al. 2026, *Sci Rep* 16:6605 (https://doi.org/10.1038/s41598-026-37729-y; code https://github.com/CRosenbergCode/Aedes_aegypti_Midgut_CUT-RUN), adapted to *Cx. tarsalis*.

Steps are numbered for this folder only (independent of `CUT-RUN/`). Data are not kept in the repository.

| Step | Script | Tool | What it does |
|---|---|---|---|
| 01 | `01_Trim/01_fastp.sh` | fastp 0.24.0 | Adapter/quality trimming, defaults; no deduplication |
| 02.1 | `02_Align/02.1_hisat2_array.sh` | HISAT2 2.2.3 | Paired-end alignment to CtarK1, `--phred33 --rna-strandness RF` |
| 02.2 | `02_Align/02.2_hisat2_rerun.sh` | HISAT2 2.2.3 | Re-runs single samples that failed in 02.1 |
| 03, 04 | `03_Count/`, `04_DESeq2/` | samtools 1.24, htseq-count 2.1.2, DESeq2 1.50.2 | Concordant-pair filter, exon-level counts, pairwise DESeq2 (to be added) |

## Provenance of steps 01–02

These scripts are byte-identical copies of the ones that produced the data, renamed for this folder. The original names appear in the Slurm records and logs.

| Repo file | Original name on Alpine (`$RNA/Scripts/`) | md5 |
|---|---|---|
| `01_Trim/01_fastp.sh` | `01b_runFastp_RNA_HTML.sh` | `bb5f97652057f161249f2a4952f9904a` |
| `02_Align/02.1_hisat2_array.sh` | `02_RNA_AedesHisatArray.sh` | `5f71645edd9a880cbd43284dc2761fbb` |
| `02_Align/02.2_hisat2_rerun.sh` | `02b_RerunFailed.sh` | `d5697f7277c1e0db98f67a3d9fcf5859` |

- The counted alignments are the HISAT2 round of 2026-10-01 (jobs 33214806–33215688, one per sample). For every sample, the number of input pairs in its HISAT2 log equals the htseq-count total, so every counted SAM was complete.
- HISAT2 version and command are taken from the BAM `@PG` header: HISAT2 2.2.3 from a scratch build of `hisat2_env` (since purged); BAMs sorted with samtools 1.24 (`samtools sort -@ 8 -m 2G`).
- Overall HISAT2 alignment rate (mate level): 59.1–71.7% per sample.

## Known limitations (scripts left unchanged on purpose)

- The scripts take their output folder from their own file name (`BASH_SOURCE`). Under `sbatch`, Slurm runs a copy named `slurm_script`, so outputs went to `Data/slurm_script/`, whatever the script is called. Run with `bash` instead and the folder name follows the new file name.
- `01_fastp.sh`: fastp's exit status is not checked; its header names a different output folder than the one used under `sbatch`. Reports exist on Alpine for 18 of 24 samples; BF-D1 and SF-D1 (6 samples) have no report there.
- `02.1_hisat2_array.sh`: the legacy name says *Aedes* (adapted from the Ogg et al. script) but it aligns *Culex*. No exit-status checks on `conda activate` or `hisat2`; no `--summary-file`; the header and the code name different index paths. On 2026-09-25 the array ran five samples twice at the same time into the same SAM path (BF-D1-R1, MP-D3-R1, SF-D1-R1, ZH-D1-R1, ZH-D3-R1), which corrupted at least one SAM; all samples were re-aligned on 2026-10-01 and only those alignments were counted.
- `02.2_hisat2_rerun.sh` writes to `Data/02_RNA_AedesHisatArray/CxtHisat/`, which no longer exists on Alpine.
- Index: the CtarK1 HISAT2 index was a plain linear index (the only recorded build is `CUT-RUN/02_Cxt_Alignment/02.1_runBuildCtark1Genome_alpine.sh`, `hisat2-build` without `--ss`/`--exon`). Ogg et al. built a splice-site/exon-aware index; this step was not matched.
- Replicates numbered above R3 are re-done libraries from a second sequencing round. All 48 FASTQs share one flowcell and lane in their first read.

## Environments

Listed in `Alpine_Conda_Envs`. fastp 0.24.0 ran in `cellSquito`, which was not kept; its version and settings are in the fastp JSON reports.
