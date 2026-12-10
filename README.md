# Culex tarsalis CUT&RUN and RNA-seq Analysis

This repository holds the analysis pipeline for a study of chromatin regulation in *Culex tarsalis* during infection with Rift Valley Fever Virus (RVFV). We used **CUT&RUN** and **RNA-seq** data to compare infection with two RVFV strains, **ZH501** and **MP12**, alongside blood-fed (BF) and sugar-fed (SF) comparison groups.

## Study overview

- **Virus strains:** RVFV ZH501 and MP12
- **CUT&RUN targets:**
  - H3K27ac (active regulatory regions)
  - H3K9me3 (repressive chromatin)
  - SREBP (transcription factor)
- **Additional data:** RNA-seq, for comparing chromatin changes with gene expression
- **Timepoints:** Day 1 and Day 3
- **Compute:** CU/CSU Alpine HPC, jobs run with SLURM

### Sample names

Samples are named `<TREATMENT>-<TARGET>-<DAY>-R<n>-Cxt`, for example `ZH-AC-D1-R1-Cxt`.

| Field | Values |
|-------|--------|
| `TREATMENT` | BF (Blood fed), MP (MP12), SF (Sugar Fed), ZH (ZH501) |
| `TARGET` | AC (H3K27ac), ME (H3K9me3, broad domains), SR (SREBP), IN (input control) |
| `DAY` | D1, D3 |
| `R<n>` | replicate number, up to 5 |

After replicates are merged (Step 2.4) the name becomes `<TREATMENT>-<TARGET>-<DAY>-rep<digits>`. The digits list which replicates went in: `rep123` = R1, R2 and R3.

## Pipeline

Run the steps in order. Each folder has its own scripts, numbered in run order. The full order, with the QC steps and what `Rebuild_From_Step2.3.1.sh` covers, is in [`CUT-RUN/RUN_ORDER.md`](CUT-RUN/RUN_ORDER.md).

| Step | Folder | What it does | Status |
|------|--------|--------------|--------|
| 1 | [`CUT-RUN/01_Cxt_FastP`](CUT-RUN/01_Cxt_FastP) | Read trimming with fastp, sample renaming, MultiQC summary of the fastp reports | Scripts updated |
| 2 | [`CUT-RUN/02_Cxt_Alignment`](CUT-RUN/02_Cxt_Alignment) | HISAT2 index and alignment, alignment QC, BAM conversion, read filtering (MAPQ >= 10, proper pairs), replicate merging | Scripts updated |
| 3 | [`CUT-RUN/03_MACS2_Peaks_New_Peaks`](CUT-RUN/03_MACS2_Peaks_New_Peaks) | Peak calling with MACS2 | Scripts updated, including per-replicate peaks and their reproducibility (3.3, 3.4) |
| 4 | [`CUT-RUN/04_Deeptools`](CUT-RUN/04_Deeptools) | bigWigs, signal matrices, heatmaps and profiles with deepTools | All scripts updated, including the representative-replicate plots and heatmaps |
| 5 | [`CUT-RUN/05_DiffBind`](CUT-RUN/05_DiffBind) | Differential binding with DiffBind (edgeR, group1/group2 contrasts) for 24 contrasts, summaries and PCA | Updated 2026-12-08 |
| 6 | [`CUT-RUN/06_Gene_Distances`](CUT-RUN/06_Gene_Distances) | Significant sites paired with MAKER genes within 2 kb, plus gene names | Updated 2026-12-08 |
| 7 | [`CUT-RUN/07_Gviz`](CUT-RUN/07_Gviz) | Genome-track figures of example genes with Gviz | Updated 2026-12-08 |

To view tracks in IGV, see [`IGV_ChIP-Seq_Instructions.pdf`](CUT-RUN/IGV_ChIP-Seq_Instructions.pdf).

## Setup

### Conda environments

Each step activates its own conda environment.

| Environment | Used in | Main tools (2026-11 rerun) | Exact versions |
|-------------|---------|------------|----------------|
| `fastp_env` | Step 1.1, trimming | fastp 1.4.0 | [here](CUT-RUN/envs/fastp_env.full.yml) · [Alpine_Conda_Envs](https://github.com/yates13/Alpine_Conda_Envs/blob/main/envs/locked/fastp_env.full.yml) |
| `multiqc_env` | Step 1.2 and Step 2.2.5, MultiQC | MultiQC 1.35 | [here](CUT-RUN/envs/multiqc_env.full.yml) · [Alpine_Conda_Envs](https://github.com/yates13/Alpine_Conda_Envs/blob/main/envs/locked/multiqc_env.full.yml) |
| `hisat2_env_fixed` | Steps 2.1 to 2.4, HISAT2 and samtools (activate through the `/projects` path without `@`, see Known issues) | HISAT2, samtools | [here](CUT-RUN/envs/hisat2_env_fixed.full.yml) · [Alpine_Conda_Envs](https://github.com/yates13/Alpine_Conda_Envs/blob/main/envs/locked/hisat2_env_fixed.full.yml) |
| `macs2_env` | Step 3, peak calling | MACS2 2.2.9.1 | [here](CUT-RUN/envs/macs2_env.full.yml) · [Alpine_Conda_Envs](https://github.com/yates13/Alpine_Conda_Envs/blob/main/envs/locked/macs2_env.full.yml) |
| `deeptools_kernel_v2` | Step 4, see `How_to_make_deeptools_kernel_env.md` | deepTools 4.0.0 | [here](CUT-RUN/envs/deeptools_kernel_v2.full.yml) · [Alpine_Conda_Envs](https://github.com/yates13/Alpine_Conda_Envs/blob/main/envs/locked/deeptools_kernel_v2.full.yml) |
| `homer_env` | Steps 3.4 and 3.0, bedtools only (the HOMER step was removed; the env name is kept because the scripts use its path) | bedtools 2.31.1 | [here](CUT-RUN/envs/homer_env.full.yml) · [Alpine_Conda_Envs](https://github.com/yates13/Alpine_Conda_Envs/blob/main/envs/locked/homer_env.full.yml) |
| `diffbind_env` | Step 5, DiffBind | DiffBind 3.20.0, edgeR 4.8.2 | [here](CUT-RUN/envs/diffbind_env.full.yml) · [Alpine_Conda_Envs](https://github.com/yates13/Alpine_Conda_Envs/blob/main/envs/locked/diffbind_env.full.yml) |
| `gviz_env` | Steps 7.1 and 7.2, Gviz figures | Gviz 1.54.0, txdbmaker 1.6.2, R 4.5.3 | [here](CUT-RUN/envs/gviz_env.full.yml) · [Alpine_Conda_Envs](https://github.com/yates13/Alpine_Conda_Envs/blob/main/envs/locked/gviz_env.full.yml) |

The environment specs are kept in a separate repository, [Alpine_Conda_Envs](https://github.com/yates13/Alpine_Conda_Envs): one `.yml` file per environment in `envs/`, exact-version snapshots in `envs/locked/`, `projects/CUT-RUN.txt` listing the eight envs this pipeline uses, and scripts to build and check them in `/projects`. The snapshots used for the 2026-11 rerun are also frozen in this repo in [`CUT-RUN/envs/`](CUT-RUN/envs/). Install Miniforge first ("Before you start" in the Alpine_Conda_Envs README). After any build or rebuild of `hisat2_env_fixed`, redo the "@" fix in its `Config_heavy.pl` (last section of that README, and `GOTCHAS.md`): the locked snapshot does not capture it. To build the environments:

```bash
cd /projects/<your_username>
git clone https://github.com/yates13/Alpine_Conda_Envs.git
cd Alpine_Conda_Envs
bash scripts/setup_conda.sh                  # one time: sends envs and the package cache to /projects
sbatch scripts/build_envs.sbatch fastp_env   # repeat for multiqc_env, hisat2_env_fixed, macs2_env, homer_env, deeptools_kernel_v2, diffbind_env, gviz_env
bash scripts/verify_envs.sh                  # confirms each environment is intact
```

Scripts load conda like this. Set `PROJ` to your own `/projects` folder first, in the form without `@` (`/projects/.colostate.edu/c832500103`, not `/projects/c832500103@colostate.edu`), because Perl-based tools such as `hisat2` break on the `@`:

```bash
PROJ=/projects/.colostate.edu/<your_username>
source ${PROJ}/miniforge3/etc/profile.d/conda.sh
conda activate ${PROJ}/conda_envs/<env_name>
```

### Data retention (important)

Files in `/scratch/alpine` are removed 90 days after they are created, and scratch is not backed up. Conda environments and pipeline outputs on scratch can disappear. To protect your work:

- Scripts live in this repo. The conda environment files live in [Alpine_Conda_Envs](https://github.com/yates13/Alpine_Conda_Envs).
- Build conda environments (and Miniforge) in `/projects`, which is backed up, not in scratch.
- Copy the results you cannot regenerate off scratch: peak calls, matrices, merged BAMs and bigWigs. Keep a second copy of the raw reads somewhere other than scratch.
- Intermediate files (trimmed FASTQs, SAMs, individual BAMs) can be regenerated from the raw reads and these scripts.

## How to use Slurm

Common commands: sbatch, srun, scancel, sacct, squeue, sinfo

```bash
sbatch [options] script [args]                   # submit a job
scancel 12345                                    # cancel job 12345
scancel {31415..31425}                           # cancel a range of sequential job IDs
squeue | grep <your_username>                    # just your jobs
sacct -j <jobid> --format=JobID,State,ExitCode   # how a job finished
```

Put `--array` before the script name (`sbatch --array=1-96 script.sh`). Anything after the script name is passed to the script, not to sbatch.

### Writing a Slurm job script

Start the file with this header (don't put any code above it):

```bash
#!/bin/bash
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --job-name=YourJobNameHere
#SBATCH --output=logs/%x.%j.out
#SBATCH --error=logs/%x.%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
```

Run `mkdir -p logs` before submitting.

## Running

1. Edit the paths at the top of each script to match your directory, and the `--mail-user` address in the `#SBATCH` header.
2. All scripts use `--partition=acpu` and `--qos=cpu-normal`, and write their Slurm logs to a `logs/` folder. Slurm cannot create that folder, and a job whose log folder is missing fails without a log, so run `mkdir -p logs` first.
3. Submit each script from the folder that contains it (see the table below), then check the outputs before moving on.
4. See the `How_to_make_*` files in each folder for building sample and treatment lists.

### Where to run each script

With `P` set to the pipeline output folder (`.../Round1_Round2_With_Duplicates`), submit each script from its own folder in the repo clone unless the table says otherwise (full order: [`CUT-RUN/RUN_ORDER.md`](CUT-RUN/RUN_ORDER.md)):

| Scripts | Submit from |
|---------|-------------|
| `01.0.1`, `01.0.2` (run with `bash`, not `sbatch`) | anywhere; they `cd` to the raw folder themselves, and 01.0.2 writes its logs to `00_Merged_Raw/logs` |
| QC scripts (`0*_QC_*.sh`, see Quality control) | their folder in the repo (they write to `$P/QC/` by full path) |
| `01.1_fastp_Cxt.sh`, `01.2_multiqc_fastp.sh` | their folder in the repo |
| `01.1_fix_sample_names.sh` (run with `bash`) | the fastp output folder, `$P/01_Cxt_FastP/01.1_Cxt_fastp_out` (it renames the files in the current folder) |
| `02.2`, `02.2.5` (`MultiQC.sh`), `02.3`, `02.3.1`, `02.4` | their folder in the repo; build `FastqTrimmed.txt` in `$P/02_Cxt_Alignment` (see `HOW_TO_MAKE_FASTQTRIMMED_FILE`), where 02.2 and the QC scripts read it |
| `02.1_runBuildCtark1Genome_alpine.sh` | the folder that contains `Cxt_Genome/` (it uses relative paths) |
| `03.1_New_flags_Macs2_PeakCalling_with_replicate_count.sh` | its folder in the repo (also `03.3`; `03.4` runs with `bash` on a compute node) |
| `04.0.7`, `04.1`, `04.1.2` | `$P/04_Deeptools` (they write `bw_chunks/`, `matrix_*.gz` and `region_*.bed` relative to the folder they run from) |
| `04.0`, `04.0.4`, `04.2_BF/MP/SF/ZH_...`, `04.3_HeatMap_Individual_Bams_By_Treatment_updated.sh` | their folder in the repo (full paths inside) |
| `04.2_All_Marks_By_Day_Profile_HardCoded_Yaxis.sh` | its subfolder in the repo, `04_Deeptools/04.2_Representative_Replicates` |
| `04.3_Heat_Maps.sh` | its subfolder in the repo, `04_Deeptools/04.3_Representative_Replicates_heat_maps` |
| Steps 5-7 (`05.0`, `06.1`, `06.2`, `07.1`, `07.2`) | their folder in the repo; `05.1` and the PCA scripts run with `Rscript` from anywhere |

## Quality control

Each step has a QC script that runs after it. All of them load `CUT-RUN/QC/qc_lib.sh` (shared paths and checks) and write two files to `QC/` in the pipeline output folder: `<step>_qc.tsv` (one row per sample or condition) and `<step>_summary.txt` (PASS, WARN and FAIL lines).

- **FAIL**: something is missing, broken, or paired with the wrong day. The script exits with an error, so any job queued behind it with `--dependency=afterok` is cancelled instead of running on bad input.
- **WARN**: an outlier worth a look (below 25% of its group median, or a HISAT2 alignment rate below 20%). The script exits normally.

| QC script | Run after | Checks | Run with |
|---|---|---|---|
| `01_Cxt_FastP/01.0.3_QC_raw.sh` | 0.2 (checksums) and the `FastqTrimmed.txt` list from Step 2 | 2 FASTQs per sample; no checksum failures (WARN: file with no `.md5`) | `bash` |
| `01_Cxt_FastP/01.1.5_QC_fastp.sh` | 1 and 2 (trimming, renaming) | trimmed pair and fastp report for every sample (WARN: low read count) | `bash` |
| `02_Cxt_Alignment/02.3.5_QC_align.sh` | 2.3 | HISAT2 log complete; BAM passes `samtools quickcheck` and is indexed (WARN: alignment rate below 20%) | `sbatch` |
| `02_Cxt_Alignment/02.3.2_QC_filter.sh` | 2.3.1 | a filtered BAM and index per sample that passes `samtools quickcheck`, with reads kept (WARN: far fewer reads kept than others of its target) | `sbatch` |
| `02_Cxt_Alignment/02.4.5_QC_merge.sh` | 2.4, before Step 3 | one merged BAM per condition; replicate tag matches the BAMs on disk; merged reads equal the sum of the replicates | `sbatch` |
| `03_MACS2_Peaks_New_Peaks/03.2_QC_peaks.sh` | Step 3 | peaks for every condition; the control MACS2 recorded is from the same day (WARN: few peaks) | `bash` |
| `04_Deeptools/04.0.4_QC_input_correlation.sh` | 2.3.1 | input BAMs correlated in 10 kb bins; flags an input that disagrees with the other two of its site and day | `sbatch` |
| `04_Deeptools/04.0.5_QC_bigwig.sh` | 4.0 | one non-empty bigWig per treatment BAM; each used an input from the same day | `bash` |
| `04_Deeptools/04.0.6_QC_tss.sh` | building `CtarK1_TSS.bed`, before 4.1 | TSS rows are 1 bp with a strand; every TSS contig is in the BAM header | `sbatch` |

Run each from the folder of its step (it needs a `logs/` folder there) and read the result with `cat <P>/QC/<step>_summary.txt`. To stop a bad step from feeding the next one, queue the next step behind the QC check, for example `J=$(sbatch --parsable 02.4.5_QC_merge.sh)`, then `sbatch --dependency=afterok:$J 03.1_New_flags_Macs2_PeakCalling_with_replicate_count.sh`.

## Step details

### Step 1: Trimming and QC (`CUT-RUN/01_Cxt_FastP`)

`Round1_Round2_With_Duplicates` is the name of the pipeline output folder. It holds the combined data from sequencing rounds 1 and 2, with duplicate reads kept (not removed).

| Script | What it does | Environment |
|--------|--------------|-------------|
| `01.0.1_Merge_Sequencing_Rounds.sh` | Collects the raw reads from the three sequencing-round folders into one flat folder, `00_Merged_Raw`, as symlinks. A sample sequenced in more than one round uses only the latest round's copy, with R1, R2 and both `.md5` files taken from the same round. | none |
| `01.0.2_Md5sum_Check.sh` | Checks every raw FASTQ in `00_Merged_Raw` against its `.md5`, one file per SLURM array task. | none |
| `01.1_fastp_Cxt.sh` | Trims paired-end reads with fastp, one sample per SLURM array task. fastp also writes a QC report per sample. | `fastp_env` |
| `01.1_fix_sample_names.sh` | Renames `*_Cxt_R{1,2}_trimmed.fastq.gz` to `*-Cxt_R{1,2}_trimmed.fastq.gz` so sample names are consistent. | none |
| `01.2_multiqc_fastp.sh` | Combines the per-sample fastp reports into one MultiQC report. | `multiqc_env` |

**0.1. Merge the sequencing rounds.** The raw reads came in three deliveries inside `Cxt_Cut_Run_Raw_Files`, each nested differently (`First_Round_Sequencing/CutRun_DNA_Rd1_30-1326595428/00_fastq/`, `Second_Round_Sequencing/CutRun_DNA_Rd2_30-1352505226/`, `Third_Round_Sequencing/CutRun_MP12_30-1360459436/`). Three samples (MP-ME-D3-R1, R2 and R3) were sequenced in both rounds 2 and 3. The latest round always wins, so they use the round 3 copy. The script links one copy of every sample into `Cxt_Cut_Run_Raw_Files/00_Merged_Raw` (96 samples, 192 FASTQs) and writes `merge_manifest.tsv` there, listing the round each sample came from and any older copy ignored. The round folders are not changed. It takes seconds, so run it on the login node:

```bash
bash <path_to_repo>/CUT-RUN/01_Cxt_FastP/01.0.1_Merge_Sequencing_Rounds.sh
```

It lists every problem it finds (a missing mate, a missing `.md5`) and exits with an error if there are any. Rerunning it replaces the old links. In our data the only problem is `MP-AC-D3-R1-Cxt_R2_001.fastq.gz`, which arrived without a `.md5`, so check it with `gzip -t` instead (its R1 mate passes its checksum).

**0.2. Verify checksums.** The script builds its own file list (`00_Merged_Raw/md5_file_list.txt`) and submits itself with the matching array size, so there is no list to make and no `--array` to edit. Run it with `bash`, not `sbatch`:

```bash
bash <path_to_repo>/CUT-RUN/01_Cxt_FastP/01.0.2_Md5sum_Check.sh
```

When the job finishes, every line of `00_Merged_Raw/md5_results.tsv` should read `OK` (191 OK and 1 `MISSING_MD5` in our data), with as many lines as `md5_file_list.txt`:

```bash
cd <raw_fastq_dir>/00_Merged_Raw
cut -f1 md5_results.tsv | sort | uniq -c
grep -v '^OK' md5_results.tsv
```

**QC.** Then run `bash <path_to_repo>/CUT-RUN/01_Cxt_FastP/01.0.3_QC_raw.sh` from `01_Cxt_FastP`. It checks the FASTQ count and the checksum results, and warns about any file with no `.md5`. It reads the sample count from `FastqTrimmed.txt` (built in Step 2), so on a fresh run it can only run after trimming and renaming; before that it stops with `FAIL missing: .../FastqTrimmed.txt`.

**1. Trim reads.** Build the R1 list in the merged raw folder (`00_Merged_Raw`). Its line count is the array size:

```bash
cd <raw_fastq_dir>/00_Merged_Raw
ls *R1_001.fastq.gz | sort > r1_file_list.txt
N=$(wc -l < r1_file_list.txt)
```

Edit `SCRATCH`, `INDIR`, `OUTDIR` and `--mail-user` at the top of `01.1_fastp_Cxt.sh`. Then, from the script folder:

```bash
mkdir -p logs
sbatch --array=1-${N} 01.1_fastp_Cxt.sh
```

A sample with no matching R2 file makes its task fail with `No R2 found`, so check `sacct` or the logs afterwards. Outputs per sample (in `OUTDIR`): `<sample>_R1_trimmed.fastq.gz`, `<sample>_R2_trimmed.fastq.gz`, `<sample>_fastp.html`, `<sample>_fastp.json`.

**2. Fix sample names.** Run once after all tasks finish. The script renames the files in the folder you run it from, so go to the fastp output folder first:

```bash
cd <path_to_01.1_Cxt_fastp_out>
bash <path_to_repo>/CUT-RUN/01_Cxt_FastP/01.1_fix_sample_names.sh
```

Only the trimmed FASTQ files are renamed. The `.html` and `.json` reports keep their original names.

**QC.** After renaming, run `bash <path_to_repo>/CUT-RUN/01_Cxt_FastP/01.1.5_QC_fastp.sh` from `01_Cxt_FastP`. It checks that every sample has its trimmed pair and fastp report, and warns about samples with less than 25% of the median read count for their target.

**3. Summarize QC.**

```bash
sbatch 01.2_multiqc_fastp.sh
```

The MultiQC report is written to `01.2_FastP_MultiQC/MultiQC_out/`.

### Step 2: Index, alignment and BAMs (`CUT-RUN/02_Cxt_Alignment`)

| Script | What it does | Environment |
|--------|--------------|-------------|
| `02.1_runBuildCtark1Genome_alpine.sh` | Builds the HISAT2 index for CtarK1 from `Cxt_Genome/CtarK1.fa` and writes `CtarK1_index.*.ht2` next to `Cxt_Genome/`. Step 2.2 expects the index in `Cxt_Cut_Run_Pipeline/00_Cxt_Indexed_Genome/hisatIndex/`. Run once. | `hisat2_env_fixed` |
| `02.2_Cxt_AlignArray_Hisat.sh` | Aligns each trimmed read pair with HISAT2, one sample per array task. Writes `<sample>.sam` and `<sample>.hisat2.log` to `02.2_Cxt_HisatAligned_Cleaned/`. | `hisat2_env_fixed` |
| `MultiQC.sh` (Step 2.2.5) | One MultiQC report covering the fastp and HISAT2 outputs. | `multiqc_env` |
| `02.3_runBam_array.sh` | Converts each SAM to a sorted, indexed BAM with samtools, one sample per array task. Safe to resubmit: finished samples are skipped. | `hisat2_env_fixed` |
| `02.3.1_Filter_Bams_array.sh` | Keeps properly paired, primary reads with MAPQ >= 10 (`samtools view -q 10 -f 2 -F 2308`); duplicates are kept. Every later step reads these filtered BAMs. | `hisat2_env_fixed` |
| `02.4_BamMerge_With_replicate_counts_array.sh` | Merges the filtered replicate BAMs (Step 2.3.1) of each condition, one condition per array task. | `hisat2_env_fixed` |

**2.1 Build the index (once).** Skip this if the eight `CtarK1_index.*.ht2` files already exist in `00_Cxt_Indexed_Genome/hisatIndex/`. The script uses relative paths (`cd Cxt_Genome`), so submit it from the folder that contains a `Cxt_Genome/` folder with `CtarK1.fa` in it; the index is written to that same folder. If you saved the genome somewhere else, edit the `cd Cxt_Genome` and `hisat2-build` lines to match. Either way, the index must end up in `00_Cxt_Indexed_Genome/hisatIndex/`, which is where Step 2.2 looks for it.

```bash
mkdir -p logs
sbatch 02.1_runBuildCtark1Genome_alpine.sh
```

**2.2 Align.** The sample list `FastqTrimmed.txt` must be in `<P>/02_Cxt_Alignment`, where 02.2 and every QC script read it. Array numbering here starts at 0, so the array is `0-(N-1)`:

```bash
mkdir -p logs
ls <fastp_out_dir> | grep '_R1_' | grep 'trimmed' > <P>/02_Cxt_Alignment/FastqTrimmed.txt
N=$(wc -l < <P>/02_Cxt_Alignment/FastqTrimmed.txt)
sbatch --array=0-$((N-1))%20 02.2_Cxt_AlignArray_Hisat.sh
```

HISAT2 runs with `--no-spliced-alignment` (CUT&RUN is genomic, not RNA), `--no-mixed` (only pairs where both mates align) and `--mm` (memory-mapped index). An array larger than the list makes the extra tasks quietly do nothing, so a successful job does not prove every sample ran. Check the results:

```bash
ls <OUT_DIR>/*.sam | wc -l                       # should equal N
sacct -j <jobid> --format=JobID,State,ExitCode   # look for FAILED or TIMEOUT
```

A task that hits the time limit leaves a truncated `.sam`. Rerun it with `sbatch --array=<task> 02.2_Cxt_AlignArray_Hisat.sh`.

**2.2.5 Alignment QC.** Run after Step 1 and Step 2.2 have finished for every sample:

```bash
sbatch MultiQC.sh
```

It scans the fastp `.json` reports and the `.hisat2.log` files, and writes `Cxt-CUTRUN-Pipeline-QC-fastp--HISAT2_multiqc_report.html` to `02.2.5_MultiQC_Hisat_aligned/`. Open the General Statistics table: the number of rows should match your sample count.

**2.3 Convert to BAM.** Once every `.sam` is confirmed good, build the list of SAM files (its line count is the array size, counting from 1):

```bash
mkdir -p logs
samdir=<path_to_02.2_Cxt_HisatAligned_Cleaned>
ls ${samdir}/*.sam > ${samdir}/sam_file_list.txt
N=$(wc -l < ${samdir}/sam_file_list.txt)
sbatch --array=1-${N} 02.3_runBam_array.sh
```

Check with `ls <outdir>/*.bam | wc -l` (should equal N) and `sacct`. A task fails if samtools hits a truncated SAM, so rerun Step 2.2 for that sample first. Once every BAM is confirmed good, the SAM files can be deleted to free scratch space.

**2.3.5 QC.** After 2.3, run `sbatch <path_to_repo>/CUT-RUN/02_Cxt_Alignment/02.3.5_QC_align.sh` from `02_Cxt_Alignment`. It checks every HISAT2 log for a final alignment rate and every BAM with `samtools quickcheck` and for an index, and warns about alignment rates below 20%.

**2.3.1 Filter reads.** After 2.3.5, keep properly paired, primary reads with MAPQ >= 10 (`samtools view -q 10 -f 2 -F 2308`; duplicates are kept). The unfiltered BAMs hold HISAT2's secondary alignments and low-MAPQ multi-mapped reads, which bamCompare and MACS2 would otherwise count. The script header explains the filter:

```bash
mkdir -p logs <path>/02.3.1_Cxt_BamFiltered
ls <path>/02.3_Cxt_BamConverted/*-Cxt.bam > <path>/02.3.1_Cxt_BamFiltered/bam_file_list.txt
sbatch --array=1-$(wc -l < <path>/02.3.1_Cxt_BamFiltered/bam_file_list.txt) 02.3.1_Filter_Bams_array.sh
```

**2.3.2 QC.** After 2.3.1, run `sbatch --dependency=afterok:<2.3.1 jobid> <path_to_repo>/CUT-RUN/02_Cxt_Alignment/02.3.2_QC_filter.sh`. It checks that every sample has a filtered BAM and index that passes `samtools quickcheck` with reads kept, and warns about samples that kept far fewer reads than others of their target.

**2.4 Merge replicates.** The array size is the number of conditions, not samples. Build the conditions list, then submit with that size:

```bash
bamdir=<path>/02.3.1_Cxt_BamFiltered
mergedir=<path>/02.4_Cxt_BamMerged_with_replicate_count
mkdir -p logs $mergedir
ls ${bamdir}/*.bam | xargs -n1 basename | sed 's/-R[0-9]-Cxt\.bam//' | sort -u > ${mergedir}/conditions.txt
sbatch --array=1-$(wc -l < ${mergedir}/conditions.txt) 02.4_BamMerge_With_replicate_counts_array.sh
```

BAM names must follow `<condition>-R<n>-Cxt.bam`. Outputs per condition: `<condition>-rep<digits>-merged-sorted.bam` and its `.bai`. The `-merged.bam` intermediates (already sorted) can be deleted.

**2.4.5 QC.** After 2.4, run `sbatch <path_to_repo>/CUT-RUN/02_Cxt_Alignment/02.4.5_QC_merge.sh` from `02_Cxt_Alignment`, and queue Step 3 behind it. It checks that every condition has a merged BAM, that the replicate tag in its name matches the replicate BAMs on disk, and that the merged read count equals the sum of the replicates. A 2.4 task killed during sorting leaves `*.tmp.NNNN.bam` files; a rerun then cannot create its own temporary files, skips them and loses reads without failing. The 2.4 script now deletes these files before sorting, and this check catches any read loss.

### Step 3: Peak calling (`CUT-RUN/03_MACS2_Peaks_New_Peaks`)

`03.1_New_flags_Macs2_PeakCalling_with_replicate_count.sh` calls peaks with MACS2 on every `*-merged-sorted.bam` from Step 2.4. It is a single job that loops over the samples, not an array. Environment: `macs2_env`.

```bash
mkdir -p logs
sbatch 03.1_New_flags_Macs2_PeakCalling_with_replicate_count.sh
```

- Input controls (names containing `-IN-`) are skipped as samples.
- ME (H3K9me3) samples are called with `--broad`. AC and SR samples use MACS2's default narrow peak calling.
- BAMs are treated as paired-end (`-f BAMPE`), duplicates are kept (`--keep-dup all`), the effective genome size is 800,000,000, the local background window is `--slocal 2372`, and the q-value cutoff is the default 0.05.
- Each sample is compared against the merged input of the same treatment and day, `<TREATMENT>-IN-<DAY>-rep*-merged-sorted.bam`, so Day 3 samples use the Day 3 input. The job log prints the input used for each sample.
- Output goes to `03.1_MacsPeaks_with_replicate_count/<sample>/`, with the MACS2 messages for all samples appended to `macs2.log`. Rerunning redoes every sample and overwrites its outputs.
- Samples with no input control, or no `rep<digits>` in the name, are reported and skipped. The job stops if MACS2 itself fails.

**3.2 QC.** After MACS2, run `bash <path_to_repo>/CUT-RUN/03_MACS2_Peaks_New_Peaks/03.2_QC_peaks.sh` from `03_MACS2_Peaks_New_Peaks`. It checks that every condition has a peak file with peaks, and reads the control file MACS2 recorded in each `_peaks.xls` to confirm it is from the same day as the sample. It warns about conditions with less than 25% of the median peak count for their target.

**3.3 and 3.4 Peak reproducibility (report only).** `03.3_PerReplicate_Macs2_array.sh` (array 1-72) calls peaks on each filtered replicate BAM with the same settings and pooled same-day input as 3.1. Then, on a compute node with `homer_env` active (for bedtools), `bash 03.4_Peak_Reproducibility.sh` counts how many pooled peaks overlap peaks in at least 2 of 3 replicates. Nothing downstream uses these peaks. Results of the final run: `CUT-RUN/QC/results_final_2026-12/peak_reproducibility.tsv`.

### Step 4: deepTools (`CUT-RUN/04_Deeptools`)

Environment for all Step 4 scripts: `deeptools_kernel_v2`. Submit from `04_Deeptools` in the repo (but `04.0.7`, `04.1` and `04.1.2` from the pipeline folder `$P/04_Deeptools`, see "Where to run each script"), except the two representative-replicate scripts (4.2 and 4.3 below), which are submitted from their own subfolders.

**4.0.4 Input QC.** After Step 2.3.1, `sbatch 04.0.4_QC_input_correlation.sh` correlates the input BAMs (10 kb bins, Spearman and Pearson) and flags any input that disagrees with the other two of its site and day. Results of the final run: `CUT-RUN/QC/results_final_2026-12/input_correlation/`.

**4.0 Input-subtracted bigWigs** (`00_Create_Bigwigs_Individual_Bams_ARRAY.sh`). One BAM per array task; each filtered treatment BAM from Step 2.3.1 is compared with the pooled input of the same treatment and day from Step 2.4 (`<TREATMENT>-IN-<DAY>-rep*-merged-sorted.bam`, the same input used for peak calling) using `bamCompare`: each BAM is BPM-normalized on its own, then the input is subtracted bin by bin:

```bash
mkdir -p logs
ls <BAM_INPUT_DIR>/*-Cxt.bam | grep -v -- '-IN-' > treatment_bam_list.txt
sbatch --array=1-$(wc -l < treatment_bam_list.txt) 00_Create_Bigwigs_Individual_Bams_ARRAY.sh
```

Output: `<sample>_inputsubtracted.bw` in `00_BigWig_Files_Individual_Bams/`. Finished samples are skipped on resubmission.

**4.0.5 and 4.0.6 QC.** After 4.0, run `bash <path_to_repo>/CUT-RUN/04_Deeptools/04.0.5_QC_bigwig.sh` from `04_Deeptools`. It checks for one non-empty bigWig per treatment BAM and reads the newest bigWig logs to confirm each one used an input from the same day. Before 4.1, run `sbatch <path_to_repo>/CUT-RUN/04_Deeptools/04.0.6_QC_tss.sh` and queue 4.1 behind it. It checks that `CtarK1_TSS_excl_artifacts.bed` has 1 bp rows with a strand and that every contig name in it is in the BAM header; if the names did not match, every plot would come out flat without an error.

**4.0.7 bigWig lists.** From `$P/04_Deeptools`, run `bash <path_to_repo>/CUT-RUN/04_Deeptools/04.0.7_Make_bw_chunks.sh`. It writes `bw_chunks/chunk_<GROUP>.txt` (18 bigWigs per group), which 4.1 reads, and stops if a chunk file already exists.

**4.1 Signal matrices** (`04.1_ComputeMatrix_Individual_array.sh`). One group (BF, MP, SF, ZH) per array task, TSS -2 kb to +2 kb. It reads the bigWigs listed in `bw_chunks/chunk_<GROUP>.txt` and the `CtarK1_TSS_excl_artifacts.bed` regions, and writes `matrix_<GROUP>.gz` and `region_<GROUP>.bed`:

```bash
ls bw_chunks/
sbatch <path_to_repo>/CUT-RUN/04_Deeptools/04.1_ComputeMatrix_Individual_array.sh
```

**4.1.2 Combine the groups** (`04.1.2_ComputeMatrix_Individual_array_RUN_THIS_AFTER.sh`). Run after 4.1 has finished for every group. It uses `computeMatrixOperations cbind` to put the samples of all four groups side by side:

```bash
sbatch <path_to_repo>/CUT-RUN/04_Deeptools/04.1.2_ComputeMatrix_Individual_array_RUN_THIS_AFTER.sh
computeMatrixOperations info -m matrix_combined_gene_only_bed_file.gz
```

`cbind` matches regions by name against the first matrix. Regions missing from a later matrix become NA, and regions found only in a later matrix are dropped, without any message. Every group matrix should therefore be built from the same set of regions, so do not use `--skipZeros` in 4.1. Compare `wc -l region_*.bed` across the four groups to check.

**4.2 Profile plots by group** (`04.2_BF_...`, `04.2_MP_...`, `04.2_SF_...`, `04.2_ZH_Plot_profile_Individual_Bams_Dynamic_sample_naming.sh`). Run after 4.1.2. The four scripts are the same except for the group name, job name, plot title and line colors. Each is a single job (not an array) that draws every replicate of one group as its own line around the TSS (-2 kb to +2 kb), one plot per target (AC, ME, SR) and day (D1, D3):

```bash
mkdir -p logs
sbatch 04.2_BF_Plot_profile_Individual_Bams_Dynamic_sample_naming.sh
```

The samples are found from the bigWigs in `00_BigWig_Files_Individual_Bams/`, so new replicates are picked up automatically, and their names must match the sample labels in the combined matrix. A target/day with no samples for the group is skipped. Each plot can hold 8 replicates, the number of colors in `COLOR_PALETTE`. The y-axis is fixed at -0.3 to 0.8. Run the four group scripts one at a time, because they all write the same `matrix_<TARGET>_<DAY>_ALL.gz` files. Outputs: `Figures/<TARGET>_<DAY>_<GROUP>_profile.png` and `matrix_<TARGET>_<DAY>_<GROUP>.gz`. Check with `ls Figures/*_BF_profile.png` (6 plots) and `grep "samples:" logs/*.log`.

**4.3 Heatmaps** (`04.3_HeatMap_Individual_Bams_By_Treatment_updated.sh`). Run after 4.1.2. One heatmap per target and day, with every replicate of every group as its own panel. A title is required, and the script exits with an error without one. Each heatmap is titled `<Base Title> - <TARGET> <DAY>`:

```bash
mkdir -p logs
sbatch 04.3_HeatMap_Individual_Bams_By_Treatment_updated.sh "Base Title"
```

The sample list is read from the combined matrix, so no other input files are needed. Outputs: `Figures/matrix_<TARGET>_<DAY>_all_pops_heatmap.png` and `matrix_<TARGET>_<DAY>_all_pops.gz`. The log ends with a list of the heatmaps and their sizes.

**4.2 Representative-replicate profile plots** (`04.2_Representative_Replicates/04.2_All_Marks_By_Day_Profile_HardCoded_Yaxis.sh`). Run after 4.1.2. One plot per target (AC, ME, SR) and day (D1, D3), with one line per group (BF, MP, ZH, SF), each drawn from a single representative replicate so the four groups can be compared on one graph. It is a single job (not an array) with 2 CPUs, 64 GB and 1 hour. Submit from `04_Deeptools/04.2_Representative_Replicates`:

```bash
mkdir -p logs
sbatch 04.2_All_Marks_By_Day_Profile_HardCoded_Yaxis.sh
```

Which replicate represents each group, target and day is set in the `REP_MAP` table at the top of the script (for example `[BF_AC_D1]="R2"`). Every combination needs an entry; a missing entry, or a replicate that is not in the matrix, leaves that group off the plot with a message and the job still finishes. The y-axis is fixed for every plot (`YMIN` -0.10, `YMAX` 0.55); change both values if new data falls outside that range. Outputs: `Figures/All_Marks_By_Day/<DAY>/<TARGET>_<DAY>_AllMarks.png` (6 plots) and `matrix_<TARGET>_<DAY>_AllMarks.gz` in `04_Deeptools`. Check with:

```bash
ls Figures/All_Marks_By_Day/D1 Figures/All_Marks_By_Day/D3   # 3 plots in each
grep "skipping" logs/*.log                                    # groups or plots left out
grep "using" logs/*.log                                       # which sample was chosen for each group
```

**4.3 Representative-replicate heatmaps** (`04.3_Representative_Replicates_heat_maps/04.3_Heat_Maps.sh`). Run after 4.1.2. The same representative replicates as 4.2, shown as heatmaps: one per target and day, with one side-by-side panel per group (SF, BF, MP, ZH). It is a single job with 8 CPUs, 64 GB and 4 hours. A title is required, and the script exits with an error without one. Each heatmap is titled `<Base Title> - <TARGET> <DAY>`. Submit from `04_Deeptools/04.3_Representative_Replicates_heat_maps`:

```bash
mkdir -p logs
sbatch 04.3_Heat_Maps.sh "Base Title"
```

Its `REP_MAP` must be identical to the one in the 4.2 script, so the heatmaps and profile plots show the same samples; if you change one, change the other. Outputs: `Figures/All_Marks_By_Day_Heatmap/<DAY>/<TARGET>_<DAY>_AllMarks_heatmap.png` (6 heatmaps) and `matrix_<TARGET>_<DAY>_AllMarks_Heatmap.gz` in `04_Deeptools`. Check with `ls` on the `D1` and `D3` folders and `grep "skipping" logs/*.log`. Unlike 4.2, this job ends with an error if any target or day was skipped or failed.

## Known issues and notes

- **Input pairing (fixed November 2026).** Steps 3 and 4.0 used a Day 1 input control for every sample, including Day 3. Inputs must come from the same day as the sample (any three inputs from that day; replicate numbers need not match). The November 2026 rerun applies this; see `CUT-RUN/RERUN_2026-11.md`.
- **Timed-out alignments.** A HISAT2 task that reaches its time limit leaves a truncated `.sam`; rerun that task before converting to BAM.
- **Email address.** Every script has a `--mail-user` line. Change it to your own.
- **The `@` in the Alpine path breaks HISAT2.** Activate `hisat2_env_fixed` through `/projects/.colostate.edu/<user>`, and escape the `@` in its `Config_heavy.pl` once after building it. Without both, `hisat2` exits with code 255 and logs `Global symbol "@colostate"`. The commands are in `CUT-RUN/RERUN_2026-11.md`.
- **Build conda envs as a batch job.** `conda create` on the login node can hang for an hour on `/projects`. Run it with `sbatch --wrap` instead.

## Reference genome

- **Assembly:** *Culex tarsalis* CtarK1 (Kern National Wildlife Refuge colony), Main et al. 2021, [Whole-genome assembly of *Culex tarsalis*](https://doi.org/10.1093/g3journal/jkaa063), G3 11(2):jkaa063. Genome and annotation files: <https://osf.io/mdwqx/>
- **Annotation:** `Culex-tarsalis_knwr_BASEFEATURES_CtarK1.gff3`
- **Derived files:** `genes_only.gff3`, `CtarK1_TSS.bed`, and `Culex-tarsalis_knwr_CtarK1.bed`, built with the steps in `Bed_file_instructions.txt` and `Gene_only_bed_instructions.txt`
- The HISAT2 index is built in Step 2.1 and kept in `00_Cxt_Indexed_Genome/hisatIndex/`
- No Step 1 to 4 script reads the annotation directly. Step 4.1 reads only `CtarK1_TSS.bed`, expected at `Cxt_Cut_Run_Pipeline/00_Cxt_Genome/Genome_gff/CtarK1_TSS.bed`. Keep a copy of the three derived files in `/projects`, because scratch deletes them after 90 days. The RNA-seq steps use their own annotation, in the [Culex-RNA-Seq](https://github.com/yates13/Culex-RNA-Seq) repository.

## Data

Raw sequencing reads are not included in this repository. The raw FASTQs, named `<sample>_R1_001.fastq.gz` and `<sample>_R2_001.fastq.gz` with a `.md5` beside each, sit in three sequencing-round folders inside `Cxt_Cut_Run_Raw_Files`. Step 1.0.1 links them into one folder, `00_Merged_Raw`, and fastp reads from there, with the array sized to the number of R1 files (96 in our run). Scratch deletes files after 90 days, so restore the full set from your backup before rerunning Step 1.

## Notes

- Large outputs (BAMs, bigWigs, matrices) and the `logs/` folders are not tracked in this repo.
- November 2026 rerun notes (changes, QC findings, the `@` fix): `CUT-RUN/RERUN_2026-11.md`
- Contact: [Shawn / shawn.yates@colostate.edu]

## TODO

- [x] Add the R scripts (including `Gvis_Function`) to the repo and document how to run them
- [ ] Rebuild the lost conda environments (`fastp_env`, `macs2_env`, `deeptools_kernel_v2`) in `/projects` from the specs in [Alpine_Conda_Envs](https://github.com/yates13/Alpine_Conda_Envs) and confirm they work with `bash scripts/verify_envs.sh`
- [x] Switch Steps 3 and 4.0 to same-day input controls (November 2026)
- [x] Finish updating the scripts through Step 4, including the representative-replicate scripts
- [x] Remove the HOMER step (not part of this analysis)
- [x] Document the `Cxt_Genome` path in `02.1` (it follows where the genome is saved)
- [x] Move the conda environment specs to Alpine_Conda_Envs
- [x] Confirm which environment the Step 2 scripts use (`hisat2_env_fixed`; `rnaPseudo_clean2` has no HISAT2, samtools or MultiQC)
- [x] Add the `multiqc_env` and `hisat2_env_fixed` specs to Alpine_Conda_Envs (the `Config_heavy.pl` `@` fix stays a documented manual step: `CUT-RUN/GOTCHAS.md`, `CUT-RUN/RERUN_2026-11.md`)
- [ ] Back up pipeline results and raw reads off scratch (earlier results are backed up; the final Dec 8–9, 2026 outputs of Steps 5–7 are not yet; scratch purge about Feb 18, 2027)
- [x] Use one `--mail-user` address across all scripts
- [ ] Delete superseded outputs on scratch, then rename the dated output folders (e.g. `05_DiffBind_2026-12-08_group`) and update the scripts that read them, in one commit
