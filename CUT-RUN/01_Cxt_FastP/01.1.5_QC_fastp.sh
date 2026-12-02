#!/usr/bin/env bash
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --job-name=QC_fastp
#SBATCH --output=logs/%x.%j.out
#SBATCH --error=logs/%x.%j.err
#SBATCH --time=0:15:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G

################################################################################
# QC for Step 1.1 (fastp). Run after 01.1_fastp_Cxt.sh and 01.1_fix_sample_names.sh. Also needs FastqTrimmed.txt (built from the fastp output after renaming).
# Checks: trimmed R1/R2 and fastp report for every sample. WARN: reads after filtering < 25% of the target median.
# Output: QC/fastp_qc.tsv and QC/fastp_summary.txt in Round1_Round2_With_Duplicates.
# FAIL exits 1 (cancels anything queued behind it with afterok); WARN exits 0.
#
# Run from 01_Cxt_FastP (it needs a logs/ folder):
#   bash   01.1.5_QC_fastp.sh                       # quick; sbatch also works
#   sbatch --dependency=afterok:<jobid of the step> 01.1.5_QC_fastp.sh
################################################################################

# STEP names this QC step: output goes to QC/fastp_qc.tsv (one row per sample) and QC/fastp_summary.txt (PASS / WARN / FAIL lines).
STEP=fastp
# qc_lib.sh supplies the paths (FASTP = the fastp output folder), samples() = sample names from FastqTrimmed.txt, N = how many, low_outliers(), and pass / warn / fail / finish.
# NOTE: FastqTrimmed.txt is built from the files in the fastp output folder (see the 02.2 header), so this check cannot notice a sample that fastp never wrote.
# 01.0.3 covers that case: it compares the number of raw FASTQs with 2 x N.
source /scratch/alpine/.colostate.edu/c832500103/Cxt_Cut_Run_Pipeline/Culex-Tarsalis-CUT-RUN-and-RNA-Seq/CUT-RUN/QC/qc_lib.sh

# Table columns: reads_after_filter = total_reads after filtering, from the fastp JSON. It counts BOTH mates (R1 + R2), so read pairs = value / 2.
# dup_pct = fastp duplication-rate estimate x 100.
printf 'sample\ttarget\treads_after_filter\tdup_pct\n' > "$TSV"
nmiss=0
# One pass per sample in FastqTrimmed.txt: find its fastp JSON, confirm the trimmed R1 and R2 exist, then read two numbers from the JSON.
for s in $(samples); do
    # The fastp JSON/HTML keep the old _Cxt name for samples renamed by 01.1_fix_sample_names.sh, so try the current name first, then the old one.
    j="$FASTP/${s}_fastp.json"; [[ -f $j ]] || j="$FASTP/${s/-Cxt/_Cxt}_fastp.json"
    # FAIL if either trimmed FASTQ is missing. This only tests that the files exist; they are not opened, so a truncated file would pass here.
    [[ -f "$FASTP/${s}_R1_trimmed.fastq.gz" && -f "$FASTP/${s}_R2_trimmed.fastq.gz" ]] || { fail "$s: trimmed R1/R2 missing"; continue; }
    [[ -f $j ]] || { fail "$s: fastp json missing"; nmiss=$((nmiss+1)); continue; }
    # reads = the second total_reads in the JSON, which is the after-filtering total (the first is before filtering). The JSON is read with grep, not a JSON parser.
    reads=$(grep -m2 '"total_reads"' "$j" | tail -1 | tr -dc '0-9')
    # dup = fastp duplication rate (a fraction); the table shows it x 100.
    dup=$(grep -A1 '"duplication"' "$j" | grep '"rate"' | head -1 | sed 's/.*: *//; s/,//')
    # target = second dash-separated part of the sample name (AC, ME, SR or IN); it is the group used for the outlier check below.
    printf '%s\t%s\t%s\t%.2f\n' "$s" "$(echo $s | cut -d- -f2)" "$reads" "$(echo "$dup*100" | bc -l)" >> "$TSV"
done
# PASS only if no FAIL was recorded above (missing trimmed R1/R2 or missing fastp JSON).
[[ $nfail -eq 0 ]] && pass "$N samples: trimmed R1/R2 and fastp report present"
# WARN (not FAIL) for any sample below 25% of the median read count of its target (WARN_FRAC in qc_lib.sh).
while read -r s g v m; do warn "$s: $v reads after filtering (median for $g: $m)"; done < <(low_outliers 2 3 "$TSV")

# Print the totals, write QC/fastp_summary.txt, and exit 1 if any FAIL, otherwise 0.
finish
