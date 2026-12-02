#!/usr/bin/env bash
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --job-name=QC_raw
#SBATCH --output=logs/%x.%j.out
#SBATCH --error=logs/%x.%j.err
#SBATCH --time=0:15:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G

################################################################################
# QC for Step 1.0 (merge + checksums). Run after 01.0.2_Md5sum_Check.sh has finished. Also needs FastqTrimmed.txt (see the NOTE below).
# Checks: FASTQ count = 2 x samples; every checksum OK. WARN: files with no .md5.
# Output: QC/raw_qc.tsv and QC/raw_summary.txt in Round1_Round2_With_Duplicates.
# FAIL exits 1 (cancels anything queued behind it with afterok); WARN exits 0.
#
# Run from 01_Cxt_FastP (it needs a logs/ folder):
#   bash   01.0.3_QC_raw.sh                       # quick; sbatch also works
#   sbatch --dependency=afterok:<jobid of the step> 01.0.3_QC_raw.sh
################################################################################

# STEP names this QC step: output goes to QC/raw_qc.tsv (table) and QC/raw_summary.txt (PASS / WARN / FAIL lines).
STEP=raw
# qc_lib.sh supplies the paths (RAW = 00_Merged_Raw), N = number of samples listed in FastqTrimmed.txt, the helpers pass / warn / fail / need / finish,
# and the files TSV and SUM. NOTE: FastqTrimmed.txt is made by hand after fastp (see the 02.2 header), so this check can only run once Step 1.1 and that list exist.
source /scratch/alpine/.colostate.edu/c832500103/Cxt_Cut_Run_Pipeline/Culex-Tarsalis-CUT-RUN-and-RNA-Seq/CUT-RUN/QC/qc_lib.sh

# 1. FAIL and stop if 01.0.2 has not produced its results file.
need "$RAW/md5_results.tsv"
# 2. Count the raw FASTQs: there must be 2 per sample (R1 + R2). N comes from the trimmed-sample list, so this cross-checks raw files against samples carried forward.
nfq=$(ls "$RAW"/*.fastq.gz 2>/dev/null | wc -l)
[[ $nfq -eq $((2*N)) ]] && pass "$nfq FASTQs in 00_Merged_Raw (2 x $N samples)" || fail "$nfq FASTQs in 00_Merged_Raw, expected $((2*N))"
# 3. Copy the checksum results into QC/raw_qc.tsv (the table for this step).
cp "$RAW/md5_results.tsv" "$TSV"
# 4. Count rows by status. Rows must equal FASTQs, otherwise some array tasks never wrote a result (still running, killed, or a lost append).
ok=$(grep -c '^OK' "$TSV"); bad=$(grep -c '^FAIL' "$TSV"); mis=$(grep -c '^MISSING' "$TSV")
[[ $((ok+bad+mis)) -eq $nfq ]] || fail "md5_results.tsv has $((ok+bad+mis)) rows for $nfq FASTQs (some tasks did not finish)"
# 5. Any checksum FAIL means a corrupted or truncated file: FAIL (exit 1, so anything queued behind this with afterok is cancelled).
[[ $bad -eq 0 ]] && pass "no checksum failures ($ok OK)" || fail "$bad checksum FAIL: $(grep '^FAIL' "$TSV" | cut -f2 | tr '\n' ' ')"
# 6. A file with no .md5 cannot be verified: WARN only (01.0.1 would already have flagged it).
[[ $mis -eq 0 ]] || warn "$mis file(s) with no .md5 to check: $(grep '^MISSING' "$TSV" | cut -f2 | tr '\n' ' ')"

# 7. Print the totals, write QC/raw_summary.txt, and exit 1 if any FAIL, otherwise 0.
finish
