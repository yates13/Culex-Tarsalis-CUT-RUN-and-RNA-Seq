# Some samples had the incorrect name and need to be fixed before moving forward, Run these two commands in FASTQ directory to find and fix the names 
# Run from the fastp output folder (01.1_Cxt_fastp_out): the patterns below match files in the current folder only, and this script does not cd there.
# Why: three samples (BF-SR-D1-R1, SF-SR-D1-R2, SF-SR-D1-R3 in the Nov 2026 rerun) had _Cxt instead of -Cxt in the raw file name; downstream steps expect <TREATMENT>-<TARGET>-<DAY>-R<n>-Cxt.
# Only the first _Cxt in a name is replaced, and only the trimmed FASTQs are renamed: the fastp .json/.html keep the old name (01.1.5_QC_fastp.sh looks for both spellings).
# mv overwrites silently if the new name already exists. A rerun prints "cannot stat" for the unmatched pattern and changes nothing.
for f in *_Cxt_R1_trimmed.fastq.gz; do mv "$f" "${f/_Cxt/-Cxt}"; done
# Same rename for the R2 mates, so both mates of a sample keep matching names.
for f in *_Cxt_R2_trimmed.fastq.gz; do mv "$f" "${f/_Cxt/-Cxt}"; done


