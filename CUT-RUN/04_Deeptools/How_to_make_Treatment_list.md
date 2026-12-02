# BAM_INPUT_DIR and TREATMENT_LIST are variables from 00_Create_Bigwigs_Individual_Bams_ARRAY.sh (BAM_INPUT_DIR = 02.3.1_Cxt_BamFiltered).
# Run once, before submitting the array job
ls "${BAM_INPUT_DIR}"/*-Cxt.bam | grep -v -- '-IN-' > "$TREATMENT_LIST"
wc -l "$TREATMENT_LIST"   # confirm it says 72
