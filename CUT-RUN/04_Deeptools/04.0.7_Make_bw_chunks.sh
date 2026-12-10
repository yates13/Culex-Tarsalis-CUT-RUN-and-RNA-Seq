#!/usr/bin/env bash
################################################################################
# STEP 4.0.7: list each group's bigWigs for 04.1 (bw_chunks/chunk_<GROUP>.txt)
#
# RUN:     cd $RUN/04_Deeptools && bash $REPO/CUT-RUN/04_Deeptools/04.0.7_Make_bw_chunks.sh [out_dir]
#          (ls only, seconds; login node is fine). out_dir defaults to bw_chunks.
# NEEDS:   Step 4.0 bigWigs (00_BigWig_Files_Individual_Bams/*_inputsubtracted.bw)
# OUTPUT:  <out_dir>/chunk_BF.txt, chunk_MP.txt, chunk_SF.txt, chunk_ZH.txt:
#          one full path per line, 18 per group (3 marks x 2 days x 3 replicates),
#          in ls order (04.1 reads them in this order). Stops if a chunk file exists.
# NOTES:   Paths use the no-"@" form (.colostate.edu/c832500103); see GOTCHAS.md.
#          Checked 2026-12-08: ls reproduces the existing chunk files exactly (all 4 groups).
################################################################################
set -euo pipefail
B=/scratch/alpine/.colostate.edu/c832500103/Cxt_Cut_Run_Pipeline/Round1_Round2_With_Duplicates/04_Deeptools/00_BigWig_Files_Individual_Bams   # [EDIT]
OUT=${1:-bw_chunks}
mkdir -p "$OUT"
for p in BF MP SF ZH; do
  f="$OUT/chunk_${p}.txt"
  [[ -e $f ]] && { echo "ERROR: $f exists; nothing overwritten" >&2; exit 1; }
  ls "$B"/${p}-*_inputsubtracted.bw > "$f"
  n=$(wc -l < "$f")
  [[ $n -eq 18 ]] || { echo "ERROR: $f has $n bigWigs, expected 18" >&2; exit 1; }
  echo "$f: $n"
done
