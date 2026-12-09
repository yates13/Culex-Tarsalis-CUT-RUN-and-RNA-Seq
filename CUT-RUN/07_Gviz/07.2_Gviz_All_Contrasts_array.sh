#!/usr/bin/env bash
#SBATCH --partition=acpu
#SBATCH --job-name=Gviz_07.2
#SBATCH --output=logs/%x.%A_%a.out
#SBATCH --error=logs/%x.%A_%a.err
#SBATCH --time=00:30:00
#SBATCH --qos=cpu-normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --array=0-47%8
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=shawn.yates@colostate.edu

################################################################################
# STEP 7.2: Gviz figures for the top genes of EVERY contrast, both directions
#
# RUNS:    07.1_Gviz_Culex_Alpine.R once per array task (same settings as 07.1)
# TASKS:   48 = 3 marks (AC ME SR) x 2 days (D1 D3) x 4 pairs (BF-SF MP-BF ZH-BF ZH-MP)
#          x 2 directions (up = higher in the first group, down = higher in the second)
#          task i: direction = i%2, pair = (i/2)%4, day = (i/8)%2, mark = i/16
#          e.g. 0 = BF vs SF AC D1 up; 15 = ZH vs MP AC D3 down; 47 = ZH vs MP SR D3 down
# NEEDS:   same as 07.1 (07.0 sample sheet, 05.0 DiffBind CSVs, bigWigs, pooled peaks,
#          and 07_Gviz/reference/ already built by an earlier 07.1 run: the tasks only read it)
# OUTPUT:  one NEW folder per task in Round1_Round2_With_Duplicates/07_Gviz/
#          <contrast>_groupcall_FDR_<fdr>_<direction>_<mode>_<timestamp>/ (as 07.1)
#          A task with no candidate genes writes candidates.csv and run_settings.txt only.
# USAGE:   cd $RUN/07_Gviz && mkdir -p logs
#          sbatch $REPO/CUT-RUN/07_Gviz/07.2_Gviz_All_Contrasts_array.sh [FDR] [topN] [mean|replicates]
#          defaults: 0.1 5 mean. Test first: sbatch --array=0,15 ... (overrides the line above)
# NOTES:   Candidates are ranked as in 07.1: a significant site in the chosen direction,
#          inside a TSS +/- 2 kb window and inside a pooled peak of the higher group,
#          best FDR first. Sites with zero reads in the lower group rank high.
#          %8 limits it to 8 tasks at once (64G each).
# ENV:     gviz_env
################################################################################

set -eo pipefail

FDR=${1:-0.1}
TOPN=${2:-5}
MODE=${3:-mean}

MARKS=(AC ME SR)
DAYS=(D1 D3)
PAIRS=("BF SF" "MP BF" "ZH BF" "ZH MP")
DIRS=(up down)

i=${SLURM_ARRAY_TASK_ID:?"run with sbatch (array task id missing)"}
(( i >= 0 && i <= 47 )) || { echo "ERROR: task id $i outside 0-47" >&2; exit 1; }
DIR=${DIRS[$(( i % 2 ))]}
PAIR=${PAIRS[$(( (i / 2) % 4 ))]}
DAY=${DAYS[$(( (i / 8) % 2 ))]}
MARK=${MARKS[$(( i / 16 ))]}
read -r TGT REF <<< "$PAIR"
echo "task $i: ${TGT} vs ${REF} ${MARK} ${DAY}  FDR <= ${FDR}  ${DIR}  top ${TOPN}  ${MODE}"

PROJ=/projects/c832500103@colostate.edu
source ${PROJ}/miniforge3/etc/profile.d/conda.sh || { echo "ERROR: conda.sh not found" >&2; exit 1; }
conda activate ${PROJ}/conda_envs/gviz_env || { echo "ERROR: conda activate gviz_env failed" >&2; exit 1; }

SCRIPT_DIR=/scratch/alpine/c832500103@colostate.edu/Cxt_Cut_Run_Pipeline/Culex-Tarsalis-CUT-RUN-and-RNA-Seq/CUT-RUN/07_Gviz
Rscript "${SCRIPT_DIR}/07.1_Gviz_Culex_Alpine.R" "$TGT" "$REF" "$MARK" "$DAY" "$FDR" "$DIR" "$TOPN" "$MODE"
