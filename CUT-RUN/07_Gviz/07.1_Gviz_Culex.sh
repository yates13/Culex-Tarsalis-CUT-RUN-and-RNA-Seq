#!/usr/bin/env bash
#SBATCH --partition=acpu
#SBATCH --job-name=Gviz_07.1
#SBATCH --output=logs/%x.%j.out
#SBATCH --error=logs/%x.%j.err
#SBATCH --time=00:30:00
#SBATCH --qos=cpu-normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=shawn.yates@colostate.edu

################################################################################
# STEP 7.1: Gviz genome-track figures for one DiffBind contrast (one job)
#
# RUNS:    07.1_Gviz_Culex_Alpine.R (same folder as this script)
# NEEDS:   Step 7.0 (CtarK1_Gviz_Meta_Alpine.csv), Step 5.0 (DiffBind CSVs),
#          Step 4 bigWigs, Step 3.1 pooled peaks
# OUTPUT:  Round1_Round2_With_Duplicates/07_Gviz/<contrast>_groupcall_FDR_<fdr>_<direction>_<mean|replicates>_<timestamp>/  (NEW)
# USAGE:   mkdir -p logs   (in the folder you submit from, e.g. this repo folder)
#          sbatch 07.1_Gviz_Culex.sh                        # USER SETTINGS in the R script
#          sbatch 07.1_Gviz_Culex.sh ZH BF SR D1 0.1 up 5    # targetPop refPop mark day FDR direction topN
#          8th argument (optional): coverage mode, mean (default) or replicates (one track per replicate), e.g.
#          sbatch 07.1_Gviz_Culex.sh ZH BF SR D1 0.1 up 17 mean
#          9th argument (optional): gene IDs to plot, comma-separated; each must be a candidate in that contrast and direction:
#          sbatch 07.1_Gviz_Culex.sh ZH BF SR D1 0.1 up 5 mean gene14154,gene4767
# TIME:    --time=00:30:00 is the default above; the 17-plot runs were submitted with sbatch --time=01:00:00 ...
# ENV:     gviz_env
################################################################################

set -eo pipefail

PROJ=/projects/c832500103@colostate.edu
source ${PROJ}/miniforge3/etc/profile.d/conda.sh || { echo "ERROR: conda.sh not found" >&2; exit 1; }
conda activate ${PROJ}/conda_envs/gviz_env || { echo "ERROR: conda activate gviz_env failed" >&2; exit 1; }

SCRIPT_DIR=/scratch/alpine/c832500103@colostate.edu/Cxt_Cut_Run_Pipeline/Culex-Tarsalis-CUT-RUN-and-RNA-Seq/CUT-RUN/07_Gviz
Rscript "${SCRIPT_DIR}/07.1_Gviz_Culex_Alpine.R" "$@"
