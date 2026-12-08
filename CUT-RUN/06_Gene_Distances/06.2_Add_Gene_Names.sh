#!/usr/bin/env bash
#SBATCH --partition=acpu
#SBATCH --job-name=addGeneNames
#SBATCH --output=logs/%x.%j.out
#SBATCH --error=logs/%x.%j.err
#SBATCH --time=00:30:00
#SBATCH --qos=cpu-normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=shawn.yates@colostate.edu
################################################################################
# STEP 6.2: add v4 gene names to the Step 6.1 gene-distance tables (one job)
#
# RUNS:    06.2_Add_Gene_Names_Alpine.R (same folder as this script)
# NEEDS:   Step 6.1 (06_Gene_Distances_2026-12-08_group/) and the Known_Genes v4 gene table (/projects backup)
# OUTPUT:  Round1_Round2_With_Duplicates/06.2_Gene_Names_2026-12-08_group/  (NEW; stops if it exists)
# ENV:     diffbind_env (base R only)
# NOTES:   Run "mkdir -p logs" in the folder you submit from.
################################################################################
set -eo pipefail
PROJ=/projects/c832500103@colostate.edu
source ${PROJ}/miniforge3/etc/profile.d/conda.sh || { echo "ERROR: conda.sh not found" >&2; exit 1; }
conda activate ${PROJ}/conda_envs/diffbind_env || { echo "ERROR: conda activate diffbind_env failed" >&2; exit 1; }
SCRIPT_DIR=/scratch/alpine/c832500103@colostate.edu/Cxt_Cut_Run_Pipeline/Culex-Tarsalis-CUT-RUN-and-RNA-Seq/CUT-RUN/06_Gene_Distances
Rscript "${SCRIPT_DIR}/06.2_Add_Gene_Names_Alpine.R"
