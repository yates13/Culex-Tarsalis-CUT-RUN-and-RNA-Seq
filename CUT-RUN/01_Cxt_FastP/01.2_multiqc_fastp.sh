#!/bin/bash
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --job-name=MultiQC_fastp
#SBATCH --output=logs/%x.%j.out
#SBATCH --error=logs/%x.%j.err
#SBATCH --time=0:30:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G

################################################################################
# STEP 1.2: Summarize the fastp reports for all samples with MultiQC
#
# INPUT:   the *_fastp.json files in 01.1_Cxt_fastp_out (from 01.1_fastp_Cxt.sh)
# OUTPUT:  MultiQC report in 01.2_FastP_MultiQC/MultiQC_out
# ENV:     multiqc_env (contains multiqc)
#
# Submit from the folder that holds a logs/ directory:
#     mkdir -p logs
#     sbatch 01.2_multiqc_fastp.sh
# (It is light enough to run directly with `bash 01.2_multiqc_fastp.sh` too.)
################################################################################

# MultiQC reads the fastp JSON files and builds one HTML report summarizing the fastp numbers for every sample.
# It is a visual summary only and checks no values: the PASS / WARN / FAIL gate for this step is 01.1.5_QC_fastp.sh.
SCRATCH=/scratch/alpine/.colostate.edu/c832500103
PIPE=${SCRATCH}/Cxt_Cut_Run_Pipeline/Round1_Round2_With_Duplicates

# FASTP_OUT = where 01.1 wrote the *_fastp.json files. MQC_OUT = where the report goes (MultiQC default names: multiqc_report.html and a multiqc_data folder).
FASTP_OUT=${PIPE}/01_Cxt_FastP/01.1_Cxt_fastp_out
MQC_OUT=${PIPE}/01_Cxt_FastP/01.2_FastP_MultiQC/MultiQC_out

PROJ=/projects/c832500103@colostate.edu
source ${PROJ}/miniforge3/etc/profile.d/conda.sh || { echo "ERROR: conda.sh not found at ${PROJ}/miniforge3" >&2; exit 1; }
conda activate ${PROJ}/conda_envs/multiqc_env || { echo "ERROR: conda activate multiqc_env failed" >&2; exit 1; }

set -eo pipefail

# Stop with an error if the fastp output folder does not exist.
[[ -d "$FASTP_OUT" ]] || { echo "ERROR: fastp output folder not found: $FASTP_OUT" >&2; exit 1; }
mkdir -p "$MQC_OUT"

# multiqc searches FASTP_OUT for report files it recognises (here the fastp JSONs) and writes the report to MQC_OUT.
multiqc "$FASTP_OUT" -o "$MQC_OUT"
