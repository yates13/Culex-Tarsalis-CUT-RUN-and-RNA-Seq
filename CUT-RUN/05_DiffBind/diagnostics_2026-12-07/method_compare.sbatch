#!/bin/bash
#SBATCH --partition=acpu
#SBATCH --job-name=method_compare
#SBATCH --output=results/%x.%j.out
#SBATCH --error=results/%x.%j.err
#SBATCH --time=04:00:00
#SBATCH --qos=cpu-normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=shawn.yates@colostate.edu

source /projects/c832500103@colostate.edu/miniforge3/etc/profile.d/conda.sh
conda activate /projects/c832500103@colostate.edu/conda_envs/diffbind_env
Rscript results/method_compare.R
