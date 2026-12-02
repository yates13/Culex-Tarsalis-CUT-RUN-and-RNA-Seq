#!/bin/bash
#SBATCH --partition=acpu
#SBATCH --job-name=Ctark1Build
#SBATCH --output=logs/%x.%j.out
#SBATCH --error=logs/%x.%j.err
#SBATCH --time=4:00:00
#SBATCH --qos=cpu-normal
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mail-type=ALL
#SBATCH --mail-user=shawn.yates@colostate.edu  # CHANGE to your own address

################################################################################
# STEP 2.1: Build the HISAT2 index for the C. tarsalis CtarK1 genome
#
# INPUT:   Cxt_Genome/CtarK1.fa   (relative to the folder you submit from)
# OUTPUT:  CtarK1_index.*.ht2     (8 files, written one folder up from Cxt_Genome)
# ENV:     hisat2_env_fixed (must contain hisat2; see the conda activate line below)
#
# Submit from the folder that CONTAINS Cxt_Genome/:
#     mkdir -p logs
#     sbatch 02.1_runBuildCtark1Genome_alpine.sh
################################################################################

#SCRATCH=/scratch/alpine/.colostate.edu/c832500103
PROJ=/projects/.colostate.edu/c832500103   # no "@": Perl in hisat2 breaks on it
# module purge clears any modules loaded on the login node, so only the conda environment tools are used.
module purge

# Load conda
# Old conda setup (rnaPseudo_clean under scratch), kept for reference and not used. The active setup is the miniforge3 one below.
#source ${SCRATCH}/miniconda3/etc/profile.d/conda.sh || { echo "ERROR: conda.sh not found at ${SCRATCH}/miniconda3" >&2; exit 1; }
#conda activate ${SCRATCH}/conda_envs/rnaPseudo_clean || { echo "ERROR: conda activate rnaPseudo_clean failed" >&2; exit 1; }

source ${PROJ}/miniforge3/etc/profile.d/conda.sh || { echo "ERROR: conda.sh not found at ${PROJ}/miniforge3" >&2; exit 1; }
conda activate ${PROJ}/conda_envs/hisat2_env_fixed || { echo "ERROR: conda activate hisat2_env_fixed failed" >&2; exit 1; }

set -eo pipefail

# Move into genome directory
cd Cxt_Genome

# Build HISAT2 index
# No --ss, --exon or --snp files are given, so this builds a plain (linear) index from the genome FASTA only. For a linear index the HISAT2 default -k is 5 (used in 02.2).
# The index name prefix is ../CtarK1_index, so the 8 .ht2 files are written in the folder you submitted from (the one that contains Cxt_Genome/). -p 8 uses 8 threads although 16 CPUs are requested above.
# 02.2 reads the index from 00_Cxt_Indexed_Genome/hisatIndex/CtarK1_index (INDEX in 02.2), so the .ht2 files must end up in that folder.
hisat2-build -p 8 CtarK1.fa ../CtarK1_index
