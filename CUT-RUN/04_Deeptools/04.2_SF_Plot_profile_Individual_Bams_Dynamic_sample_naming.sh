#!/usr/bin/env bash
#SBATCH --partition=acpu
#SBATCH --job-name=SF_Targets_Individual_Bams_dynamic_naming
#SBATCH --output=logs/%x.%j.log
#SBATCH --error=logs/%x.%j.err
#SBATCH --time=1:00:00
#SBATCH --qos=cpu-normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=shawn.yates@colostate.edu

################################################################################
# STEP 4.2: Profile plots of ALL replicates for the SF group, one plot per
#           target and day
#
# RUN THIS AFTER Step 4.1.2 has made matrix_combined_gene_only_bed_file.gz.
#
# INPUT:   matrix_combined_gene_only_bed_file.gz (from Step 4.1.2, in 04_Deeptools)
#          BigWigs in 00_BigWig_Files_Individual_Bams (used only to look up which
#            samples exist; names must match the matrix sample labels)
# OUTPUT:  6 plots, one per TARGET (AC, ME, SR) x DAY (D1, D3):
#            04_Deeptools/Figures/<TARGET>_<DAY>_SF_profile.png
#          12 subset matrices in 04_Deeptools (2 per plot):
#            matrix_<TARGET>_<DAY>_ALL.gz   (all groups for that target/day)
#            matrix_<TARGET>_<DAY>_SF.gz    (SF samples only; used for the plot)
# ENV:     deeptools_kernel_v2 (deepTools computeMatrixOperations, plotProfile)
# RESOURCES: 2 CPUs, 16 GB, 1 h
#
# WHAT EACH PLOT SHOWS
#   For one target and day, every SF replicate is drawn as its own colored line
#   around the TSS (-2 kb to +2 kb). TARGET: AC = H3K27ac, ME = H3K9me3,
#   SREBP = SR. The y-axis is fixed (-0.1 to 0.9) so plots can be compared.
#
# ONE OF FOUR SIBLING SCRIPTS
#   04.2_BF_..., 04.2_MP_..., 04.2_SF_... and 04.2_ZH_Plot_profile_Individual_Bams_
#   Dynamic_sample_naming.sh are the same script for different groups. To make
#   another, copy this one and change SF to the new group in: the job name, the
#   "SF-*" filter, the SF_SAMPLES/MATRIX_SF names, the output file name, and the
#   plot title. The palette (COLOR_PALETTE) is the only per-group setting.
#
# DIRECTORIES
#   Run from 04_Deeptools. Job logs go to logs/ in the folder
#   you submit from. Everything else uses full paths.
#   DEEPTOOLS_DIR = <path>/04_Deeptools
#   BW_DIR        = DEEPTOOLS_DIR/00_BigWig_Files_Individual_Bams
#   MATRIX        = DEEPTOOLS_DIR/matrix_combined_gene_only_bed_file.gz
#   OUTDIR        = DEEPTOOLS_DIR/Figures (created automatically)
#
# BEFORE SUBMITTING (run from 04_Deeptools)
#   1. mkdir -p logs
#        (SLURM opens the log files before the script starts, so these folders
#         must exist ahead of time or the job fails with no log.)
#   2. Confirm Step 4.1.2 finished:
#        ls -lh <DEEPTOOLS_DIR>/matrix_combined_gene_only_bed_file.gz
#   3. sbatch 04.2_SF_Plot_profile_Individual_Bams_Dynamic_sample_naming.sh
#
# NOT AN ARRAY JOB
#   There is no array size to change. One job loops over every target/day. The
#   sample lists are built from the bigWig files on disk, so new SF replicates
#   are picked up automatically.
#
# HOW SAMPLES ARE CHOSEN
#   Sample names look like <GROUP>-<TARGET>-<DAY>-R<n> (e.g. SF-AC-D1-R1). For
#   each target/day, every bigWig named *-<TARGET>-<DAY>-*_inputsubtracted.bw is
#   found, then those starting with "SF-" are kept. A target/day with no SF
#   samples is skipped with a message and the job still finishes.
#
# LIMIT: 8 REPLICATES PER PLOT
#   COLOR_PALETTE has 8 colors, and each SF sample needs one. If a target/day
#   has more than 8 SF samples, plotProfile gets fewer colors than samples and
#   will likely fail. Add colors to COLOR_PALETTE if that happens.
#
# THINGS YOU MAY WANT TO EDIT
#   COLOR_PALETTE   Line colors, used in order, one per replicate.
#   --yMin/--yMax   Shared y-axis range (-0.1 to 0.9). Change if new data falls
#                   outside it. The representative-replicate profile script
#                   (04.2_All_Marks_By_Day_...) uses -0.1 to 0.4 instead.
#   Targets/days    The "for TARGET" and "for DAY" loops.
#
# CHECKING THE RESULTS
#   ls <OUTDIR>/*_SF_profile.png     # 6 plots
#   grep "SF samples:" logs/*.log # which samples went into each plot
#   grep "skipping" logs/*.log    # plots that were left out
#
# NOTES
#   - The script stops on any error (set -e), for example if a sample name is
#     not found in the combined matrix.
#   - Run the four group scripts one at a time. They all write the same
#     matrix_<TARGET>_<DAY>_ALL.gz files, so running them at once can make one
#     overwrite another mid-run.
#   - Paths to check before running: SCRATCH, DEEPTOOLS_DIR, and the email above.
################################################################################

set -e
shopt -s nullglob

# ----------------------------
# Environment setup
# ----------------------------
SCRATCH=/scratch/alpine/.colostate.edu/c832500103
PROJ=/projects/c832500103@colostate.edu
source ${PROJ}/miniforge3/etc/profile.d/conda.sh || { echo "ERROR: conda.sh not found at ${PROJ}/miniforge3" >&2; exit 1; }
conda activate ${PROJ}/conda_envs/deeptools_kernel_v2 || { echo "ERROR: conda activate deeptools_kernel_v2 failed" >&2; exit 1; }

# ----------------------------
# Input/output paths
# ----------------------------
DEEPTOOLS_DIR="${SCRATCH}/Cxt_Cut_Run_Pipeline/Round1_Round2_With_Duplicates/04_Deeptools"
BW_DIR="${DEEPTOOLS_DIR}/00_BigWig_Files_Individual_Bams"
#MATRIX="${DEEPTOOLS_DIR}/bigwiglist_Individual_Bams_gene_only_bed_file.gz"
MATRIX="${DEEPTOOLS_DIR}/matrix_combined_gene_only_bed_file.gz"
OUTDIR="${DEEPTOOLS_DIR}/Figures"
mkdir -p "$OUTDIR"

# ----------------------------
# Plot settings
# ----------------------------
# One color per SF replicate, used in order (max 8 replicates per plot)
COLOR_PALETTE=(forestgreen seagreen mediumseagreen darkgreen limegreen olivedrab yellowgreen springgreen)

# ============================================================
# Loop through targets and days, building sample lists live
# from whatever bigwigs actually exist on disk
# ============================================================
for TARGET in AC ME SR; do
    for DAY in D1 D3; do
        echo "============================================================"
        echo "TARGET: $TARGET   DAY: $DAY"
        echo "============================================================"

        # All sites, this target + day
        mapfile -t ALL_SAMPLES < <(
            ls "${BW_DIR}"/*-${TARGET}-${DAY}-*_inputsubtracted.bw 2>/dev/null \
                | xargs -n1 basename \
                | sed 's/_inputsubtracted\.bw$//' \
                | sort
        )
        if [[ ${#ALL_SAMPLES[@]} -eq 0 ]]; then
            echo "  No samples found for ${TARGET} ${DAY} — skipping"
            continue
        fi
        echo "  Found ${#ALL_SAMPLES[@]} samples: ${ALL_SAMPLES[*]}"
        # SF-only subset of the above
        SF_SAMPLES=()
        for s in "${ALL_SAMPLES[@]}"; do
            [[ "$s" == SF-* ]] && SF_SAMPLES+=("$s")
        done
        if [[ ${#SF_SAMPLES[@]} -eq 0 ]]; then
            echo "  No SF samples for ${TARGET} ${DAY} — skipping SF plot"
            continue
        fi
        echo "  SF samples: ${SF_SAMPLES[*]}"
        # Step 1 — subset all-samples matrix down to this target+day
        MATRIX_TARGET="${DEEPTOOLS_DIR}/matrix_${TARGET}_${DAY}_ALL.gz"
        computeMatrixOperations subset \
            -m "$MATRIX" \
            --samples "${ALL_SAMPLES[@]}" \
            -o "$MATRIX_TARGET"
        # Step 2 — subset down further to SF only
        MATRIX_SF="${DEEPTOOLS_DIR}/matrix_${TARGET}_${DAY}_SF.gz"
        computeMatrixOperations subset \
            -m "$MATRIX_TARGET" \
            --samples "${SF_SAMPLES[@]}" \
            -o "$MATRIX_SF"
        # Enough colors for however many SF reps exist this round
        n=${#SF_SAMPLES[@]}
        PLOT_COLORS=("${COLOR_PALETTE[@]:0:$n}")

        # One line per replicate. plotProfile averages with the mean across regions (default), so one extreme region can move a line; gene5911 was removed from the TSS list for this reason. The y-axis is fixed, so values beyond it are cut off.
        plotProfile \
            -m "$MATRIX_SF" \
            -out "${OUTDIR}/${TARGET}_${DAY}_SF_profile.png" \
            --perGroup \
            --colors "${PLOT_COLORS[@]}" \
            --samplesLabel "${SF_SAMPLES[@]}" \
            --regionsLabel "" \
            -T "${TARGET} ${DAY} — SF Only" \
            -y "Input-subtracted signal (BPM)" \
            --yMin -0.1 \
            --yMax 0.9 \
            --plotHeight 8 \
            --plotWidth 12 \
            --dpi 300
        echo "  ✔ Created: ${OUTDIR}/${TARGET}_${DAY}_SF_profile.png"
    done
done
echo "All SF-only target/day plots complete."
