################################################################################
# FIGURES (2026-11-25): one PDF with the DiffBind summaries (FDR 0.1, then 0.3)
#   as pages 1-2, then one edgeR PCA page per contrast.
#
# Usage:   Rscript 05_PCA_all24_shortlabels_2026-11-25.R
# OUTPUT:  <DB>/figures_24contrasts_shortlabels_2026-11-25/DiffBind_summary_FDR0.1_0.3_plus_PCA_24contrasts_shortlabels_2026-11-25.pdf
#          Dot labels are the replicate number (DBA_REPLICATE); the other 24-contrast script labels by sample ID.
#   Stops before creating anything if a summary PNG is missing.
#
# Reads the saved *_analysis.RDS files only (no DiffBind rerun) and redraws the
#   contrast PCA with method = DBA_EDGER (the page missing from every
#   _plots.pdf, see the KNOWN ISSUE in 05.0_DiffBind_Contrasts.R).
# PCA uses th = 1 = every consensus site, so it does NOT depend on the FDR
#   cutoff ([FIXED]: using only significant sites would be circular).
# Every *_analysis.RDS in DB is included (24 contrasts, ZH vs MP added 2026-11-25).
#   Order: D1 then D3; within a day AC, ME, SR; then by name.
# A PCA that fails gets a page with the error instead of stopping the run.
# ENV:     diffbind_env (DiffBind, png). Run on a compute node.
#
# USER SETTINGS (lines tagged [EDIT]; list them: grep -n "\[EDIT\]" <this file>)
#   DB          DiffBind folder (05.0 OUT_BASE)
#   OUT         NEW output folder (the script stops if it exists)
#   PDF name    output file name
#   summary PNG folder: read from DB/summary_24contrasts_2026-11-25/ (05.1 output).
#               Change the folder name in the PNG lines if 05.1 wrote elsewhere.
#   FDR list    c("0.1", "0.3") in two places: which summary PNGs to include
################################################################################
suppressPackageStartupMessages(library(DiffBind))
DB  <- "/scratch/alpine/c832500103@colostate.edu/Cxt_Cut_Run_Pipeline/Round1_Round2_With_Duplicates/05_DiffBind_2026-11-24"   # [EDIT]
OUT <- file.path(DB, "figures_24contrasts_shortlabels_2026-11-25")   # [EDIT] new folder
if (dir.exists(OUT)) stop("Output folder exists, not overwriting: ", OUT)
for (fdr in c("0.1", "0.3")) if (!file.exists(file.path(DB, "summary_24contrasts_2026-11-25", paste0("DiffBind_summary_FDR", fdr, ".png")))) stop("Missing summary PNG for FDR ", fdr)   # [EDIT] FDR list; summary PNG folder
dir.create(OUT)
f <- Sys.glob(file.path(DB, c("d1", "d3"), "*_analysis.RDS"))
nm <- sub("-OUT_analysis\\.RDS$", "", basename(f))
f <- f[order(sub(".*_(d[13])_.*", "\\1", nm), sub("^[A-Z]+_([A-Z]+)_.*", "\\1", nm), nm)]
pdf(file.path(OUT, "DiffBind_summary_FDR0.1_0.3_plus_PCA_24contrasts_shortlabels_2026-11-25.pdf"), width = 7, height = 7)   # [EDIT] PDF name
for (fdr in c("0.1", "0.3")) {   # [EDIT] FDR list
  grid::grid.newpage(); grid::grid.raster(png::readPNG(file.path(DB, "summary_24contrasts_2026-11-25", paste0("DiffBind_summary_FDR", fdr, ".png"))))   # [EDIT] summary PNG folder
  grid::grid.text(paste0("DiffBind summary, FDR <= ", fdr), y = grid::unit(0.985, "npc"), gp = grid::gpar(fontsize = 11, fontface = "bold"))
}
for (x in f) {
  lab <- sub("-OUT_analysis\\.RDS$", "", basename(x))
  ok <- try(dba.plotPCA(readRDS(x), contrast = 1, method = DBA_EDGER, th = 1,   # [FIXED] edgeR, th = 1 (all sites)
                        attributes = DBA_CONDITION, label = DBA_REPLICATE), silent = TRUE)
  if (inherits(ok, "try-error")) { plot.new(); text(0.5, 0.5, paste(lab, "\nPCA failed:", ok)) }
  grid::grid.text(paste(lab, "(edgeR, all sites; label = replicate)"), y = grid::unit(0.985, "npc"), gp = grid::gpar(fontsize = 11, fontface = "bold"))
}
dev.off()
