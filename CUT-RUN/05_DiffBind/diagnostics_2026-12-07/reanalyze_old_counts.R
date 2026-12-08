suppressPackageStartupMessages({library(DiffBind); library(edgeR)})
d   <- "/scratch/alpine/c832500103@colostate.edu/Cxt_Cut_Run_Pipeline/Round1_Round2_With_Duplicates/Old_DiffBind_Reanalysis_2026-12-07"
old <- c(ZH_H3K27AC_d1_vs_BF = 3528, ZH_SR_d3_vs_BF = 5713)  # first-round FDR<=0.1 hits (NAS -OUT.csv)
for (nm in names(old)) {
  db <- readRDS(file.path(d, "old_PeakCounts", paste0(nm, "-OUTPeakCounts.RDS")))
  cat("\n==", nm, " sites:", nrow(db$binding), "\n")
  print(dba.show(db)[, c("ID", "Condition", "Reads")])
  db <- dba.normalize(db)
  try(str(dba.normalize(db, bRetrieve = TRUE), max.level = 1))
  db <- dba.contrast(db, design = "~Condition", contrast = c("Condition", "1", "2"))
  db <- dba.analyze(db, method = DBA_ALL_METHODS, bBlacklist = FALSE, bGreylist = FALSE)
  for (m in c("edgeR", "DESeq2")) {
    meth <- if (m == "edgeR") DBA_EDGER else DBA_DESEQ2
    res  <- as.data.frame(dba.report(db, method = meth, contrast = 1, th = 1))
    write.csv(res, file.path(d, "results", paste0(nm, "_reanalysis_", m, ".csv")), row.names = FALSE)
    cat(m, ": sites", nrow(res), " FDR<=0.1:", sum(res$FDR <= 0.1), " FDR<=0.3:", sum(res$FDR <= 0.3), " (first round:", old[[nm]], ")\n")
  }
  saveRDS(db, file.path(d, "results", paste0(nm, "_reanalysis.RDS")))
}
