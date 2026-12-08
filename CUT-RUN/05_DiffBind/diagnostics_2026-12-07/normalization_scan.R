suppressPackageStartupMessages({library(DiffBind); library(edgeR)})
d   <- "/scratch/alpine/c832500103@colostate.edu/Cxt_Cut_Run_Pipeline/Round1_Round2_With_Duplicates/Old_DiffBind_Reanalysis_2026-12-07"
old <- c(ZH_H3K27AC_d1_vs_BF = 3528, ZH_SR_d3_vs_BF = 5713)
norms <- c(LIB = DBA_NORM_LIB, RLE = DBA_NORM_RLE, TMM = DBA_NORM_TMM, NATIVE = DBA_NORM_NATIVE)
libs  <- c(FULL = DBA_LIBSIZE_FULL, PEAKREADS = DBA_LIBSIZE_PEAKREADS)
out <- list()
for (nm in names(old)) {
  db0 <- readRDS(file.path(d, "old_PeakCounts", paste0(nm, "-OUTPeakCounts.RDS")))
  for (n in names(norms)) for (l in names(libs)) {
    db <- tryCatch({
      x <- dba.normalize(db0, method = DBA_ALL_METHODS, normalize = norms[[n]], library = libs[[l]])
      x <- dba.contrast(x, design = "~Condition", contrast = c("Condition", "1", "2"))
      dba.analyze(x, method = DBA_ALL_METHODS, bBlacklist = FALSE, bGreylist = FALSE)
    }, error = function(e) { message("FAILED ", nm, " ", n, " ", l, ": ", conditionMessage(e)); NULL })
    if (is.null(db)) next
    for (m in c("edgeR", "DESeq2")) {
      meth <- if (m == "edgeR") DBA_EDGER else DBA_DESEQ2
      res  <- as.data.frame(dba.report(db, method = meth, contrast = 1, th = 1))
      out[[length(out) + 1]] <- data.frame(contrast = nm, normalize = n, library = l, method = m,
        sites = nrow(res), hits_0.1 = sum(res$FDR <= 0.1), hits_0.3 = sum(res$FDR <= 0.3), first_round = old[[nm]])
    }
  }
}
tab <- do.call(rbind, out)
write.csv(tab, file.path(d, "results", "normalization_scan.csv"), row.names = FALSE)
print(tab, row.names = FALSE)
