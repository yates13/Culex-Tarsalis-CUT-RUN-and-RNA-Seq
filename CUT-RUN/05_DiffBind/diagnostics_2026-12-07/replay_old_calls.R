suppressPackageStartupMessages(library(DiffBind))
cat("DiffBind", as.character(packageVersion("DiffBind")), "| edgeR", as.character(packageVersion("edgeR")), "| limma", as.character(packageVersion("limma")), "\n")

# stored contrast object from the first round (H3K27ac D1, ZH vs BF)
old <- readRDS("old_PeakCounts/ZH_H3K27AC_d1_vs_BF-OUT.RDS")
cat("\n== stored old object: contrasts\n"); print(try(dba.show(old, bContrasts = TRUE)))
cat("\n== stored old object: normalization\n")
str(try(dba.normalize(old, bRetrieve = TRUE)), max.level = 1)

replay <- function(f, tag, first_round) {
  db   <- readRDS(f)
  cond <- as.character(db$class[DBA_CONDITION, ])
  lv   <- sort(unique(cond)); stopifnot(length(lv) == 2)
  g1 <- which(cond == lv[1]); g2 <- which(cond == lv[2])
  cat("\n==", tag, "| group1:", g1, "| group2:", g2, "\n"); print(dba.show(db))
  nrm <- dba.normalize(db)
  cat("-- current normalization\n"); str(dba.normalize(nrm, bRetrieve = TRUE), max.level = 1)
  cn <- dba.contrast(nrm, group1 = g1, group2 = g2, name1 = "g1", name2 = "g2", minMembers = 2)
  an <- dba.analyze(cn, method = DBA_EDGER, bBlacklist = FALSE, bGreylist = FALSE)
  r  <- as.data.frame(dba.report(an, method = DBA_EDGER, contrast = 1, th = 1))
  cat(tag, "sites:", nrow(r), "| FDR<=0.1:", sum(r$FDR <= 0.1), "| first round:", first_round, "\n")
  write.csv(r, paste0("results/replay_", tag, ".csv"), row.names = FALSE)
}

replay("old_PeakCounts/ZH_H3K27AC_d1_vs_BF-OUTPeakCounts.RDS", "ZH_H3K27AC_d1", 3528)
replay("old_PeakCounts/ZH_SR_d3_vs_BF-OUTPeakCounts.RDS", "ZH_SR_d3", 5713)
