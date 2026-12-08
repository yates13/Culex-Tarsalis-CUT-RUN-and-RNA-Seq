suppressPackageStartupMessages(library(DiffBind))
base <- "/scratch/alpine/c832500103@colostate.edu/Cxt_Cut_Run_Pipeline/Round1_Round2_With_Duplicates/05_DiffBind_2026-11-24"
fs <- sort(list.files(base, pattern = "_analysis\\.RDS$", recursive = TRUE, full.names = TRUE))
cat("DiffBind", as.character(packageVersion("DiffBind")), "| edgeR", as.character(packageVersion("edgeR")), "|", length(fs), "files\n")

one <- function(f) {
  x  <- readRDS(f)
  g1 <- unname(which(x$contrasts[[1]]$group1)); g2 <- unname(which(x$contrasts[[1]]$group2))
  r1 <- as.data.frame(dba.report(x, method = DBA_EDGER, contrast = 1, th = 1))
  y  <- dba.contrast(x, group1 = g1, group2 = g2, name1 = "g1", name2 = "g2", minMembers = 2, design = FALSE)
  sh <- dba.show(y, bContrasts = TRUE); k <- nrow(sh)
  stopifnot(sh$Group[k] == "g1")
  y  <- dba.analyze(y, method = DBA_EDGER, bBlacklist = FALSE, bGreylist = FALSE)
  r2 <- as.data.frame(dba.report(y, method = DBA_EDGER, contrast = k, th = 1))
  data.frame(contrast = sub("_analysis\\.RDS$", "", basename(f)), sites = nrow(r2),
             hits_design = sum(r1$FDR <= 0.1), hits_group = sum(r2$FDR <= 0.1), n_contrasts = k)
}

res <- do.call(rbind, lapply(fs, function(f) tryCatch(one(f), error = function(e) { message(basename(f), ": ", conditionMessage(e)); NULL })))
print(res)
write.csv(res, "results/rerun_group_vs_design.csv", row.names = FALSE)
