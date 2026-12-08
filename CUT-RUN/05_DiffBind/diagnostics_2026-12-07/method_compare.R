suppressPackageStartupMessages(library(DiffBind))
base <- "/scratch/alpine/c832500103@colostate.edu/Cxt_Cut_Run_Pipeline/Round1_Round2_With_Duplicates/05_DiffBind_2026-11-24"
fs <- sort(list.files(base, pattern = "_analysis\\.RDS$", recursive = TRUE, full.names = TRUE))
cat("DiffBind", as.character(packageVersion("DiffBind")), "| edgeR", as.character(packageVersion("edgeR")), "| DESeq2", as.character(packageVersion("DESeq2")), "|", length(fs), "files\n")

rep1 <- function(y, m, k) as.data.frame(dba.report(y, method = m, contrast = k, th = 1))
pdf("results/pvalue_hist.pdf", width = 8, height = 6)

one <- function(f) {
  nm <- sub("_analysis\\.RDS$", "", basename(f))
  x  <- readRDS(f)
  g1 <- unname(which(x$contrasts[[1]]$group1)); g2 <- unname(which(x$contrasts[[1]]$group2))
  y  <- dba.contrast(x, group1 = g1, group2 = g2, name1 = "g1", name2 = "g2", minMembers = 2, design = FALSE)
  sh <- dba.show(y, bContrasts = TRUE); k <- nrow(sh)
  stopifnot(k == 2, sh$Group[k] == "g1")
  y  <- dba.analyze(y, method = DBA_ALL_METHODS, bBlacklist = FALSE, bGreylist = FALSE)
  v  <- list(edgeR_design = rep1(y, DBA_EDGER, 1), edgeR_group = rep1(y, DBA_EDGER, k),
             DESeq2_design = rep1(y, DBA_DESEQ2, 1), DESeq2_group = rep1(y, DBA_DESEQ2, k))
  par(mfrow = c(2, 2))
  for (n in names(v)) hist(v[[n]]$p.value, breaks = 20, main = paste(nm, n), xlab = "p-value", cex.main = 0.8)
  out <- data.frame(contrast = nm, sites = nrow(v[[1]]))
  for (n in names(v)) {
    out[[paste0("hits_", n)]] <- sum(v[[n]]$FDR <= 0.1)
    out[[paste0("medp_", n)]] <- round(median(v[[n]]$p.value), 3)
    out[[paste0("p05_", n)]]  <- round(mean(v[[n]]$p.value < 0.05), 3)
  }
  out
}

res <- do.call(rbind, lapply(fs, function(f) tryCatch(one(f), error = function(e) { message(basename(f), ": ", conditionMessage(e)); NULL })))
dev.off()
print(res[, c("contrast", "sites", grep("^hits_", names(res), value = TRUE))])
write.csv(res, "results/method_compare.csv", row.names = FALSE)
