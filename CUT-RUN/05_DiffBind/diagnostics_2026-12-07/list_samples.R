suppressPackageStartupMessages(library(DiffBind))
base <- "/scratch/alpine/c832500103@colostate.edu/Cxt_Cut_Run_Pipeline/Round1_Round2_With_Duplicates/05_DiffBind_2026-11-24"
fs <- sort(list.files(base, pattern = "_analysis\\.RDS$", recursive = TRUE, full.names = TRUE))
for (f in fs) { x <- readRDS(f); s <- dba.show(x); cat(basename(f), "| n =", nrow(s), "|", paste(names(table(s$Condition)), table(s$Condition), collapse = ", "), "\n") }
