################################################################################
# STEP 6.4 (ALPINE): enrichment/depletion counts per contrast from the Step 6.2 named tables
#
# USAGE:   in diffbind_env, on a compute node (acompile):  Rscript 06.4_Direction_Summary_Alpine.R
# INPUT:   06.2_Gene_Names_2026-12-08_group/*_DistanceDF.named.csv   (Step 6.2; read only)
#          06.2_Gene_Names_2026-12-08_group/named_summary.csv        (checked against, never changed)
#          05_DiffBind_2026-12-08_group/summary_FDR0.1/DiffBind_summary_FDR0.1.tsv   (Step 5.1; all sig sites)
# OUTPUT:  06.4_Direction_Summary_2026-12-08_group/  (NEW folder; stops if it exists, nothing overwritten)
#            named_summary_direction.csv  one row per contrast: the named_summary.csv columns
#                                         (file, rows, genes, genes_named) plus
#              sig_sites_all              significant sites in the contrast (05.1 "sig", near a gene or not)
#              sites_near_gene            unique significant sites paired with >= 1 gene by Step 6.1
#              near_higher_site1          of those, Fold > 0 = higher in the experimental (first) group ("enriched")
#              near_higher_site2          Fold < 0 = higher in the control (second) group ("depleted")
#              sites_tss2kb               unique sites within 2 kb of a TSS (5 Prime Dist <= 2000) or covering it (Over5Prime)
#              tss_higher_site1, tss_higher_site2   the same split for the TSS sites
#              not_near_gene              sig_sites_all - sites_near_gene (no gene within 2 kb or overlapping)
#            run_settings.txt, sessionInfo.txt
# COUNTS:  unique SITES (Chromosome + Peak Start + Peak End), not rows: a row is a gene-site pair.
#          Same direction rule as 05.1: Fold > 0 = higher in the first group of the file name.
#          "Near a gene" = the Step 6.1 rule (within 2 kb of either gene end, or overlapping the gene).
#          FDR cutoff = the one in the 06.1 file names (FDR_0.1); it must equal the 05.1 tsv's cutoff.
# ENV:     diffbind_env (base R only)
################################################################################
RUN     <- "/scratch/alpine/c832500103@colostate.edu/Cxt_Cut_Run_Pipeline/Round1_Round2_With_Duplicates"   # [EDIT]
IN_DIR  <- file.path(RUN, "06.2_Gene_Names_2026-12-08_group")                                    # [EDIT] Step 6.2 output
TSV     <- file.path(RUN, "05_DiffBind_2026-12-08_group/summary_FDR0.1/DiffBind_summary_FDR0.1.tsv")   # [EDIT] Step 5.1 table
OUT_DIR <- file.path(RUN, "06.4_Direction_Summary_2026-12-08_group")                             # [EDIT] NEW folder
TSS_BP  <- 2000                                                                                  # [EDIT] TSS window (bp)
files <- list.files(IN_DIR, pattern = "_DistanceDF\\.named\\.csv$", full.names = TRUE)
if (length(files) == 0) stop("No *_DistanceDF.named.csv in ", IN_DIR)
if (!file.exists(TSV)) stop("05.1 table not found: ", TSV)
if (dir.exists(OUT_DIR)) stop("Output folder exists; nothing overwritten: ", OUT_DIR)
old <- read.csv(file.path(IN_DIR, "named_summary.csv"), stringsAsFactors = FALSE)
s51 <- read.delim(TSV, stringsAsFactors = FALSE)
need <- c("Chromosome", "Peak Start", "Peak End", "Fold Change", "FDR", "5 Prime Dist", "Over5Prime", "Gene ID", "Gene Function")
rows <- lapply(files, function(f) {
  b <- basename(f)
  p <- regmatches(b, regexec("^([A-Z]+)_([A-Z]+)_(d[0-9])_vs_([A-Z]+)_FDR_([0-9.]+)_.*_DistanceDF\\.named\\.csv$", b))[[1]]
  if (length(p) != 6) stop("Unexpected file name: ", b)
  d <- read.csv(f, stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("NA", ""))
  if (!all(need %in% names(d))) stop(b, ": missing columns ", paste(setdiff(need, names(d)), collapse = ", "))
  if (any(d$FDR > as.numeric(p[6]))) stop(b, ": rows with FDR above the cutoff in the file name")
  key <- paste(d$Chromosome, d[["Peak Start"]], d[["Peak End"]], sep = ":")
  fold <- tapply(d[["Fold Change"]], key, function(x) if (length(unique(x)) == 1) x[1] else NA)
  if (anyNA(fold)) stop(b, ": a site has more than one Fold value")
  tss <- unique(key[d[["5 Prime Dist"]] <= TSS_BP | as.logical(d$Over5Prime)])
  g <- unique(d[["Gene ID"]])
  cname <- paste0(p[2], "_", p[3], "_", p[4], "_vs_", p[5])
  data.frame(file = sub("\\.named\\.csv$", ".csv", b), rows = nrow(d), genes = length(g),
             genes_named = sum(tapply(!is.na(d[["Gene Function"]]), d[["Gene ID"]], any)),
             contrast = cname, site1 = p[2], mark = p[3], day = toupper(p[4]), site2 = p[5], fdr = as.numeric(p[6]),
             sites_near_gene = length(fold), near_higher_site1 = sum(fold > 0), near_higher_site2 = sum(fold < 0),
             sites_tss2kb = length(tss), tss_higher_site1 = sum(fold[tss] > 0), tss_higher_site2 = sum(fold[tss] < 0),
             stringsAsFactors = FALSE)
})
s <- do.call(rbind, rows)
if (any(s$near_higher_site1 + s$near_higher_site2 != s$sites_near_gene)) stop("A significant site has Fold = 0")
chk <- merge(s[, c("file", "rows", "genes", "genes_named")], old, by = "file", suffixes = c("", ".old"), all = TRUE)
if (nrow(chk) != nrow(s) || anyNA(chk) || any(chk$rows != chk$rows.old | chk$genes != chk$genes.old | chk$genes_named != chk$genes_named.old))
  stop("Recomputed rows/genes/genes_named do not match named_summary.csv; check before using")
if (length(unique(s$fdr)) != 1) stop("Tables have different FDR cutoffs")
m <- match(s$contrast, s51$contrast)
if (anyNA(m)) stop("Contrast not in the 05.1 table: ", s$contrast[is.na(m)][1])
s$sig_sites_all <- s51$sig[m]
s$not_near_gene <- s$sig_sites_all - s$sites_near_gene
if (any(s$not_near_gene < 0)) stop("More sites near genes than significant sites; wrong 05.1 table or cutoff?")
s <- s[order(s$day, s$mark, match(paste(s$site1, "vs", s$site2), c("ZH vs BF", "MP vs BF", "BF vs SF", "ZH vs MP"))), ]   # [EDIT] row order
s <- s[, c("file", "rows", "genes", "genes_named", "contrast", "site1", "mark", "day", "site2", "fdr", "sig_sites_all",
           "sites_near_gene", "near_higher_site1", "near_higher_site2", "sites_tss2kb", "tss_higher_site1", "tss_higher_site2", "not_near_gene")]
dir.create(OUT_DIR, recursive = TRUE)
write.csv(s, file.path(OUT_DIR, "named_summary_direction.csv"), row.names = FALSE)
print(s[, c("contrast", "sig_sites_all", "sites_near_gene", "near_higher_site1", "near_higher_site2", "sites_tss2kb", "tss_higher_site1", "tss_higher_site2")], row.names = FALSE)
writeLines(c(paste("input:", IN_DIR), paste("05.1 table:", TSV), paste("05.1 table md5:", unname(tools::md5sum(TSV))),
             paste("TSS window bp:", TSS_BP), paste("tables:", length(files)), paste("FDR:", s$fdr[1])), file.path(OUT_DIR, "run_settings.txt"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
cat("Done:", nrow(s), "contrasts written to", file.path(OUT_DIR, "named_summary_direction.csv"), "\n")
