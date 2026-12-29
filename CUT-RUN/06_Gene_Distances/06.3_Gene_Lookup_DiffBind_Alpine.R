################################################################################
# STEP 6.3 (ALPINE, optional): look up named genes in every DiffBind contrast
#
# For genes picked by name (regex on the gene table's names) or by ID, report
# every DiffBind site that was TESTED near each gene (not only the significant
# ones), so you can see whether a gene was testable in a contrast at all, and
# if so its FDR, fold and direction.
#
# "Near" uses the Step 6.1 rule: the site overlaps the gene or lies within
# WINDOW bp of either gene end (strand-blind). Distances to the TSS are
# strand-aware (negative = upstream of the TSS).
#
# USAGE (compute node, diffbind_env; base R only):
#   Rscript 06.3_Gene_Lookup_DiffBind_Alpine.R "<name regex | geneIDs>" [marks] [window]
#   Rscript 06.3_Gene_Lookup_DiffBind_Alpine.R "fatty.acid synthase"            # SREBP (default), 2 kb
#   Rscript 06.3_Gene_Lookup_DiffBind_Alpine.R "fatty.acid synthase" SR,AC 2000
#   Rscript 06.3_Gene_Lookup_DiffBind_Alpine.R gene1234,gene5678 all
#   marks: comma list of AC, ME, SR, or "all" (default SR)
#
# INPUT:   05_DiffBind_2026-12-08_group/d{1,3}/*-OUT.csv (all tested sites, th = 1)
#          Known_Genes gene table (same file as 06.2)
# OUTPUT:  <RUN>/06.3_Gene_Lookup/<label>_<marks>_<date>/  (stops if it exists)
#          matched_genes.csv          genes the query matched (check this first)
#          sites_near_genes.csv       one row per tested site x gene x contrast
#          summary_gene_by_contrast.csv  one row per gene x contrast, incl. n_tested = 0
#
# NOTES:   Fold is log2(group1 / group2) as DiffBind reports it; group1 is the first
#          group in the contrast name (BF in BF_SR_d3_vs_SF), so Fold > 0 = higher in group1.
#          Gene names are putative (homology); a regex can match unintended names, and miss variants ("." matches the hyphen in "Fatty-acid synthase"),
#          so read matched_genes.csv before using the tables.
#          This is a lookup, not an enrichment test.
################################################################################

RUN      <- "/scratch/alpine/c832500103@colostate.edu/Cxt_Cut_Run_Pipeline/Round1_Round2_With_Duplicates"   # [EDIT]
DB_DIR   <- file.path(RUN, "05_DiffBind_2026-12-08_group")                                                  # [EDIT] final DiffBind run
GENE_TAB <- "/projects/c832500103@colostate.edu/culex_backup/Known_Genes_Original_14720_results/gene_table.v3_confidence_with_Accession.csv"   # [EDIT] same as 06.2
OUT_BASE <- file.path(RUN, "06.3_Gene_Lookup")                                                              # [EDIT]

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop('Usage: Rscript 06.3_Gene_Lookup_DiffBind_Alpine.R "<name regex | geneIDs>" [marks] [window]')
query  <- args[1]
marks  <- if (length(args) >= 2) toupper(args[2]) else "SR"
marks  <- if (marks == "ALL") c("AC", "ME", "SR") else strsplit(marks, ",")[[1]]
WINDOW <- if (length(args) >= 3) as.numeric(args[3]) else 2000
if (!all(marks %in% c("AC", "ME", "SR"))) stop("marks must be AC, ME, SR or all")
if (is.na(WINDOW) || WINDOW < 0) stop("window must be a number >= 0")

# ---- genes -------------------------------------------------------------------
gt <- read.csv(GENE_TAB, stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("NA", ""))
need <- c("gene_id", "contig", "start", "end", "strand", "name", "confidence")
if (!all(need %in% names(gt))) stop("Gene table is missing columns: ", paste(setdiff(need, names(gt)), collapse = ", "))

byID <- grepl("^gene[0-9]+(,gene[0-9]+)*$", query)
if (byID) {
  ids <- strsplit(query, ",")[[1]]
  miss <- setdiff(ids, gt$gene_id)
  if (length(miss)) cat("Not in the gene table:", miss, "\n")
  genes <- gt[gt$gene_id %in% ids, ]
} else {
  genes <- gt[!is.na(gt$name) & grepl(query, gt$name, ignore.case = TRUE), ]
}
if (nrow(genes) == 0) stop("No genes matched: ", query)
genes$TSS <- ifelse(genes$strand == "-", genes$end, genes$start)
cat("Matched", nrow(genes), "genes:\n")
print(genes[, c("gene_id", "name", "confidence", "contig", "start", "end", "strand")], row.names = FALSE)

# ---- contrasts ---------------------------------------------------------------
files <- list.files(file.path(DB_DIR, c("d1", "d3")), pattern = "-OUT\\.csv$", full.names = TRUE)
pat   <- "^([A-Z]+)_(AC|ME|SR)_(d[13])_vs_([A-Z]+)-OUT\\.csv$"
files <- files[grepl(pat, basename(files))]
files <- files[sub(pat, "\\2", basename(files)) %in% marks]
if (length(files) == 0) stop("No -OUT.csv files for marks ", paste(marks, collapse = ","), " in ", DB_DIR)

sites <- list(); summ <- list()
for (f in files) {
  b  <- basename(f)
  g1 <- sub(pat, "\\1", b); mk <- sub(pat, "\\2", b); dy <- sub(pat, "\\3", b); g2 <- sub(pat, "\\4", b)
  ct <- sub("-OUT\\.csv$", "", b)
  r  <- read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
  c1 <- paste0("Conc_", g1); c2 <- paste0("Conc_", g2)
  if (!all(c("chr", "start", "end", "Fold", "FDR", c1, c2) %in% names(r))) stop(b, ": unexpected columns")
  for (i in seq_len(nrow(genes))) {
    g  <- genes[i, ]
    hit <- r$chr == g$contig & r$end >= (g$start - WINDOW) & r$start <= (g$end + WINDOW)
    h  <- r[hit, , drop = FALSE]
    if (nrow(h)) {
      mid  <- (h$start + h$end) / 2
      dTSS <- if (g$strand == "-") g$TSS - mid else mid - g$TSS
      where <- ifelse(abs(dTSS) <= 2000, "TSS +-2kb",
               ifelse(mid >= g$start & mid <= g$end, "gene body",
               ifelse(dTSS < 0, "upstream", "downstream of gene end")))
      sites[[length(sites) + 1]] <- data.frame(
        contrast = ct, mark = mk, day = dy, group1 = g1, group2 = g2,
        gene_id = g$gene_id, gene_name = g$name, confidence = g$confidence,
        chr = h$chr, site_start = h$start, site_end = h$end,
        conc_group1 = h[[c1]], conc_group2 = h[[c2]], Fold_log2 = h$Fold, p.value = h[["p.value"]], FDR = h$FDR,
        higher_in = ifelse(h$Fold > 0, g1, ifelse(h$Fold < 0, g2, "equal")),
        sig_FDR0.1 = h$FDR <= 0.1, sig_FDR0.3 = h$FDR <= 0.3,
        dist_site_mid_to_TSS = round(dTSS), location = where, stringsAsFactors = FALSE)
    }
    best <- if (nrow(h)) h[which.min(h$FDR), ] else NULL
    summ[[length(summ) + 1]] <- data.frame(
      contrast = ct, mark = mk, day = dy, gene_id = g$gene_id, gene_name = g$name,
      n_sites_tested = nrow(h), n_FDR0.1 = sum(h$FDR <= 0.1), n_FDR0.3 = sum(h$FDR <= 0.3),
      n_FDR0.1_higher_group1 = sum(h$FDR <= 0.1 & h$Fold > 0), n_FDR0.1_higher_group2 = sum(h$FDR <= 0.1 & h$Fold < 0),
      best_FDR = if (is.null(best)) NA else best$FDR, best_Fold_log2 = if (is.null(best)) NA else best$Fold,
      best_higher_in = if (is.null(best)) NA else ifelse(best$Fold > 0, g1, g2), stringsAsFactors = FALSE)
  }
}
sites <- if (length(sites)) do.call(rbind, sites) else data.frame()
summ  <- do.call(rbind, summ)

# ---- write -------------------------------------------------------------------
label  <- if (byID) "geneIDs" else gsub("[^A-Za-z0-9]+", "_", query)
outDir <- file.path(OUT_BASE, paste0(label, "_", paste(marks, collapse = ""), "_", format(Sys.Date(), "%Y-%m-%d")))
if (dir.exists(outDir)) stop("Output folder exists, not overwriting: ", outDir)
dir.create(outDir, recursive = TRUE)
write.csv(genes[, c("gene_id", "name", "confidence", "contig", "start", "end", "strand", "TSS")], file.path(outDir, "matched_genes.csv"), row.names = FALSE)
write.csv(sites, file.path(outDir, "sites_near_genes.csv"), row.names = FALSE)
write.csv(summ,  file.path(outDir, "summary_gene_by_contrast.csv"), row.names = FALSE)
writeLines(c(paste("query:", query), paste("marks:", paste(marks, collapse = ",")), paste("window_bp:", WINDOW),
             paste("DiffBind:", DB_DIR), paste("gene table:", GENE_TAB), paste("contrasts:", length(files)),
             capture.output(sessionInfo())), file.path(outDir, "run_settings.txt"))

cat("\nTested sites near the matched genes, by contrast (rows = gene x contrast with >= 1 site):\n")
s <- summ[summ$n_sites_tested > 0, c("contrast", "gene_id", "gene_name", "n_sites_tested", "n_FDR0.1", "n_FDR0.3", "best_FDR", "best_Fold_log2", "best_higher_in")]
print(s[order(s$contrast, s$best_FDR), ], row.names = FALSE)
cat("\nGene x contrast pairs with no tested site:", sum(summ$n_sites_tested == 0), "of", nrow(summ), "\n")
cat("Wrote:", outDir, "\n")
