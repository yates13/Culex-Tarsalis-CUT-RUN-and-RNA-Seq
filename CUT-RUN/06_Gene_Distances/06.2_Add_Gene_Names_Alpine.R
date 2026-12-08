################################################################################
# STEP 6.2 (ALPINE): add v4 gene names to the Step 6.1 gene-distance tables
#
# USAGE:   sbatch 06.2_Add_Gene_Names.sh   or, in diffbind_env:  Rscript 06.2_Add_Gene_Names_Alpine.R
# INPUT:   06_Gene_Distances_2026-12-08_group/*_DistanceDF.csv  (Step 6.1 output; read only, never changed)
#          gene_table.v3_confidence_with_Accession.csv    (Known_Genes_Original_14720 v4, /projects backup)
# OUTPUT:  06.2_Gene_Names_2026-12-08_group/  (NEW folder; stops if it exists, nothing overwritten)
#            <input name>.named.csv   same rows and columns as the input, plus 5 columns after "Gene Name":
#                                     Gene Function, Annotation Confidence, Annotation Source,
#                                     Annotation Species, Annotation Accession
#            named_summary.csv        per table: rows, unique genes, unique genes with a name
#            run_settings.txt, sessionInfo.txt
# JOIN:    "Gene ID" = gene_id. Stops if a Gene ID is missing from the gene table or if its
#          contig/start/end/strand differ (all 14,713 MAKER genes matched exactly, checked 2026-12-04).
# NOTES:   names are putative, by homology (SwissProt BLASTX or insect DIAMOND); 1,956 genes have none (NA);
#          the 471 low-confidence genes read "uncharacterized protein". Species is NA for SwissProt labels.
#          "Gene Name" (MAKER Name) and "Gene Description" (empty: the 06.0 GTF has no notes) are kept as is.
#          Only the CSVs are named; the .RDS copies are not.
# ENV:     diffbind_env (base R only)
################################################################################
RUN      <- "/scratch/alpine/c832500103@colostate.edu/Cxt_Cut_Run_Pipeline/Round1_Round2_With_Duplicates"   # [EDIT]
IN_DIR   <- file.path(RUN, "06_Gene_Distances_2026-12-08_group")                                                   # [EDIT] Step 6.1 output
OUT_DIR  <- file.path(RUN, "06.2_Gene_Names_2026-12-08_group")                                                     # [EDIT] NEW folder
GENE_TAB <- "/projects/c832500103@colostate.edu/culex_backup/Known_Genes_Original_14720_results/gene_table.v3_confidence_with_Accession.csv"   # [EDIT]
# ---- gene table (read.csv: names can contain commas, so never split on ",") ----
gt <- read.csv(GENE_TAB, stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("NA", ""))
need <- c("gene_id", "contig", "start", "end", "strand", "source", "name", "confidence", "species", "accession")
if (!all(need %in% names(gt))) stop("Gene table is missing columns: ", paste(setdiff(need, names(gt)), collapse = ", "))
if (anyDuplicated(gt$gene_id)) stop("Duplicate gene_id in the gene table")
cat("Gene table:", nrow(gt), "genes;", sum(!is.na(gt$name)), "with a name\n")
# ---- tables to name ----------------------------------------------------------
files <- list.files(IN_DIR, pattern = "_DistanceDF\\.csv$", full.names = TRUE)
if (length(files) == 0) stop("No *_DistanceDF.csv in ", IN_DIR)
if (dir.exists(OUT_DIR)) stop("Output folder exists; nothing overwritten: ", OUT_DIR)
dir.create(OUT_DIR, recursive = TRUE)
newCols <- c("Gene Function", "Annotation Confidence", "Annotation Source", "Annotation Species", "Annotation Accession")
summ <- data.frame()
for (f in files) {
  d <- read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
  m <- match(d[["Gene ID"]], gt$gene_id)
  if (anyNA(m)) stop(basename(f), ": ", sum(is.na(m)), " Gene IDs not in the gene table, e.g. ", d[["Gene ID"]][is.na(m)][1])
  bad <- d[["Chromosome"]] != gt$contig[m] | d[["Gene Start"]] != gt$start[m] | d[["Gene End"]] != gt$end[m] | d[["Gene Orientation"]] != gt$strand[m]
  bad[is.na(bad)] <- TRUE
  if (any(bad)) stop(basename(f), ": ", sum(bad), " rows whose gene coordinates differ from the gene table, e.g. ", d[["Gene ID"]][bad][1])
  add <- data.frame(gt$name[m], gt$confidence[m], gt$source[m], gt$species[m], gt$accession[m], stringsAsFactors = FALSE)
  names(add) <- newCols
  k <- match("Gene Name", names(d))
  out <- cbind(d[, 1:k, drop = FALSE], add, d[, (k + 1):ncol(d), drop = FALSE])
  if (nrow(out) != nrow(d) || ncol(out) != ncol(d) + length(newCols)) stop(basename(f), ": row/column count changed")
  write.csv(out, file.path(OUT_DIR, sub("\\.csv$", ".named.csv", basename(f))), row.names = FALSE)
  g <- unique(d[["Gene ID"]])
  summ <- rbind(summ, data.frame(file = basename(f), rows = nrow(d), genes = length(g), genes_named = sum(!is.na(gt$name[match(g, gt$gene_id)])), stringsAsFactors = FALSE))
}
write.csv(summ, file.path(OUT_DIR, "named_summary.csv"), row.names = FALSE)
print(summ, row.names = FALSE)
writeLines(c(paste("input:", IN_DIR), paste("gene table:", GENE_TAB), paste("gene table md5:", unname(tools::md5sum(GENE_TAB))), paste("tables:", length(files))), file.path(OUT_DIR, "run_settings.txt"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
cat("Done:", length(files), "tables written to", OUT_DIR, "\n")
