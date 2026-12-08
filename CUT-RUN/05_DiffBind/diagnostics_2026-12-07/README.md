
# Diagnostics, 2026-12-07

Scripts and small result tables from the check of the round-1 DiffBind calls against the rerun (edgeR group and design calls, DESeq2). Not part of the production pipeline.

- Production Step 5 (edgeR group1/group2, design=FALSE) is 05.0_DiffBind_array.sh and 05.0_DiffBind_Contrasts.R in the parent folder. Its counts (05.1 summary) are the source of truth.

- method_compare.csv comes from a separate diagnostic run and its counts differ from the production counts. Use it only to compare methods.

- Scripts: list_samples.R, replay_old_calls.R, reanalyze_old_counts.R, rerun_group_vs_design.R, normalization_scan.R, method_compare.R (submitted with method_compare.sbatch).

- Tables: method_compare.csv, normalization_scan.csv, rerun_group_vs_design.csv.

- Not included: RDS files, per-site CSVs, PDF, logs.

- Written for Alpine. Paths are not generalized.

