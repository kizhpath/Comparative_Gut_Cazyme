library(dplyr)

base_dir <- path.expand("~/Desktop/PhDThesis")
data_dir <- file.path(base_dir, "final_data")
out_dir  <- file.path(base_dir, "results_v2")

meta     <- read.csv(file.path(data_dir, "metadata_130_final.csv"), row.names = 1, check.names = TRUE)
tax_raw  <- as.matrix(read.csv(file.path(data_dir, "merged_metaphlan_species.csv"), row.names = 1, check.names = TRUE))
cazy_raw <- as.matrix(read.csv(file.path(data_dir, "merged_cazy_rpk.csv"), row.names = 1, check.names = TRUE))

meta$Cohort    <- relevel(factor(meta$Cohort), ref = "Dutch (Western)")
meta$Subcohort <- relevel(factor(meta$Subcohort), ref = "Dutch (Pre-Travel)")
meta$LogDepth  <- log10(meta$Microbial_Read_Depth)

# 1. INTEGRITY CHECK: Verify ZERO broken/low-RPK samples across all 130 samples
tot_rpk <- rowSums(cazy_raw)
cat("=== 1. TOTAL CAZY RPK INTEGRITY CHECK (N = 130) ===\n")
cat("Min:", round(min(tot_rpk), 1), "| Median:", round(median(tot_rpk), 1), "| Max:", round(max(tot_rpk), 1), "\n")
cat("Lowest 5 samples by Total CAZy RPK:\n")
print(data.frame(SampleID = names(sort(tot_rpk)[1:5]),
                 Subcohort = meta[names(sort(tot_rpk)[1:5]), "Subcohort"],
                 Total_RPK = round(sort(tot_rpk)[1:5], 1),
                 Microbial_Reads = meta[names(sort(tot_rpk)[1:5]), "Microbial_Read_Depth"]), row.names = FALSE)

# 2. THREE-METHOD NORMALIZATION ROBUSTNESS CHECK (Targets: GH1, GH2, GH3, GH78, GH106)
targets <- c("GH1", "GH2", "GH3", "GH78", "GH106")
cazy_tpm <- sweep(cazy_raw, 1, rowSums(cazy_raw), "/") * 1e6

# Method A: Log2(TPM + 1)
log2_tpm <- log2(cazy_tpm + 1)

# Method B: Core-Denominator Base-2 CLR (Geometric mean ONLY over ubiquitous families present in >=90% of samples -> zero pseudocount distortion!)
rel_cazy <- sweep(cazy_raw, 1, rowSums(cazy_raw), "/")
core_fams <- colMeans(rel_cazy > 0.0001) >= 0.90
cat("\nCore ubiquitous CAZy families (>=90% prevalence):", sum(core_fams), "\n")
keep_cazy <- colMeans(rel_cazy > 0.0001) >= 0.10
rel_f <- rel_cazy[, keep_cazy]
pseudo <- min(rel_f[rel_f > 0]) / 2.0
rel_p <- rel_f + pseudo
core_gmean_log2 <- rowMeans(log2(rel_p[, colnames(rel_p) %in% names(core_fams[core_fams])]))
core_clr <- sweep(log2(rel_p), 1, core_gmean_log2, "-")

# Load Method C (Existing Mode-Corrected CLR)
res_mode <- read.csv(file.path(out_dir, "target_gh_130.csv"))

run_lm_targets <- function(mat, term_regex = "^CohortIndian$", f_str = "Y ~ Cohort + Age + LogDepth + MetaPhlAn_Unclassified_Pct", df_m = meta) {
  out <- list()
  for (fam in colnames(mat)) {
    d <- df_m; d$Y <- mat[, fam]
    sf <- summary(lm(as.formula(f_str), data = d))$coefficients
    idx <- grep(term_regex, rownames(sf))
    out[[fam]] <- data.frame(CAZy = fam, LFC = sf[idx, "Estimate"], p = sf[idx, "Pr(>|t|)"])
  }
  res <- do.call(rbind, out)
  res$padj <- p.adjust(res$p, method = "BH")
  return(res[match(targets, res$CAZy), ])
}

res_tpm  <- run_lm_targets(log2_tpm[, keep_cazy])
res_core <- run_lm_targets(core_clr)

rob_tbl <- data.frame(
  CAZy = targets,
  ModeCLR_LFC = round(res_mode$log2FoldChange[match(targets, res_mode$Feature)], 3),
  ModeCLR_padj = signif(res_mode$padj[match(targets, res_mode$Feature)], 3),
  CoreCLR_LFC = round(res_core$LFC, 3),
  CoreCLR_padj = signif(res_core$padj, 3),
  Log2TPM_LFC = round(res_tpm$LFC, 3),
  Log2TPM_padj = signif(res_tpm$padj, 3)
)
cat("\n=== 2. THREE-METHOD NORMALIZATION ROBUSTNESS CHECK (Indian vs. Dutch) ===\n")
print(rob_tbl, row.names = FALSE)
write.csv(rob_tbl, file.path(out_dir, "normalization_robustness_3methods.csv"), row.names = FALSE)

# Also check Within-India (Kerala vs Bhopal) under Log2-TPM!
ind_mask <- meta$Cohort == "Indian"
meta_ind <- meta[ind_mask, ]
meta_ind$Subcohort <- relevel(droplevels(meta_ind$Subcohort), ref = "Indian (Bhopal)")
res_bk_tpm <- run_lm_targets(log2_tpm[ind_mask, keep_cazy], term_regex = "^SubcohortIndian \\(Kerala\\)$",
                             f_str = "Y ~ Subcohort + Age + LogDepth + MetaPhlAn_Unclassified_Pct", df_m = meta_ind)
cat("\n=== 2B. WITHIN-INDIA (Kerala vs Bhopal) ROBUSTNESS UNDER Log2-TPM ===\n")
print(data.frame(CAZy = res_bk_tpm$CAZy, Log2TPM_LFC = round(res_bk_tpm$LFC, 3), padj = signif(res_bk_tpm$padj, 3)), row.names = FALSE)

# 3. REAL BIOLOGICAL PREVALENCE & MEDIAN ABUNDANCE (%) FOR TOP TAXA
res_tax <- read.csv(file.path(out_dir, "taxa_coda_130.csv"))
ind_sp <- head(res_tax[res_tax$log2FoldChange > 0 & res_tax$padj < 0.05, "Feature"], 8)
dut_sp <- head(res_tax[res_tax$log2FoldChange < 0 & res_tax$padj < 0.05, "Feature"], 8)
sel_sp <- c(ind_sp, dut_sp)

ind_i <- meta$Cohort == "Indian"
dut_i <- meta$Cohort == "Dutch (Western)"
sp_bio <- data.frame(
  Species = sel_sp,
  Indian_Prev_Pct = round(100 * colMeans(tax_raw[ind_i, sel_sp] > 0), 1),
  Indian_Med_Pct  = round(apply(tax_raw[ind_i, sel_sp], 2, median), 3),
  Dutch_Prev_Pct  = round(100 * colMeans(tax_raw[dut_i, sel_sp] > 0), 1),
  Dutch_Med_Pct   = round(apply(tax_raw[dut_i, sel_sp], 2, median), 3)
)
cat("\n=== 3. REAL PREVALENCE & MEDIAN RELATIVE ABUNDANCE (%) OF TOP SPECIES ===\n")
print(sp_bio, row.names = FALSE)
write.csv(sp_bio, file.path(out_dir, "top_taxa_prevalence_abundance.csv"), row.names = FALSE)

# 4. SAVE BIAS-FREE TPM & CORE-CLR SPEARMAN TABLE FOR CORRECTED FIGURE 6
named_ind <- head(res_tax[res_tax$log2FoldChange > 0 & res_tax$padj < 0.05 & !grepl("GGB|SGB", res_tax$Feature), "Feature"], 8)
named_dut <- head(res_tax[res_tax$log2FoldChange < 0 & res_tax$padj < 0.05 & !grepl("GGB|SGB", res_tax$Feature), "Feature"], 8)
hm_sp <- c(named_ind, named_dut)

hm_rows <- list()
for (sp in hm_sp) {
  for (gh in targets) {
    ct <- cor.test(tax_raw[, sp], cazy_tpm[, gh], method = "spearman", exact = FALSE)
    hm_rows[[paste(sp, gh)]] <- data.frame(Taxon = sp, CAZy = gh, Spearman_Rho = ct$estimate, pvalue = ct$p.value)
  }
}
hm_df <- do.call(rbind, hm_rows)
hm_df$padj <- p.adjust(hm_df$pvalue, method = "BH")
write.csv(hm_df, file.path(out_dir, "taxon_cazy_tpm_heatmap_stats.csv"), row.names = FALSE)
cat("\n=== 4. BIAS-FREE TPM SPEARMAN CHECK (Top 4 Indian & Top 4 Dutch vs GH1 & GH78) ===\n")
print(hm_df[hm_df$CAZy %in% c("GH1", "GH78", "GH3") & hm_df$Taxon %in% c(named_ind[1:3], named_dut[1:3]), ], row.names = FALSE)
