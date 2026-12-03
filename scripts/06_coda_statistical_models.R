library(vegan)
library(dplyr)
library(ggplot2)

set.seed(42)
base_dir <- path.expand("~/Desktop/PhDThesis")
data_dir <- file.path(base_dir, "final_data")
out_dir  <- file.path(base_dir, "results_v2")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# 1. Load Curated 130-Sample Matrices
meta <- read.csv(file.path(data_dir, "metadata_130_final.csv"), row.names = 1, check.names = TRUE)
tax_raw <- as.matrix(read.csv(file.path(data_dir, "merged_metaphlan_species.csv"), row.names = 1, check.names = TRUE))
cazy_raw <- as.matrix(read.csv(file.path(data_dir, "merged_cazy_rpk.csv"), row.names = 1, check.names = TRUE))

common_ids <- Reduce(intersect, list(rownames(meta), rownames(tax_raw), rownames(cazy_raw)))
meta <- meta[common_ids, ]
tax_raw <- tax_raw[common_ids, ]
cazy_raw <- cazy_raw[common_ids, ]

# Explicitly set Dutch (Western) as reference: Positive LFC = Indian Enriched
meta$Cohort <- relevel(factor(meta$Cohort), ref = "Dutch (Western)")
meta$Subcohort <- relevel(factor(meta$Subcohort), ref = "Dutch (Pre-Travel)")
meta$LogDepth <- log10(meta$Microbial_Read_Depth)

cat("=== LOADED ALIGNED DATASET: N =", nrow(meta), "SAMPLES ===\n")
print(table(meta$Subcohort))

# Helper: Prevalence Filter (>0.01% in >=10% of samples) + Scale-Invariant Base-2 CLR
make_clr <- function(mat, min_rel = 0.0001, min_prev = 0.10) {
  rel <- sweep(mat, 1, rowSums(mat), "/")
  keep <- colSums(rel > min_rel) >= (min_prev * nrow(rel))
  rel_f <- rel[, keep, drop = FALSE]
  rel_f <- sweep(rel_f, 1, rowSums(rel_f), "/")
  pseudo <- min(rel_f[rel_f > 0]) / 2.0
  clr <- t(apply(rel_f + pseudo, 1, function(x) log2(x) - mean(log2(x))))
  return(clr)
}

# Helper: Mode-Corrected Base-2 CLR Linear Model (LinDA-style)
run_coda_lm <- function(clr_mat, meta_df, term_regex = "^CohortIndian$", formula_str = "Abundance ~ Cohort + Age + LogDepth + MetaPhlAn_Unclassified_Pct") {
  res_list <- list()
  for (feat in colnames(clr_mat)) {
    df_m <- meta_df
    df_m$Abundance <- clr_mat[, feat]
    fit <- lm(as.formula(formula_str), data = df_m)
    sf <- summary(fit)
    idx <- grep(term_regex, rownames(sf$coefficients))
    if (length(idx) > 0) {
      res_list[[feat]] <- data.frame(
        Feature = feat,
        raw_LFC = sf$coefficients[idx, "Estimate"],
        SE = sf$coefficients[idx, "Std. Error"],
        df = fit$df.residual,
        stringsAsFactors = FALSE
      )
    }
  }
  res_df <- do.call(rbind, res_list)
  dens <- density(res_df$raw_LFC)
  mode_val <- dens$x[which.max(dens$y)]
  res_df$log2FoldChange <- res_df$raw_LFC - mode_val
  res_df$stat <- res_df$log2FoldChange / res_df$SE
  res_df$pvalue <- 2 * pt(-abs(res_df$stat), df = res_df$df)
  res_df$padj <- p.adjust(res_df$pvalue, method = "BH")
  attr(res_df, "mode_shift") <- mode_val
  return(res_df %>% arrange(padj))
}

# ==========================================
# AIM 1: TAXONOMIC CODA (MetaPhlAn 4)
# ==========================================
tax_clr <- make_clr(tax_raw)
cat("\n=== AIM 1: TAXONOMIC PROFILE (Retained species:", ncol(tax_clr), ") ===\n")

tax_dist <- vegdist(tax_clr, method = "euclidean")
cat("\n--- TAXA BETADISPER (Cohort) ---\n")
print(permutest(betadisper(tax_dist, meta$Cohort), permutations = 999))
cat("\n--- TAXA MARGINAL PERMANOVA (adonis2) ---\n")
print(adonis2(tax_dist ~ Age + LogDepth + MetaPhlAn_Unclassified_Pct + Cohort,
              data = meta, permutations = 999, method = "euclidean", by = "margin"))

res_tax <- run_coda_lm(tax_clr, meta)
cat("Taxa Mode Shift Applied:", round(attr(res_tax, "mode_shift"), 4), "\n")
write.csv(res_tax, file.path(out_dir, "taxa_coda_130.csv"), row.names = FALSE)
write.csv(tax_clr, file.path(out_dir, "taxa_clr_matrix.csv"))

cat("\nTop 15 Differentially Abundant Species (Positive = Indian | Negative = Dutch):\n")
print(head(res_tax[, c("Feature", "log2FoldChange", "SE", "padj")], 15), row.names = FALSE)

# ==========================================
# AIM 2: CAZYME CODA (DIAMOND True RPK -> TPM -> Base-2 CLR)
# ==========================================
cazy_clr <- make_clr(cazy_raw)
cat("\n=== AIM 2: CAZYME PROFILE (Retained CAZy families:", ncol(cazy_clr), ") ===\n")

cazy_dist <- vegdist(cazy_clr, method = "euclidean")
cat("\n--- CAZYME BETADISPER (Cohort) ---\n")
print(permutest(betadisper(cazy_dist, meta$Cohort), permutations = 999))
cat("\n--- CAZYME MARGINAL PERMANOVA (adonis2) ---\n")
print(adonis2(cazy_dist ~ Age + LogDepth + MetaPhlAn_Unclassified_Pct + Cohort,
              data = meta, permutations = 999, method = "euclidean", by = "margin"))

res_cazy <- run_coda_lm(cazy_clr, meta)
cat("CAZy Mode Shift Applied:", round(attr(res_cazy, "mode_shift"), 4), "\n")
write.csv(res_cazy, file.path(out_dir, "cazy_coda_130.csv"), row.names = FALSE)
write.csv(cazy_clr, file.path(out_dir, "cazy_clr_matrix.csv"))

targets <- c("GH1", "GH2", "GH3", "GH78", "GH106")
res_targets <- res_cazy[res_cazy$Feature %in% targets, ]
write.csv(res_targets, file.path(out_dir, "target_gh_130.csv"), row.names = FALSE)

cat("\n=== TARGET GLYCOSIDE HYDROLASES (Indian vs. Dutch, Positive = Indian) ===\n")
print(res_targets[, c("Feature", "raw_LFC", "log2FoldChange", "SE", "stat", "pvalue", "padj")], row.names = FALSE)

cat("\nTop 10 Global Differentially Abundant CAZy Families:\n")
print(head(res_cazy[, c("Feature", "log2FoldChange", "SE", "padj")], 10), row.names = FALSE)

# ==========================================
# AIM 3A: SENSITIVITY CHECK — 3 SUBCOHORTS (Bhopal vs Kerala vs Dutch)
# ==========================================
res_bhopal <- run_coda_lm(cazy_clr, meta, term_regex = "^SubcohortIndian \\(Bhopal\\)$",
                          formula_str = "Abundance ~ Subcohort + Age + LogDepth + MetaPhlAn_Unclassified_Pct")
res_kerala <- run_coda_lm(cazy_clr, meta, term_regex = "^SubcohortIndian \\(Kerala\\)$",
                          formula_str = "Abundance ~ Subcohort + Age + LogDepth + MetaPhlAn_Unclassified_Pct")

# Batch-free within-India comparison (Bhopal vs Kerala only, n = 65)
ind_mask <- meta$Cohort == "Indian"
meta_ind <- meta[ind_mask, ]
meta_ind$Subcohort <- relevel(droplevels(meta_ind$Subcohort), ref = "Indian (Bhopal)")
res_bk <- run_coda_lm(cazy_clr[ind_mask, ], meta_ind, term_regex = "^SubcohortIndian \\(Kerala\\)$",
                      formula_str = "Abundance ~ Subcohort + Age + LogDepth + MetaPhlAn_Unclassified_Pct")

sub_tbl <- data.frame(
  CAZy = targets,
  Bhopal_vs_Dutch_LFC = res_bhopal$log2FoldChange[match(targets, res_bhopal$Feature)],
  Bhopal_padj = res_bhopal$padj[match(targets, res_bhopal$Feature)],
  Kerala_vs_Dutch_LFC = res_kerala$log2FoldChange[match(targets, res_kerala$Feature)],
  Kerala_padj = res_kerala$padj[match(targets, res_kerala$Feature)],
  Kerala_vs_Bhopal_LFC = res_bk$log2FoldChange[match(targets, res_bk$Feature)],
  WithinIndia_padj = res_bk$padj[match(targets, res_bk$Feature)]
)
write.csv(sub_tbl, file.path(out_dir, "target_gh_subcohorts.csv"), row.names = FALSE)
cat("\n=== AIM 3A: 3-SUBCOHORT & BATCH-FREE WITHIN-INDIA SENSITIVITY ===\n")
print(sub_tbl, row.names = FALSE)

# ==========================================
# AIM 3B: WITHIN-COHORT READ-LENGTH SENSITIVITY AUDIT
# ==========================================
rl_rows <- list()
for (coh in c("Indian", "Dutch (Western)")) {
  idx <- meta$Cohort == coh
  for (t in targets) {
    if (t %in% colnames(cazy_clr)) {
      ct <- cor.test(meta$Mean_Read_Len[idx], cazy_clr[idx, t], method = "spearman", exact = FALSE)
      rl_rows[[paste(coh, t)]] <- data.frame(Cohort = coh, CAZy = t, Spearman_Rho = ct$estimate, pvalue = ct$p.value)
    }
  }
}
rl_df <- do.call(rbind, rl_rows)
rl_df$padj <- p.adjust(rl_df$pvalue, method = "BH")
write.csv(rl_df, file.path(out_dir, "read_length_sensitivity.csv"), row.names = FALSE)
cat("\n=== AIM 3B: WITHIN-COHORT READ-LENGTH SENSITIVITY (Should be NS) ===\n")
print(rl_df, row.names = FALSE)

# ==========================================
# AIM 3C: TAXON-TO-CAZYME SPEARMAN INTEGRATION
# ==========================================
# Pick top 15 differentially abundant named species (excluding unnamed GGB/SGB placeholders for readability, or keeping top 15 overall)
top15_taxa <- head(res_tax$Feature, 15)
cor_grid <- expand.grid(Taxon = top15_taxa, CAZy_Family = intersect(targets, colnames(cazy_clr)), stringsAsFactors = FALSE)
cor_grid$Spearman_Rho <- NA
cor_grid$pvalue <- NA
for (i in seq_len(nrow(cor_grid))) {
  ct <- cor.test(tax_clr[, cor_grid$Taxon[i]], cazy_clr[, cor_grid$CAZy_Family[i]], method = "spearman", exact = FALSE)
  cor_grid$Spearman_Rho[i] <- ct$estimate
  cor_grid$pvalue[i] <- ct$p.value
}
cor_grid$padj <- p.adjust(cor_grid$pvalue, method = "BH")
write.csv(cor_grid, file.path(out_dir, "taxon_cazy_integration_130.csv"), row.names = FALSE)

# Save PCA coordinates for clean Python/R plotting
pca_cazy <- prcomp(cazy_clr, scale. = FALSE)
var_cazy <- round(100 * (pca_cazy$sdev^2 / sum(pca_cazy$sdev^2)), 1)
pca_df <- data.frame(SampleID = rownames(meta), PC1 = pca_cazy$x[,1], PC2 = pca_cazy$x[,2],
                     Cohort = meta$Cohort, Subcohort = meta$Subcohort)
write.csv(pca_df, file.path(out_dir, "cazy_pca_coords.csv"), row.names = FALSE)
cat("\nCAZy Aitchison PCA Variance Explained: PC1 =", var_cazy[1], "% | PC2 =", var_cazy[2], "%\n")
cat("ALL ANALYSES COMPLETE! Outputs saved to", out_dir, "\n")
