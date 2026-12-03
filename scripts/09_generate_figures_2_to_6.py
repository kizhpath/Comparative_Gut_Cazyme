import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.patches import Ellipse

base_dir = os.path.expanduser("~/Desktop/PhDThesis")
res_dir  = os.path.join(base_dir, "results_v2")
fig_dir  = os.path.join(res_dir, "figures")
os.makedirs(fig_dir, exist_ok=True)
sns.set_theme(style="whitegrid")

def clean_sp(s):
    return s.replace("_", " ").replace(" ex Durand et al 2017", "")

# Load verified R outputs
tax_df = pd.read_csv(os.path.join(res_dir, "taxa_coda_130.csv"))
gh_df  = pd.read_csv(os.path.join(res_dir, "target_gh_130.csv"))
sub_df = pd.read_csv(os.path.join(res_dir, "target_gh_subcohorts.csv"))
pca_df = pd.read_csv(os.path.join(res_dir, "cazy_pca_coords.csv"))
cdf    = pd.read_csv(os.path.join(res_dir, "taxon_cazy_tpm_heatmap_stats.csv"))

tax_df["neg_log10_padj"] = -np.log10(tax_df["padj"].clip(lower=1e-75))
ind_top = tax_df[(tax_df["padj"] < 0.05) & (tax_df["log2FoldChange"] > 0)].sort_values("padj")
dut_top = tax_df[(tax_df["padj"] < 0.05) & (tax_df["log2FoldChange"] < 0)].sort_values("padj")

# --- FIGURE 2: TAXONOMIC VOLCANO PLOT ---
plt.figure(figsize=(10.5, 6.6), dpi=300)
cols_v = [
    "#2b5c8f" if (r["padj"] < 0.05 and r["log2FoldChange"] > 1) else
    ("#c0392b" if (r["padj"] < 0.05 and r["log2FoldChange"] < -1) else "#bdc3c7")
    for _, r in tax_df.iterrows()
]
plt.scatter(tax_df["log2FoldChange"], tax_df["neg_log10_padj"], c=cols_v, alpha=0.82, s=48, edgecolors="none")
plt.axhline(-np.log10(0.05), color="black", linestyle="--", linewidth=1)
plt.axvline(1, color="black", linestyle="--", linewidth=1)
plt.axvline(-1, color="black", linestyle="--", linewidth=1)

dut_offsets = [(0.35, 0.0), (0.35, 1.5), (0.35, -1.8), (0.35, 1.5), (0.35, -1.8)]
for (_, r), (dx, dy) in zip(dut_top.head(5).iterrows(), dut_offsets):
    plt.text(r["log2FoldChange"] + dx, r["neg_log10_padj"] + dy, clean_sp(r["Feature"]),
             fontsize=8.5, fontweight="bold", fontstyle="italic", ha="left", va="center", color="#1a252f")

ind_offsets = [(-0.3, 2.5, "right"), (-0.3, -2.2, "right"), (-0.3, 3.0, "right"), (0.1, 4.8, "left"), (-0.5, 1.2, "right")]
for (_, r), (dx, dy, ha) in zip(ind_top.head(5).iterrows(), ind_offsets):
    plt.text(r["log2FoldChange"] + dx, r["neg_log10_padj"] + dy, clean_sp(r["Feature"]),
             fontsize=8.5, fontweight="bold", fontstyle="italic", ha=ha, va="center", color="#1a252f")

plt.xlim(-11.5, 12.2); plt.ylim(-2, 75)
plt.xlabel("Covariate-Adjusted $\\log_2$ Fold Change (Base-2 CLR)\n[ < 0: Dutch (Western) Enriched | > 0: Indian Enriched ]", fontsize=11, fontweight="bold")
plt.ylabel("$-\\log_{10}$(BH-Adjusted $P$-value)", fontsize=11, fontweight="bold")
plt.title("Species-Level Taxonomic Divergence (MetaPhlAn 4, N = 130)", fontsize=13, fontweight="bold", pad=12)
plt.tight_layout()
plt.savefig(os.path.join(fig_dir, "Fig2_Taxa_Volcano_130.png"), dpi=300, bbox_inches="tight")
plt.close()

# --- FIGURE 3: TOP 20 TAXA BARPLOT ---
top20 = pd.concat([dut_top.head(10), ind_top.head(10)]).sort_values("log2FoldChange").reset_index(drop=True)
top20["Clean"] = top20["Feature"].apply(clean_sp)
top20["CI95"] = 1.96 * top20["SE"]

plt.figure(figsize=(10.5, 7.8), dpi=300)
bcols = ["#2b5c8f" if x > 0 else "#c0392b" for x in top20["log2FoldChange"]]
plt.barh(top20["Clean"], top20["log2FoldChange"], xerr=top20["CI95"], capsize=3, color=bcols, edgecolor="black", alpha=0.88, height=0.65)
plt.axvline(0, color="black", linewidth=1.2)
plt.yticks(fontstyle="italic", fontsize=9.5)
plt.xlabel("Covariate-Adjusted $\\log_2$ Fold Change ($\\pm 95\\%$ CI) [Base-2 CLR]\n[ < 0: Dutch Enriched | > 0: Indian Enriched ]", fontsize=11, fontweight="bold")
plt.title("Top Differentially Abundant Gut Bacterial Species (MetaPhlAn 4)", fontsize=13, fontweight="bold", pad=12)
plt.tight_layout()
plt.savefig(os.path.join(fig_dir, "Fig3_Top20_Taxa_Barplot_130.png"), dpi=300, bbox_inches="tight")
plt.close()

# --- FIGURE 4: CAZYME AITCHISON PCA (3 SUBCOHORTS) ---
def plot_cov_ellipse(x, y, ax, color, n_std=1.96):
    cov = np.cov(x, y)
    vals, vecs = np.linalg.eigh(cov)
    order = vals.argsort()[::-1]
    vals, vecs = vals[order], vecs[:, order]
    theta = np.degrees(np.arctan2(*vecs[:, 0][::-1]))
    w, h = 2 * n_std * np.sqrt(vals)
    ax.add_patch(Ellipse(xy=(np.mean(x), np.mean(y)), width=w, height=h, angle=theta,
                         facecolor=color, edgecolor=color, alpha=0.18, lw=1.5))

plt.figure(figsize=(8.5, 6.2), dpi=300)
ax = plt.gca()
pal = {"Indian (Bhopal)": "#2b5c8f", "Indian (Kerala)": "#16a085", "Dutch (Pre-Travel)": "#c0392b"}
for sub, col in pal.items():
    s = pca_df[pca_df["Subcohort"] == sub]
    ax.scatter(s["PC1"], s["PC2"], c=col, label=f"{sub} (n={len(s)})", s=50, alpha=0.85, edgecolors="white", lw=0.4)
    plot_cov_ellipse(s["PC1"], s["PC2"], ax, col)

ax.set_xlabel("PC1 (25.9% variance)", fontsize=11.5, fontweight="bold")
ax.set_ylabel("PC2 (14.9% variance)", fontsize=11.5, fontweight="bold")
ax.set_title("Aitchison PCA of Gut CAZyme Profiles (317 Families)\nPERMANOVA: Cohort R² = 9.51%, P = 0.001 | betadisper F = 52.90, P = 0.001", fontsize=12, fontweight="bold", pad=12)
ax.legend(title="Subcohort", frameon=True, fontsize=9.5)
plt.tight_layout()
plt.savefig(os.path.join(fig_dir, "Fig4_CAZy_Aitchison_PCA_Subcohorts.png"), dpi=300, bbox_inches="tight")
plt.close()

# --- FIGURE 5: TARGET GH OVERALL + 3-SUBCOHORT SENSITIVITY ---
order_gh = ["GH1", "GH78", "GH2", "GH3", "GH106"]
fig, axes = plt.subplots(1, 2, figsize=(14.5, 5.5), dpi=300)

gh_p = gh_df.set_index("Feature").loc[order_gh].reset_index()
gh_p["CI95"] = 1.96 * gh_p["SE"]
gh_cols = ["#2b5c8f" if (p < 0.05 and l > 0) else ("#c0392b" if (p < 0.05 and l < 0) else "#95a5a6")
           for l, p in zip(gh_p["log2FoldChange"], gh_p["padj"])]
bars = axes[0].barh(gh_p["Feature"], gh_p["log2FoldChange"], xerr=gh_p["CI95"], capsize=4, color=gh_cols, edgecolor="black", alpha=0.88, height=0.55)
axes[0].axvline(0, color="black", linestyle="--", lw=1.2)
axes[0].set_xlim(-1.85, 1.35)
for bar, lfc, ci, p in zip(bars, gh_p["log2FoldChange"], gh_p["CI95"], gh_p["padj"]):
    sig = "***" if p < 0.001 else ("**" if p < 0.01 else ("*" if p < 0.05 else "NS"))
    tip = lfc + ci if lfc >= 0 else lfc - ci
    off = 0.06 if lfc >= 0 else -0.06
    ha = "left" if lfc >= 0 else "right"
    axes[0].text(tip + off, bar.get_y() + bar.get_height()/2, f"{lfc:.2f} ({sig})\nP={p:.2e}" if p < 0.01 else f"{lfc:.2f} ({sig})\nP={p:.3f}",
                 va="center", ha=ha, fontsize=8.5, fontweight="bold", color="#2c3e50")
axes[0].set_xlabel("Mode-Corrected $\\log_2$FC ($\\pm 95\\%$ CI)\n[ < 0: Dutch Enriched | > 0: Indian Enriched ]", fontsize=10.5, fontweight="bold")
axes[0].set_ylabel("Target CAZy GH Family", fontsize=11, fontweight="bold")
axes[0].set_title("A. Overall Indian (n=65) vs. Dutch (n=65)", fontsize=12, fontweight="bold", pad=10)

sub_p = sub_df.set_index("CAZy").loc[order_gh].reset_index()
y_pos = np.arange(len(order_gh)); h = 0.25
axes[1].barh(y_pos + h, sub_p["Bhopal_vs_Dutch_LFC"], height=h, color="#2b5c8f", edgecolor="black", alpha=0.88, label="Bhopal vs. Dutch")
axes[1].barh(y_pos,     sub_p["Kerala_vs_Dutch_LFC"], height=h, color="#16a085", edgecolor="black", alpha=0.88, label="Kerala vs. Dutch")
axes[1].barh(y_pos - h, sub_p["Kerala_vs_Bhopal_LFC"], height=h, color="#e67e22", edgecolor="black", alpha=0.88, label="Kerala vs. Bhopal (Within-India)")
axes[1].axvline(0, color="black", linestyle="--", lw=1.2)
axes[1].set_yticks(y_pos); axes[1].set_yticklabels(order_gh, fontsize=10.5, fontweight="bold")
axes[1].set_xlim(-1.45, 1.05)

for i, r in sub_p.iterrows():
    for dy, col_l, col_p in [(h, "Bhopal_vs_Dutch_LFC", "Bhopal_padj"),
                             (0, "Kerala_vs_Dutch_LFC", "Kerala_padj"),
                             (-h, "Kerala_vs_Bhopal_LFC", "WithinIndia_padj")]:
        p = r[col_p]; l = r[col_l]
        if p < 0.05:
            st = "***" if p < 0.001 else ("**" if p < 0.01 else "*")
            axes[1].text(l + (0.04 if l >= 0 else -0.04), i + dy, st, va="center", ha="left" if l >= 0 else "right", fontsize=9.5, fontweight="bold")

axes[1].legend(loc="upper left", fontsize=8.5, frameon=True)
axes[1].set_xlabel("Mode-Corrected $\\log_2$FC (Base-2 CLR)", fontsize=10.5, fontweight="bold")
axes[1].set_title("B. Regional Subcohort & Batch-Free Within-India Check", fontsize=12, fontweight="bold", pad=10)
plt.suptitle("Target Glycoside Hydrolase Reservoirs Across Cohorts and Indian Regions", fontsize=13.5, fontweight="bold", y=1.02)
plt.tight_layout()
plt.savefig(os.path.join(fig_dir, "Fig5_Target_GH_Subcohort_Comparison.png"), dpi=300, bbox_inches="tight")
plt.close()

# --- FIGURE 6: TPM-NORMALIZED SPEARMAN HEATMAP ---
cdf["Clean"] = cdf["Taxon"].apply(clean_sp)
order_sp = list(dict.fromkeys(cdf["Clean"].tolist()))
rho_piv  = cdf.pivot(index="Clean", columns="CAZy", values="Spearman_Rho").loc[order_sp, order_gh]
padj_piv = cdf.pivot(index="Clean", columns="CAZy", values="padj").loc[order_sp, order_gh]

annot = np.empty(rho_piv.shape, dtype=object)
for i in range(rho_piv.shape[0]):
    for j in range(rho_piv.shape[1]):
        rv, pv = rho_piv.iloc[i, j], padj_piv.iloc[i, j]
        st = "***" if pv < 0.001 else ("**" if pv < 0.01 else ("*" if pv < 0.05 else ""))
        annot[i, j] = f"{rv:.2f}{st}"

plt.figure(figsize=(8.8, 8.2), dpi=300)
ax = sns.heatmap(rho_piv, cmap="vlag", vmin=-0.60, vmax=0.60, center=0, annot=annot, fmt="",
                 linewidths=0.8, linecolor="white", cbar_kws={"label": "Spearman's $\\rho$ (Species % vs. CAZyme TPM)"})
ax.axhline(8, color="black", linewidth=2.0)
ax.set_yticklabels(ax.get_yticklabels(), fontstyle="italic", fontsize=9.5)
plt.xlabel("Target CAZy Glycoside Hydrolase Family", fontsize=11, fontweight="bold")
plt.ylabel("Top Indian-Enriched (Top) vs. Dutch-Enriched (Bottom) Species", fontsize=10.5, fontweight="bold")
plt.title("Taxon-to-CAZyme Co-Abundance Integration (N = 130, TPM-Normalized)\n(* Padj < 0.05, ** < 0.01, *** < 0.001)", fontsize=11.8, fontweight="bold", pad=12)
plt.tight_layout()
plt.savefig(os.path.join(fig_dir, "Fig6_Taxon_CAZy_Heatmap_130.png"), dpi=300, bbox_inches="tight")
plt.close()
print("All finalized Figures 2-6 generated cleanly!")
