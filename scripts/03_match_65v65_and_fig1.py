import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.optimize import linear_sum_assignment
from scipy.stats import kruskal, mannwhitneyu

# 1. Load your curated 254 adult WGS pool
df = pd.read_csv("option1_curated_adult_wgs.csv")

# 2. Stratified random sampling of 65 Indian adults (33 Bhopal + 32 Kerala)
bhopal_33 = df[df["Subcohort"] == "Indian (Bhopal)"].sample(n=33, random_state=42)
kerala_32 = df[df["Subcohort"] == "Indian (Kerala)"].sample(n=32, random_state=42)
df_ind_65 = pd.concat([bhopal_33, kerala_32]).reset_index(drop=True)

# 3. Optimal 1:1 Bipartite Age-Matching from the 166 Dutch Pre-Travel pool
df_dut_pool = df[df["Cohort"] == "Dutch (Western)"].reset_index(drop=True)

cost_matrix = np.abs(df_ind_65["Age"].values[:, None] - df_dut_pool["Age"].values[None, :])
row_ind, col_ind = linear_sum_assignment(cost_matrix)

df_dut_65 = df_dut_pool.iloc[col_ind].copy().reset_index(drop=True)
pair_diffs = np.abs(df_ind_65["Age"].values - df_dut_65["Age"].values)

# Combine into final balanced 65 vs 65 manifest
df_matched = pd.concat([df_ind_65, df_dut_65]).reset_index(drop=True)
df_matched.to_csv("option1_matched_65v65.csv", index=False)

# 4. Print Empirical Audit & Statistical Balance
print("=== 1:1 BIPARTITE AGE-MATCHING AUDIT (65 vs 65) ===")
print(f"Mean Pairwise Age Difference: {pair_diffs.mean():.2f} years | Median: {np.median(pair_diffs):.2f} | Max: {pair_diffs.max():.2f} years")
print(f"Pairs matched within +/- 5 years: {(pair_diffs <= 5).sum()} / 65")

summary_tbl = df_matched.groupby(["Cohort", "Subcohort"]).agg(
    N=("SampleID", "count"),
    Median_Spots_M=("Spots_Millions", "median"),
    IQR_Spots_M=("Spots_Millions", lambda x: np.percentile(x, 75) - np.percentile(x, 25)),
    Median_Bp=("Mean_Bp_Per_Spot", "median"),
    Median_Age=("Age", "median"),
    IQR_Age=("Age", lambda x: np.percentile(x, 75) - np.percentile(x, 25)),
    Min_Age=("Age", "min"),
    Max_Age=("Age", "max")
).round(2)
print("\n=== MATCHED 65 vs 65 COHORT SUMMARY ===")
print(summary_tbl)

_, mw_age_p = mannwhitneyu(df_ind_65["Age"], df_dut_65["Age"])
_, mw_spots_p = mannwhitneyu(df_ind_65["Spots_Millions"], df_dut_65["Spots_Millions"])
_, kw_spots_p = kruskal(*[g["Spots_Millions"].values for _, g in df_matched.groupby("Subcohort")])
_, kw_bp_p = kruskal(*[g["Mean_Bp_Per_Spot"].values for _, g in df_matched.groupby("Subcohort")])

print(f"\nAge Balance (Indian vs Dutch MWU): P = {mw_age_p:.4f}")
print(f"Depth Balance (Indian vs Dutch MWU): P = {mw_spots_p:.4e} | Subcohorts KW P = {kw_spots_p:.4e}")

# 5. Plot Updated Figure 1 (Fixed Panel B Y-axis & Honest Titles)
sns.set_theme(style="whitegrid")
fig, axes = plt.subplots(1, 3, figsize=(16, 5.4), dpi=300)

order_sub = ["Indian (Bhopal)", "Indian (Kerala)", "Dutch (Pre-Travel)"]
palette_map = {"Indian (Bhopal)": "#2b5c8f", "Indian (Kerala)": "#5499c7", "Dutch (Pre-Travel)": "#c0392b"}

# Panel A: Sequencing Depth
sns.violinplot(data=df_matched, x="Subcohort", y="Spots_Millions", order=order_sub, hue="Subcohort",
               palette=palette_map, inner=None, alpha=0.25, legend=False, ax=axes[0])
sns.boxplot(data=df_matched, x="Subcohort", y="Spots_Millions", order=order_sub, hue="Subcohort",
            palette=palette_map, width=0.28, showfliers=False, boxprops=dict(alpha=0.85), legend=False, ax=axes[0])
sns.stripplot(data=df_matched, x="Subcohort", y="Spots_Millions", order=order_sub, color="#2c3e50", size=3.4, alpha=0.55, jitter=0.15, ax=axes[0])
axes[0].axhline(1.0, color="#7f8c8d", linestyle="--", linewidth=1, label="1M QC Floor")
axes[0].legend(loc="upper left", fontsize=8.5, frameon=True)
axes[0].set_title(f"A. Raw Sequencing Depth Profile\n(Kruskal-Wallis P = {kw_spots_p:.2e})", fontsize=11.5, fontweight="bold", pad=10)
axes[0].set_ylabel("Paired-End Reads (Millions of Spots)", fontsize=10.5, fontweight="bold")
axes[0].set_xlabel("")

# Panel B: Pre-Trimmed Read-Pair Length
sns.violinplot(data=df_matched, x="Subcohort", y="Mean_Bp_Per_Spot", order=order_sub, hue="Subcohort",
               palette=palette_map, inner=None, alpha=0.25, legend=False, ax=axes[1])
sns.boxplot(data=df_matched, x="Subcohort", y="Mean_Bp_Per_Spot", order=order_sub, hue="Subcohort",
            palette=palette_map, width=0.28, showfliers=False, boxprops=dict(alpha=0.85), legend=False, ax=axes[1])
sns.stripplot(data=df_matched, x="Subcohort", y="Mean_Bp_Per_Spot", order=order_sub, color="#2c3e50", size=3.4, alpha=0.55, jitter=0.15, ax=axes[1])
axes[1].axhline(300, color="black", linestyle=":", linewidth=1.2, label="Nominal 2x150 bp (300 bp)")
axes[1].set_ylim(210, 312)
axes[1].legend(loc="upper right", fontsize=8.5, frameon=True)
axes[1].set_title(f"B. Pre-Trimmed Read-Pair Length\n(NextSeq 500, QIAamp; KW P = {kw_bp_p:.2e})", fontsize=11.5, fontweight="bold", pad=10)
axes[1].set_ylabel("Mean Bases per Paired-End Spot (bp)", fontsize=10.5, fontweight="bold")
axes[1].set_xlabel("")

# Panel C: 1:1 Age-Matched Adult Distribution
sns.violinplot(data=df_matched, x="Subcohort", y="Age", order=order_sub, hue="Subcohort",
               palette=palette_map, inner=None, alpha=0.25, legend=False, ax=axes[2])
sns.boxplot(data=df_matched, x="Subcohort", y="Age", order=order_sub, hue="Subcohort",
            palette=palette_map, width=0.28, showfliers=False, boxprops=dict(alpha=0.85), legend=False, ax=axes[2])
sns.stripplot(data=df_matched, x="Subcohort", y="Age", order=order_sub, color="#2c3e50", size=3.4, alpha=0.55, jitter=0.15, ax=axes[2])
axes[2].axhline(18, color="#e74c3c", linestyle="--", linewidth=1, label="Adult Inclusion Cutoff (18 yr)")
axes[2].legend(loc="upper left", fontsize=8.5, frameon=True)
axes[2].set_title(f"C. 1:1 Age-Matched Adult Distribution\n(Indian vs. Dutch MWU P = {mw_age_p:.4f})", fontsize=11.5, fontweight="bold", pad=10)
axes[2].set_ylabel("Subject Age (Years)", fontsize=10.5, fontweight="bold")
axes[2].set_xlabel("")

n_labels = [f"{s}\n(n = {len(df_matched[df_matched['Subcohort']==s])})" for s in order_sub]
for ax in axes:
    ax.set_xticks(range(len(order_sub)))
    ax.set_xticklabels(n_labels, fontsize=9.5, fontweight="bold")
    ax.tick_params(axis='x', rotation=10)

plt.suptitle("Age-Matched Adult WGS Cohort Profiles: PRJNA397112 (Indian, n=65) vs. PRJNA688274 (Dutch Pre-Travel, n=65)",
             fontsize=13, fontweight="bold", y=1.03)
plt.tight_layout()
plt.savefig("Fig1_Cohort_Matched_65v65.png", dpi=300, bbox_inches="tight")
plt.close()
print("\nSaved option1_matched_65v65.csv and Fig1_Cohort_Matched_65v65.png!")
