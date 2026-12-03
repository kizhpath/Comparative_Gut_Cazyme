import csv
import json
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

try:
    from scipy.stats import kruskal, mannwhitneyu
    HAS_SCIPY = True
except ImportError:
    HAS_SCIPY = False

# 1. Load Raw NCBI Audit
with open("option1_raw_ncbi_audit.csv", "r", encoding="utf-8") as f:
    raw_rows = list(csv.DictReader(f))

def parse_age_years(val):
    if val is None:
        return None
    s = str(val).strip().lower()
    if s in ["", "na", "none", "missing", "not available", "not applicable", "unknown"]:
        return None
    if "month" in s or "mo" in s or "week" in s or "day" in s:
        return 0.5 # Explicitly flag infant/sub-year entries as < 18
    m = re.search(r"(\d+(\.\d+)?)", s)
    return float(m.group(1)) if m else None

curated = []
dropped_log = {"Non_WGS": 0, "Post_Travel": 0, "Clinical_Excl": 0, "Under_18_or_Missing_Age": 0, "Non_Fecal": 0}
indian_unparsed_ages = []

for r in raw_rows:
    if r["LibraryStrategy"] != "WGS":
        dropped_log["Non_WGS"] += 1
        continue

    attrs = json.loads(r["Attributes_JSON"])
    bp = r["BioProject"]
    spots = int(r["Total_Spots"])
    bases = int(r["Total_Bases"])
    mean_bp = float(r["Mean_Bp_Per_Spot"])

    if bp == "PRJNA397112":
        env_mat = attrs.get("env_material", "").lower()
        if env_mat and "faec" not in env_mat and "fec" not in env_mat and "stool" not in env_mat:
            dropped_log["Non_Fecal"] += 1
            continue

        raw_age = attrs.get("host_age", "")
        age = parse_age_years(raw_age)
        if age is None or age < 18.0:
            dropped_log["Under_18_or_Missing_Age"] += 1
            indian_unparsed_ages.append((r["SampleID"], raw_age))
            continue

        geo = attrs.get("geo_loc_name", "India")
        if "bhopal" in geo.lower():
            subcohort = "Indian (Bhopal)"
        elif "kerala" in geo.lower() or "kasaragod" in geo.lower():
            subcohort = "Indian (Kerala)"
        else:
            subcohort = f"Indian ({geo})"

        curated.append({
            "SampleID": r["SampleID"],
            "Cohort": "Indian",
            "Subcohort": subcohort,
            "BioProject": bp,
            "Instrument": r["Instrument"],
            "Total_Spots": spots,
            "Spots_Millions": spots / 1e6,
            "Mean_Bp_Per_Spot": mean_bp,
            "Age": age,
            "Diet_or_Sex": attrs.get("host_diet", "Unknown"),
            "Subject_ID": attrs.get("Number", r["SampleID"])
        })

    elif bp == "PRJNA688274":
        tp = attrs.get("Timepoint", "").strip().lower()
        if tp != "pre-travel":
            dropped_log["Post_Travel"] += 1
            continue

        # Exclude antibiotic, chronic GI disease, immunosuppressive, or corticosteroid use at baseline
        abx = attrs.get("Antibiotic_use", "No").strip().lower()
        gi = attrs.get("Chronic_GI_disease", "No").strip().lower()
        imm = attrs.get("immunosuppressive_use", "No").strip().lower()
        cort = attrs.get("corticosteroid_use", "No").strip().lower()
        if abx == "yes" or gi == "yes" or imm == "yes" or cort == "yes":
            dropped_log["Clinical_Excl"] += 1
            continue

        age = parse_age_years(attrs.get("Age", ""))
        if age is None or age < 18.0:
            dropped_log["Under_18_or_Missing_Age"] += 1
            continue

        curated.append({
            "SampleID": r["SampleID"],
            "Cohort": "Dutch (Western)",
            "Subcohort": "Dutch (Pre-Travel)",
            "BioProject": bp,
            "Instrument": r["Instrument"],
            "Total_Spots": spots,
            "Spots_Millions": spots / 1e6,
            "Mean_Bp_Per_Spot": mean_bp,
            "Age": age,
            "Diet_or_Sex": attrs.get("Sex", "Unknown"),
            "Subject_ID": attrs.get("Subject_id", r["SampleID"])
        })

df = pd.DataFrame(curated)

# Deduplicate by Subject_ID if any duplicate runs exist per subject
n_before_dedup = len(df)
df = df.sort_values("Total_Spots", ascending=False).drop_duplicates(subset=["BioProject", "Subject_ID"], keep="first")
n_dup_removed = n_before_dedup - len(df)

df.to_csv("option1_curated_adult_wgs.csv", index=False)

print("\n=== CURATION & EXCLUSION AUDIT ===")
for k, v in dropped_log.items():
    print(f"  Excluded ({k}): {v}")
print(f"  Excluded (Duplicate Subject_ID runs): {n_dup_removed}")
print(f"  Excluded PRJNA397112 Age values (<18 or missing): {indian_unparsed_ages}")

print("\n=== FINAL CURATED ADULT WGS COHORT SUMMARY ===")
summary_tbl = df.groupby(["Cohort", "Subcohort"]).agg(
    N=("SampleID", "count"),
    Median_Spots_M=("Spots_Millions", "median"),
    IQR_Spots_M=("Spots_Millions", lambda x: np.percentile(x, 75) - np.percentile(x, 25)),
    Median_Bp=("Mean_Bp_Per_Spot", "median"),
    Median_Age=("Age", "median"),
    Min_Age=("Age", "min"),
    Max_Age=("Age", "max")
).round(2)
print(summary_tbl)

# Statistical comparisons across subcohorts & cohorts
if HAS_SCIPY:
    groups_spots = [g["Spots_Millions"].values for _, g in df.groupby("Subcohort")]
    kw_spots_stat, kw_spots_p = kruskal(*groups_spots)
    ind_spots = df[df["Cohort"] == "Indian"]["Spots_Millions"]
    dut_spots = df[df["Cohort"] == "Dutch (Western)"]["Spots_Millions"]
    mw_spots_stat, mw_spots_p = mannwhitneyu(ind_spots, dut_spots)

    ind_age = df[df["Cohort"] == "Indian"]["Age"]
    dut_age = df[df["Cohort"] == "Dutch (Western)"]["Age"]
    mw_age_stat, mw_age_p = mannwhitneyu(ind_age, dut_age)
    print(f"\nDepth Test (Indian vs Dutch MWU): P = {mw_spots_p:.4e} | Subcohorts KW P = {kw_spots_p:.4e}")
    print(f"Age Test (Indian vs Dutch MWU): P = {mw_age_p:.4e}")
else:
    kw_spots_p, mw_spots_p, mw_age_p = np.nan, np.nan, np.nan

# ==========================================
# FIGURE 1: COHORT TECHNICAL EQUIVALENCE
# ==========================================
sns.set_theme(style="whitegrid")
fig, axes = plt.subplots(1, 3, figsize=(15.5, 5.2), dpi=300)

order_sub = [s for s in ["Indian (Bhopal)", "Indian (Kerala)", "Dutch (Pre-Travel)"] if s in df["Subcohort"].unique()]
palette_map = {"Indian (Bhopal)": "#2b5c8f", "Indian (Kerala)": "#5499c7", "Dutch (Pre-Travel)": "#c0392b"}

# Panel A: Sequencing Depth (Millions of Paired-End Spots)
sns.violinplot(data=df, x="Subcohort", y="Spots_Millions", order=order_sub, hue="Subcohort",
               palette=palette_map, inner=None, alpha=0.25, legend=False, ax=axes[0])
sns.boxplot(data=df, x="Subcohort", y="Spots_Millions", order=order_sub, hue="Subcohort",
            palette=palette_map, width=0.28, showfliers=False, boxprops=dict(alpha=0.85), legend=False, ax=axes[0])
sns.stripplot(data=df, x="Subcohort", y="Spots_Millions", order=order_sub, color="#2c3e50", size=3.2, alpha=0.55, jitter=0.15, ax=axes[0])

axes[0].axhline(1.0, color="#7f8c8d", linestyle="--", linewidth=1, label="1M QC Floor")
axes[0].set_title(f"A. Sequencing Depth Parity\n(Kruskal-Wallis P = {kw_spots_p:.2e})" if HAS_SCIPY else "A. Sequencing Depth Parity",
                  fontsize=11.5, fontweight="bold", pad=10)
axes[0].set_ylabel("Raw Paired-End Reads (Millions of Spots)", fontsize=10.5, fontweight="bold")
axes[0].set_xlabel("")
axes[0].tick_params(axis='x', rotation=12)

# Panel B: Mean Read-Pair Base Length (Geometry Alignment)
sns.boxplot(data=df, x="Subcohort", y="Mean_Bp_Per_Spot", order=order_sub, hue="Subcohort",
            palette=palette_map, width=0.35, showfliers=False, boxprops=dict(alpha=0.85), legend=False, ax=axes[1])
sns.stripplot(data=df, x="Subcohort", y="Mean_Bp_Per_Spot", order=order_sub, color="#2c3e50", size=3.2, alpha=0.5, jitter=0.15, ax=axes[1])
axes[1].axhline(300, color="black", linestyle=":", linewidth=1.2, label="Target 2x150 bp (300 bp)")
axes[1].set_ylim(250, 320)
axes[1].legend(loc="lower right", fontsize=8.5, frameon=True)
axes[1].set_title("B. Sequencing Geometry & Platform\n(100% Illumina NextSeq 500, QIAamp Kit)", fontsize=11.5, fontweight="bold", pad=10)
axes[1].set_ylabel("Mean Bases per Paired-End Spot (bp)", fontsize=10.5, fontweight="bold")
axes[1].set_xlabel("")
axes[1].tick_params(axis='x', rotation=12)

# Panel C: Adult Age Distribution (Age >= 18 Verification)
sns.violinplot(data=df, x="Subcohort", y="Age", order=order_sub, hue="Subcohort",
               palette=palette_map, inner=None, alpha=0.25, legend=False, ax=axes[2])
sns.boxplot(data=df, x="Subcohort", y="Age", order=order_sub, hue="Subcohort",
            palette=palette_map, width=0.28, showfliers=False, boxprops=dict(alpha=0.85), legend=False, ax=axes[2])
sns.stripplot(data=df, x="Subcohort", y="Age", order=order_sub, color="#2c3e50", size=3.2, alpha=0.55, jitter=0.15, ax=axes[2])
axes[2].axhline(18, color="#e74c3c", linestyle="--", linewidth=1, label="Adult Threshold (18 yr)")
axes[2].legend(loc="lower right", fontsize=8.5, frameon=True)
axes[2].set_title(f"C. Curated Adult Age Distribution\n(Indian vs. Dutch MWU P = {mw_age_p:.2e})" if HAS_SCIPY else "C. Curated Adult Age Distribution",
                  fontsize=11.5, fontweight="bold", pad=10)
axes[2].set_ylabel("Subject Age (Years)", fontsize=10.5, fontweight="bold")
axes[2].set_xlabel("")
axes[2].tick_params(axis='x', rotation=12)

# Add N labels under x-axis ticks
n_labels = [f"{s}\n(n = {len(df[df['Subcohort']==s])})" for s in order_sub]
for ax in axes:
    ax.set_xticks(range(len(order_sub)))
    ax.set_xticklabels(n_labels, fontsize=9.5, fontweight="bold")

plt.suptitle("Cohort Curation & Technical Equivalence: PRJNA397112 (Indian) vs. PRJNA688274 (Dutch Pre-Travel)",
             fontsize=13.5, fontweight="bold", y=1.03)
plt.tight_layout()
plt.savefig("Fig1_Cohort_Technical_Equivalence.png", dpi=300, bbox_inches="tight")
plt.close()
print("\nSaved curated table to option1_curated_adult_wgs.csv and figure to Fig1_Cohort_Technical_Equivalence.png!")
