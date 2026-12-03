import os
import numpy as np
import pandas as pd
from scipy.stats import kruskal

pkg_dir = os.path.expanduser("~/Desktop/PhDThesis/00_MANUSCRIPT_AND_GITHUB_PACKAGE")
meta = pd.read_csv(os.path.join(pkg_dir, "metadata/metadata_130_final.csv"))
rob  = pd.read_csv(os.path.join(pkg_dir, "tables/normalization_robustness_3methods.csv"))
sub  = pd.read_csv(os.path.join(pkg_dir, "tables/target_gh_subcohorts.csv"))
out_dir = os.path.join(pkg_dir, "tables")

# Helper: Format Median (Q1-Q3)
def med_iqr(series, decimals=2):
    med = np.median(series)
    q1, q3 = np.percentile(series, [25, 75])
    return f"{med:.{decimals}f} ({q1:.{decimals}f}–{q3:.{decimals}f})"

def fmt_p(p):
    if p < 0.001: return f"{p:.2e}"
    return f"{p:.3f}"

# ==========================================
# TABLE 1A: COHORT METADATA & POST-QC METRICS
# ==========================================
meta["Microbial_Reads_M"] = meta["Microbial_Read_Depth"] / 1e6
order_sub = ["Indian (Bhopal)", "Indian (Kerala)", "Dutch (Pre-Travel)"]

metrics = [
    ("Age (years)", "Age", 1),
    ("Raw Paired-End Spots (Millions)", "Spots_Millions", 2),
    ("Post-QC Microbial Reads (Millions)", "Microbial_Reads_M", 2),
    ("Post-Trim Mean Read Length (bp)", "Mean_Read_Len", 1),
    ("Bowtie2 Host Alignment (%)", "Host_Alignment_Pct", 2),
    ("MetaPhlAn 4 Unclassified (%)", "MetaPhlAn_Unclassified_Pct", 2)
]

t1a_rows = [
    {
        "Variable": "Sample Size (n)",
        "Indian (Bhopal)": str(sum(meta["Subcohort"] == "Indian (Bhopal)")),
        "Indian (Kerala)": str(sum(meta["Subcohort"] == "Indian (Kerala)")),
        "Dutch (Pre-Travel)": str(sum(meta["Subcohort"] == "Dutch (Pre-Travel)")),
        "Kruskal-Wallis P": "—"
    },
    {
        "Variable": "BioProject / DNA Kit / Platform",
        "Indian (Bhopal)": "PRJNA397112 / QIAamp / NextSeq 500",
        "Indian (Kerala)": "PRJNA397112 / QIAamp / NextSeq 500",
        "Dutch (Pre-Travel)": "PRJNA688274 / QIAamp / NextSeq 500",
        "Kruskal-Wallis P": "Matched"
    }
]

for label, col, dec in metrics:
    row = {"Variable": label}
    groups = []
    for s in order_sub:
        vals = meta.loc[meta["Subcohort"] == s, col].dropna()
        row[s] = med_iqr(vals, dec)
        groups.append(vals.values)
    _, kw_p = kruskal(*groups)
    row["Kruskal-Wallis P"] = fmt_p(kw_p)
    t1a_rows.append(row)

t1a = pd.DataFrame(t1a_rows)
t1a.to_csv(os.path.join(out_dir, "Table1A_Cohort_Characteristics.csv"), index=False)

# ==========================================
# TABLE 1B: COMMUNITY PERMANOVA & BETADISPER
# ==========================================
t1b = pd.DataFrame([
    {"Profile & Test": "Taxonomic (MetaPhlAn 4, 309 spp.)", "Model Term": "Cohort (Indian vs. Dutch)", "Df": "1", "R2 (%)": "9.30%", "F-stat": "13.87", "P-value": "0.001***"},
    {"Profile & Test": "Taxonomic (MetaPhlAn 4, 309 spp.)", "Model Term": "log10(Microbial Read Depth)", "Df": "1", "R2 (%)": "0.98%", "F-stat": "1.46", "P-value": "0.048*"},
    {"Profile & Test": "Taxonomic (MetaPhlAn 4, 309 spp.)", "Model Term": "Age (years)", "Df": "1", "R2 (%)": "0.89%", "F-stat": "1.32", "P-value": "0.090 (NS)"},
    {"Profile & Test": "Taxonomic (MetaPhlAn 4, 309 spp.)", "Model Term": "MetaPhlAn Unclassified (%)", "Df": "1", "R2 (%)": "0.79%", "F-stat": "1.17", "P-value": "0.179 (NS)"},
    {"Profile & Test": "Taxonomic (MetaPhlAn 4, 309 spp.)", "Model Term": "Residual (Collinear Shared = 4.27%)", "Df": "125", "R2 (%)": "83.78%", "F-stat": "—", "P-value": "—"},
    {"Profile & Test": "Taxonomic Dispersion (betadisper)", "Model Term": "Cohort Homogeneity", "Df": "1 / 128", "R2 (%)": "—", "F-stat": "14.75", "P-value": "0.001***"},
    {"Profile & Test": "Functional (CAZyme, 317 families)", "Model Term": "Cohort (Indian vs. Dutch)", "Df": "1", "R2 (%)": "9.51%", "F-stat": "13.97", "P-value": "0.001***"},
    {"Profile & Test": "Functional (CAZyme, 317 families)", "Model Term": "log10(Microbial Read Depth)", "Df": "1", "R2 (%)": "1.26%", "F-stat": "1.85", "P-value": "0.043*"},
    {"Profile & Test": "Functional (CAZyme, 317 families)", "Model Term": "MetaPhlAn Unclassified (%)", "Df": "1", "R2 (%)": "1.03%", "F-stat": "1.51", "P-value": "0.109 (NS)"},
    {"Profile & Test": "Functional (CAZyme, 317 families)", "Model Term": "Age (years)", "Df": "1", "R2 (%)": "0.70%", "F-stat": "1.03", "P-value": "0.344 (NS)"},
    {"Profile & Test": "Functional (CAZyme, 317 families)", "Model Term": "Residual (Collinear Shared = 2.41%)", "Df": "125", "R2 (%)": "85.09%", "F-stat": "—", "P-value": "—"},
    {"Profile & Test": "Functional Dispersion (betadisper)", "Model Term": "Cohort Homogeneity", "Df": "1 / 128", "R2 (%)": "—", "F-stat": "52.90", "P-value": "0.001***"}
])
t1b.to_csv(os.path.join(out_dir, "Table1B_PERMANOVA_Summary.csv"), index=False)

# ==========================================
# TABLE 2: MULTI-NORMALIZATION & REGIONAL GH TABLE
# ==========================================
order_gh = ["GH1", "GH78", "GH2", "GH3", "GH106"]
gh_desc = {
    "GH1": "Intracellular β-glucosidase / 6-P-β-glucosidase",
    "GH78": "α-L-rhamnosidase",
    "GH2": "β-galactosidase / β-glucosidase",
    "GH3": "β-glucosidase / β-xylosidase",
    "GH106": "α-L-rhamnosidase"
}
m_df = pd.merge(rob, sub, on="CAZy").set_index("CAZy").loc[order_gh].reset_index()

t2_rows = []
for _, r in m_df.iterrows():
    t2_rows.append({
        "CAZy Family": r["CAZy"],
        "Primary Activity": gh_desc[r["CAZy"]],
        "Mode-CLR LFC (Padj)": f"{r['ModeCLR_LFC']:+.2f} ({fmt_p(r['ModeCLR_padj'])})",
        "Core-CLR LFC (Padj)": f"{r['CoreCLR_LFC']:+.2f} ({fmt_p(r['CoreCLR_padj'])})",
        "Log2-TPM LFC (Padj)": f"{r['Log2TPM_LFC']:+.2f} ({fmt_p(r['Log2TPM_padj'])})",
        "Bhopal vs. Dutch LFC (Padj)": f"{r['Bhopal_vs_Dutch_LFC']:+.2f} ({fmt_p(r['Bhopal_padj'])})",
        "Kerala vs. Dutch LFC (Padj)": f"{r['Kerala_vs_Dutch_LFC']:+.2f} ({fmt_p(r['Kerala_padj'])})",
        "Kerala vs. Bhopal LFC (Padj)": f"{r['Kerala_vs_Bhopal_LFC']:+.2f} ({fmt_p(r['WithinIndia_padj'])})"
    })

t2 = pd.DataFrame(t2_rows)
t2.to_csv(os.path.join(out_dir, "Table2_GH_Robustness_Regional.csv"), index=False)

print("=== TABLE 1A (COHORT CHARACTERISTICS) ===")
print(t1a.to_string(index=False))
print("\n=== TABLE 2 (MULTI-NORMALIZATION & REGIONAL SENSITIVITY) ===")
print(t2.to_string(index=False))
print(f"\nSaved formatted CSV tables into {out_dir}/!")
