import os, re, json, glob, zipfile
import pandas as pd
from collections import defaultdict

base_dir = os.path.expanduser("~/Desktop/PhDThesis")
dl_dir = os.path.join(base_dir, "galaxy_downloads")
out_dir = os.path.join(base_dir, "final_data")
os.makedirs(out_dir, exist_ok=True)

# 1. Load Master 130-Sample Manifest
meta_master = pd.read_csv(os.path.join(base_dir, "option1_matched_65v65.csv"))
expected_ids = set(meta_master["SampleID"])
print(f"Loaded manifest: {len(expected_ids)} samples expected.")

# 2. Load Pre-Computed CAZyDB Protein Lengths (aa -> coding kb)
len_path = os.path.join(base_dir, "cazy_lengths.tsv")
if not os.path.exists(len_path):
    raise FileNotFoundError(f"Missing {len_path}! Run the cazy_lengths.tsv generator first.")
cazy_kb = {}
with open(len_path) as f:
    for ln in f:
        p = ln.rstrip("\n").split("\t")
        if len(p) == 2:
            aa = float(p[1])
            if aa > 0: cazy_kb[p[0]] = (aa * 3.0) / 1000.0
print(f"Loaded {len(cazy_kb):,} CAZyDB protein coding lengths.")

# 3. Helper to locate batch zips flexibly across trial + batch1..4
batches = ["trial", "batch1", "batch2", "batch3", "batch4"]
fastp_info, bt2_info, mpa_info, mpa_species, cazy_rpk = {}, {}, {}, {}, defaultdict(lambda: defaultdict(float))
seen_frags = defaultdict(set)
cazy_re = re.compile(r"^(GH|GT|PL|CE|CBM|AA)[0-9]+(?:_[0-9]+)?$")
mpa_versions = set()
dia_sanity = {"fwd_samples": set(), "rev_samples": set(), "max_send": 0}

for b in batches:
    bpath = os.path.join(dl_dir, b)
    if not os.path.isdir(bpath):
        print(f"WARNING: Folder not found: {bpath}")
        continue

    def find_zip(patterns):
        for pat in patterns:
            hits = glob.glob(os.path.join(bpath, pat))
            if hits: return hits[0]
        return None

    z_fp  = find_zip(["*fastp*.zip"])
    z_bt  = find_zip(["*bowtie2*.zip"])
    z_mpa = find_zip(["*metaphlan*.zip"])
    z_fwd = find_zip(["*forward*.zip", "*fwd*.zip"])
    z_rev = find_zip(["*reverse*.zip", "*rev*.zip"])
    print(f"\nProcessing {b}: fastp={bool(z_fp)}, bt2={bool(z_bt)}, mpa={bool(z_mpa)}, fwd={bool(z_fwd)}, rev={bool(z_rev)}")

    # A. fastp JSON
    if z_fp:
        with zipfile.ZipFile(z_fp) as zf:
            for fn in [n for n in zf.namelist() if not n.endswith("/")]:
                m = re.search(r"(SRR\d+)", fn)
                if not m: continue
                srr = m.group(1)
                d = json.loads(zf.read(fn).decode("utf-8"))
                fastp_info[srr] = {
                    "Post_Trim_Reads": d["summary"]["after_filtering"]["total_reads"],
                    "Mean_Read_Len": round(d["summary"]["after_filtering"]["read1_mean_length"], 1)
                }

    # B. Bowtie2 stats
    if z_bt:
        with zipfile.ZipFile(z_bt) as zf:
            for fn in [n for n in zf.namelist() if not n.endswith("/")]:
                m = re.search(r"(SRR\d+)", fn)
                if not m: continue
                srr = m.group(1)
                txt = zf.read(fn).decode("utf-8", errors="ignore")
                rm = re.search(r"([\d.]+)% overall alignment rate", txt)
                bt2_info[srr] = float(rm.group(1)) if rm else 0.0

    # C. MetaPhlAn 4 (Strictly |s__ without |t__ + UNCLASSIFIED)
    if z_mpa:
        with zipfile.ZipFile(z_mpa) as zf:
            for fn in [n for n in zf.namelist() if not n.endswith("/")]:
                m = re.search(r"(SRR\d+)", fn)
                if not m: continue
                srr = m.group(1)
                sp_dict = {}
                unclass, mpa_reads = 0.0, None
                for ln in zf.read(fn).decode("utf-8").splitlines():
                    if ln.startswith("#mpa_"): mpa_versions.add(ln.strip())
                    if ln.startswith("#") and "reads processed" in ln:
                        mpa_reads = int(re.search(r"#(\d+) reads processed", ln).group(1))
                        continue
                    if ln.startswith("#") or not ln.strip(): continue
                    p = ln.split("\t")
                    if p[0] in ("UNCLASSIFIED", "UNKNOWN"):
                        unclass = float(p[2])
                    elif "|s__" in p[0] and "|t__" not in p[0]:
                        sp_name = p[0].split("|s__")[-1]
                        sp_dict[sp_name] = float(p[2])
                mpa_species[srr] = sp_dict
                mpa_info[srr] = {"MetaPhlAn_Unclassified_Pct": unclass, "MPA_Reads_Processed": mpa_reads}

    # D. DIAMOND Forward + Reverse (Fragment Deduplication + True slen RPK)
    for tag, z_dia in [("fwd", z_fwd), ("rev", z_rev)]:
        if not z_dia: continue
        with zipfile.ZipFile(z_dia) as zf:
            for fn in [n for n in zf.namelist() if not n.endswith("/")]:
                m = re.search(r"(SRR\d+)", fn)
                if not m: continue
                srr = m.group(1)
                dia_sanity[f"{tag}_samples"].add(srr)
                with zf.open(fn) as f:
                    for raw in f:
                        ln = raw.decode("utf-8", errors="ignore").strip()
                        if not ln: continue
                        c = ln.split("\t")
                        if len(c) < 10: continue
                        ev, pid, send = float(c[6]), float(c[9]), int(c[5])
                        if ev > 1.0001e-5 or pid < 50.0: continue
                        if send > dia_sanity["max_send"]: dia_sanity["max_send"] = send

                        sseqid = c[1]
                        gene_kb = cazy_kb.get(sseqid)
                        if not gene_kb: continue

                        fams = set()
                        for mod in sseqid.split("|")[1:]:
                            fm = cazy_re.match(mod)
                            if fm:
                                fams.add(fm.group(1) + re.search(r"[0-9]+", mod).group(0))
                        if not fams: continue

                        base_frag = re.sub(r"/[12]$", "", c[0])
                        for fam in fams:
                            if (base_frag, fam) not in seen_frags[srr]:
                                seen_frags[srr].add((base_frag, fam))
                                cazy_rpk[srr][fam] += (1.0 / gene_kb)

# 4. Final Completeness Audit
print("\n================ GLOBAL 130-SAMPLE MERGE AUDIT ================")
print(f"fastp: {len(fastp_info)}/130 | Bowtie2: {len(bt2_info)}/130 | MetaPhlAn: {len(mpa_species)}/130")
print(f"Diamond Fwd: {len(dia_sanity['fwd_samples'])}/130 | Diamond Rev: {len(dia_sanity['rev_samples'])}/130 | Global MaxSend: {dia_sanity['max_send']} aa")
print(f"MetaPhlAn DB Versions: {mpa_versions}")

missing_any = expected_ids - (set(fastp_info) & set(bt2_info) & set(mpa_species) & dia_sanity["fwd_samples"] & dia_sanity["rev_samples"])
if missing_any:
    print(f"WARNING — Missing from >=1 modality ({len(missing_any)} samples): {sorted(list(missing_any))[:10]}")
else:
    print("PERFECT: ALL 130/130 SAMPLES COMPLETE ACROSS ALL 5 MODALITIES!")

# 5. Build and Save Clean Matrices
valid_ids = sorted(list(expected_ids - missing_any))
meta_rows = []
for _, r in meta_master.iterrows():
    sid = r["SampleID"]
    if sid not in valid_ids: continue
    entry = r.to_dict()
    entry["Post_Trim_Reads"] = fastp_info[sid]["Post_Trim_Reads"]
    entry["Mean_Read_Len"] = fastp_info[sid]["Mean_Read_Len"]
    entry["Host_Alignment_Pct"] = bt2_info[sid]
    entry["Microbial_Read_Depth"] = int(entry["Post_Trim_Reads"] * (1.0 - entry["Host_Alignment_Pct"]/100.0))
    entry["MetaPhlAn_Unclassified_Pct"] = mpa_info[sid]["MetaPhlAn_Unclassified_Pct"]
    entry["MPA_Reads_Processed"] = mpa_info[sid]["MPA_Reads_Processed"]
    meta_rows.append(entry)

df_meta_final = pd.DataFrame(meta_rows).set_index("SampleID").loc[valid_ids]
df_tax_final  = pd.DataFrame.from_dict({s: mpa_species[s] for s in valid_ids}, orient="index").fillna(0.0).loc[valid_ids]
df_cazy_final = pd.DataFrame.from_dict({s: cazy_rpk[s] for s in valid_ids}, orient="index").fillna(0.0).loc[valid_ids]

df_meta_final.to_csv(os.path.join(out_dir, "metadata_130_final.csv"))
df_tax_final.to_csv(os.path.join(out_dir, "merged_metaphlan_species.csv"))
df_cazy_final.to_csv(os.path.join(out_dir, "merged_cazy_rpk.csv"))

print(f"\nSaved to {out_dir}/:")
print(f"  metadata_130_final.csv       -> {df_meta_final.shape}")
print(f"  merged_metaphlan_species.csv -> {df_tax_final.shape}")
print(f"  merged_cazy_rpk.csv          -> {df_cazy_final.shape}")
print("\nQuick Median Target CAZy RPK Preview by Subcohort:")
targets = [t for t in ["GH1", "GH2", "GH3", "GH78", "GH106"] if t in df_cazy_final.columns]
preview = df_cazy_final[targets].join(df_meta_final[["Subcohort"]]).groupby("Subcohort").median().round(1)
print(preview)
