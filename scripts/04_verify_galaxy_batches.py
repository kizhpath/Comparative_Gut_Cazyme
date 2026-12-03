import sys, os, re, json, zipfile
import pandas as pd

if len(sys.argv) < 3:
    print("Usage: python3 verify_batch.py <batch_name> <batch_txt_file>")
    print("Example: python3 verify_batch.py batch2 batch2_32.txt")
    sys.exit(1)

batch_name = sys.argv[1]
txt_file = sys.argv[2]
base_dir = os.path.expanduser("~/Desktop/PhDThesis")
bdir = os.path.join(base_dir, "galaxy_downloads", batch_name)

with open(os.path.join(base_dir, txt_file)) as f:
    expected_ids = set(line.strip() for line in f if line.strip())

print(f"\n================ PRE-PURGE AUDIT: {batch_name} (Expected: {len(expected_ids)} samples) ================")
errors = []

zip_map = {
    "fastp": f"{batch_name}_fastp_json.zip",
    "bowtie2": f"{batch_name}_bowtie2_stats.zip",
    "metaphlan": f"{batch_name}_metaphlan.zip",
    "dia_fwd": f"{batch_name}_diamond_forward.zip",
    "dia_rev": f"{batch_name}_diamond_reverse.zip"
}

# 1. File presence, ZIP integrity, and exact SRR coverage check
for key, zname in zip_map.items():
    zpath = os.path.join(bdir, zname)
    if not os.path.exists(zpath):
        errors.append(f"MISSING FILE: {zpath}")
        continue
    try:
        with zipfile.ZipFile(zpath) as zf:
            bad_member = zf.testzip()
            if bad_member is not None:
                errors.append(f"CORRUPT ZIP ENTRY in {zname}: {bad_member}")
            members = [m for m in zf.infolist() if not m.filename.endswith("/")]
            empty_files = [m.filename for m in members if m.file_size == 0]
            if empty_files:
                errors.append(f"EMPTY FILES in {zname}: {empty_files[:5]}")
            found_ids = set()
            for m in members:
                hit = re.search(r"(SRR\d+)", m.filename)
                if hit: found_ids.add(hit.group(1))
            missing = expected_ids - found_ids
            extra = found_ids - expected_ids
            print(f"  [OK] {zname:<30} | {len(members)} files | {os.path.getsize(zpath)/1e6:6.1f} MB | Missing={len(missing)} | Extra={len(extra)}")
            if missing:
                errors.append(f"{zname} missing SRRs: {sorted(list(missing))[:5]}")
    except Exception as e:
        errors.append(f"FAILED TO OPEN {zname}: {e}")

if errors:
    print("\n!!! DO NOT PURGE — FIX THESE FILE ERRORS FIRST:")
    for e in errors: print("  -", e)
    sys.exit(1)

# 2. Check fastp JSON & Bowtie2 logs
min_reads, max_host = 10**12, 0.0
with zipfile.ZipFile(os.path.join(bdir, zip_map["fastp"])) as zf:
    for fn in [n for n in zf.namelist() if not n.endswith("/")]:
        d = json.loads(zf.read(fn).decode("utf-8"))
        r = d["summary"]["after_filtering"]["total_reads"]
        if r < min_reads: min_reads = r
with zipfile.ZipFile(os.path.join(bdir, zip_map["bowtie2"])) as zf:
    for fn in [n for n in zf.namelist() if not n.endswith("/")]:
        m = re.search(r"([\d.]+)% overall alignment rate", zf.read(fn).decode("utf-8", errors="ignore"))
        if not m: errors.append(f"Bowtie2 rate missing in {fn}")
        elif float(m.group(1)) > max_host: max_host = float(m.group(1))
print(f"\n  fastp Min Post-Trim Reads: {min_reads:,} | Bowtie2 Max Host %: {max_host:.2f}%")

# 3. Check MetaPhlAn 4 version & 100% summation
mpa_versions = set()
bad_sums = 0
with zipfile.ZipFile(os.path.join(bdir, zip_map["metaphlan"])) as zf:
    for fn in [n for n in zf.namelist() if not n.endswith("/")]:
        lines = zf.read(fn).decode("utf-8").splitlines()
        unclass, sp_sum = 0.0, 0.0
        for ln in lines:
            if ln.startswith("#mpa_"): mpa_versions.add(ln.strip())
            if ln.startswith("#") or not ln.strip(): continue
            p = ln.split("\t")
            if p[0] in ("UNCLASSIFIED", "UNKNOWN"): unclass = float(p[2])
            elif "|s__" in p[0] and "|t__" not in p[0]: sp_sum += float(p[2])
        if abs((unclass + sp_sum) - 100.0) > 0.5:
            bad_sums += 1
print(f"  MetaPhlAn 4 DB Version(s): {mpa_versions} | Samples not summing to 100%: {bad_sums}")
if bad_sums > 0:
    errors.append(f"{bad_sums} MetaPhlAn files did not sum to ~100%!")

# 4. Deep check Diamond Forward & Reverse (all samples, fast scan)
for tag, key, mate in [("Diamond Forward", "dia_fwd", "/1"), ("Diamond Reverse", "dia_rev", "/2")]:
    wrong_mate, max_send, max_ev, min_pid = 0, 0, 0.0, 100.0
    sample_hits, gh78_list, gh106_list = [], [], []
    with zipfile.ZipFile(os.path.join(bdir, zip_map[key])) as zf:
        for fn in [n for n in zf.namelist() if not n.endswith("/")]:
            h, g78, g106 = 0, 0, 0
            for ln in zf.read(fn).decode("utf-8").splitlines():
                if not ln.strip(): continue
                c = ln.split("\t")
                h += 1
                if not c[0].endswith(mate): wrong_mate += 1
                s_end, ev, pid = int(c[5]), float(c[6]), float(c[9])
                if s_end > max_send: max_send = s_end
                if ev > max_ev: max_ev = ev
                if pid < min_pid: min_pid = pid
                if "|GH78" in c[1]: g78 += 1
                if "|GH106" in c[1]: g106 += 1
            sample_hits.append(h); gh78_list.append(g78); gh106_list.append(g106)
    med_h = pd.Series(sample_hits).median()
    med_78 = pd.Series(gh78_list).median()
    med_106 = pd.Series(gh106_list).median()
    print(f"  {tag:<15} | MedHits={med_h:,.0f} | WrongMate={wrong_mate} | MaxEval={max_ev:.2e} | MinPid={min_pid:.1f}% | MaxSend={max_send} | MedGH78={med_78:,.0f} | MedGH106={med_106:,.0f}")
    if wrong_mate > 0: errors.append(f"{tag} had {wrong_mate} wrong mate tags!")
    if max_send < 2000: errors.append(f"{tag} MaxSend={max_send} < 2000 -> --subject-cover bug detected!")
    if med_78 < 500 or med_106 < 200: errors.append(f"{tag} low rhamnosidase counts (GH78={med_78}, GH106={med_106})!")
    if min_pid < 49.9 or max_ev > 1.01e-5: errors.append(f"{tag} cutoff violation (MinPid={min_pid}, MaxEval={max_ev})!")

print("\n" + "="*80)
if not errors:
    print(f"PASS: ALL CHECKS PASSED FOR {batch_name.upper()}! IT IS 100% SAFE TO PURGE FROM GALAXY.")
else:
    print("FAIL: DO NOT PURGE! FIX THESE ISSUES FIRST:")
    for e in errors: print("  -", e)
print("="*80)
