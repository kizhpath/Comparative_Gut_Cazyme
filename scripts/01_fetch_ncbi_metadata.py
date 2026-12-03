import csv
import json
import time
import urllib.request
import urllib.parse
import xml.etree.ElementTree as ET
from collections import Counter

bioprojects = ["PRJNA397112", "PRJNA688274"]
all_records = []

for bp in bioprojects:
    print(f"Querying NCBI SRA for {bp}...")
    esearch_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode({
        "db": "sra", "term": f"{bp}[BioProject]", "usehistory": "y", "retmode": "json"
    })
    with urllib.request.urlopen(esearch_url) as resp:
        res = json.loads(resp.read().decode("utf-8"))["esearchresult"]
        total_count = int(res["count"])
        webenv = res["webenv"]
        query_key = res["querykey"]
    print(f"  Found {total_count} total SRA runs in {bp}.")

    batch_size = 150
    for start in range(0, total_count, batch_size):
        efetch_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + urllib.parse.urlencode({
            "db": "sra", "query_key": query_key, "WebEnv": webenv,
            "retstart": start, "retmax": batch_size, "retmode": "xml"
        })
        with urllib.request.urlopen(efetch_url) as resp:
            root = ET.fromstring(resp.read())

        for pkg in root.findall(".//EXPERIMENT_PACKAGE"):
            run_el = pkg.find(".//RUN_SET/RUN")
            if run_el is None:
                continue
            run_acc = run_el.attrib.get("accession", "")
            spots = int(run_el.attrib.get("total_spots", 0) or 0)
            bases = int(run_el.attrib.get("total_bases", 0) or 0)
            avg_len = round(bases / spots, 1) if spots > 0 else 0

            lib_strat = pkg.findtext(".//DESIGN/LIBRARY_DESCRIPTOR/LIBRARY_STRATEGY") or ""
            lib_source = pkg.findtext(".//DESIGN/LIBRARY_DESCRIPTOR/LIBRARY_SOURCE") or ""
            lib_sel = pkg.findtext(".//DESIGN/LIBRARY_DESCRIPTOR/LIBRARY_SELECTION") or ""
            layout_el = pkg.find(".//DESIGN/LIBRARY_DESCRIPTOR/LIBRARY_LAYOUT/*")
            lib_layout = layout_el.tag if layout_el is not None else ""

            instrument = ""
            for p in pkg.findall(".//PLATFORM/*"):
                instrument = p.findtext("INSTRUMENT_MODEL") or p.tag
                break

            sample_title = pkg.findtext(".//SAMPLE/TITLE") or ""
            attrs = {}
            for attr in pkg.findall(".//SAMPLE/SAMPLE_ATTRIBUTES/SAMPLE_ATTRIBUTE"):
                tag = attr.findtext("TAG") or ""
                val = attr.findtext("VALUE") or ""
                if tag:
                    attrs[tag] = val

            all_records.append({
                "SampleID": run_acc,
                "BioProject": bp,
                "LibraryStrategy": lib_strat,
                "LibrarySource": lib_source,
                "LibrarySelection": lib_sel,
                "LibraryLayout": lib_layout,
                "Instrument": instrument,
                "Total_Spots": spots,
                "Total_Bases": bases,
                "Mean_Bp_Per_Spot": avg_len,
                "Sample_Title": sample_title,
                "Attributes_JSON": json.dumps(attrs)
            })
        time.sleep(0.5)

# Save full raw metadata
out_cols = ["SampleID", "BioProject", "LibraryStrategy", "LibrarySource", "LibrarySelection",
            "LibraryLayout", "Instrument", "Total_Spots", "Total_Bases", "Mean_Bp_Per_Spot",
            "Sample_Title", "Attributes_JSON"]

with open("option1_raw_ncbi_audit.csv", "w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(f, fieldnames=out_cols)
    writer.writeheader()
    writer.writerows(all_records)

# Print diagnostic summaries
for bp in bioprojects:
    sub = [r for r in all_records if r["BioProject"] == bp]
    print(f"\n================ {bp} SUMMARY ({len(sub)} runs) ================")
    print("LibraryStrategy:", Counter(r["LibraryStrategy"] for r in sub))
    print("Instrument:", Counter(r["Instrument"] for r in sub))
    wgs_sub = [r for r in sub if r["LibraryStrategy"] == "WGS"]
    print(f"WGS-only count: {len(wgs_sub)}")
    if wgs_sub:
        spots_m = sorted([r["Total_Spots"] / 1e6 for r in wgs_sub])
        print(f"WGS Total_Spots (Millions) -> Min: {spots_m[0]:.2f}M | Median: {spots_m[len(spots_m)//2]:.2f}M | Max: {spots_m[-1]:.2f}M")
        print("Sample Title examples (first 3 WGS):")
        for ex in wgs_sub[:3]:
            print(f"  {ex['SampleID']} | Title: {ex['Sample_Title']} | Attrs: {ex['Attributes_JSON']}")
