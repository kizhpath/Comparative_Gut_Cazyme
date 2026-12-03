# Comparative_Gut_Cazyme

# Comparative Gut Metagenomics & CAZyme Profiling Across Age-Matched Indian and Dutch Adults

**Evaluating Functional Divergence vs. Ecological Functional Redundancy in Gut Glycoside Hydrolase Reservoirs (`PRJNA397112` vs. `PRJNA688274`)**

## Motivation
While working in the UK healthcare sector, I noticed how widely Ashwagandha (*Withania somnifera*) is marketed as a supplement. Being native to Kerala, India—where Ayurveda is practiced extensively—I became curious whether baseline differences in gut microbiome composition between Indian and Western European populations might affect the microbial biotransformation and bioavailability of complex botanical glycosides. Recognizing the strict limitations of an *in silico* secondary analysis (namely, that public shotgun DNA datasets quantify baseline gene-family potential rather than validated herb-specific enzymatic kinetics or metabolite turnover), I reframed this study to test a rigorous, falsifiable metagenomic question: whether enterotype divergence drives functional divergence or ecological redundancy in gut glycoside hydrolase reservoirs.

---

## Study Design & Verified Key Findings ($N = 130$)
Two technically harmonized adult fecal WGS BioProjects (**100% Illumina NextSeq 500**, **100% QIAamp DNA Stool Mini Kit**) were strictly curated (`343` non-WGS, `190` post-travel, `24` baseline clinical, and `22` pediatric $<18$ yr runs excluded) and 1:1 age-matched via optimal bipartite matching (**65 Indian adults**: `33` Bhopal + `32` Kerala vs. **65 Dutch pre-travel adults**; Mann-Whitney U Age $P = 0.2295$; 3-subcohort Kruskal-Wallis Age $P = 0.184$).

Distinct Bacterial Profiles (Enterotypes): The populations have clearly separated gut microbiomes. The Dutch cohort is heavily dominated by the Lachnospiraceae family (such as Anaerobutyricum and Blautia), while the Indian cohort is enriched with completely different species like Megasphaera and Segatella.
Different Enzyme Toolkits (CAZymes): When looking at the overall profile of carbohydrate-active enzymes, there is a clear, continuous shift across the three geographic groups: Dutch $\rightarrow$ Kerala $\rightarrow$ Bhopal.
The Dutch Enrichment in Specific Enzymes: The Dutch cohort showed a robust, significantly higher abundance of two key enzymes—GH1 and GH78—which are heavily involved in breaking down complex plant sugars. This finding held true across three different, highly rigorous statistical testing methods.
Regional Differences Within India: Geography and diet matter even within a single country. The Kerala group had significantly higher levels of GH1 and GH78 compared to the Bhopal group. In fact, Kerala's levels of GH78 were practically on par with the Dutch cohort.
Matching Bacteria to Enzymes: The data shows a clear division of labor. The specific Dutch bacteria (Lachnospiraceae) are directly responsible for the high GH1 and GH78 levels, while Indian gut bacteria are more closely linked to a different enzyme (GH3).
---

## Publication Figures
![Figure 1: Cohort Curation & Age Matching](figures/Fig1_Cohort_Matched_65v65.png)
![Figure 2: Species-Level Volcano Plot](figures/Fig2_Taxa_Volcano_130.png)
![Figure 3: Top 20 Differentially Abundant Species](figures/Fig3_Top20_Taxa_Barplot_130.png)
![Figure 4: CAZyme Aitchison PCA](figures/Fig4_CAZy_Aitchison_PCA_Subcohorts.png)
![Figure 5: Target GH & Regional Sensitivity](figures/Fig5_Target_GH_Subcohort_Comparison.png)
![Figure 6: Taxon-to-CAZyme Co-Abundance Heatmap](figures/Fig6_Taxon_CAZy_Heatmap_130.png)

---

## Methodological Limitations
* **Modality Realism:** Short-read shotgun DNA measures gene-family copy number (functional potential), not RNA transcription or *in vivo* metabolite turnover; no empirical data in KEGG, CAZy, or MetaCyc validates microbial GH kinetics against *Withania somnifera* withanosides.
* **Cross-Study Constraints:** Although extraction kit (`QIAamp`), platform (`NextSeq 500`), and adult age were matched, inter-laboratory library preparation (`Nextera XT` vs. modified Nextera) remains collinear with `Cohort` (partially addressed via the batch-free Kerala vs. Bhopal internal comparison), and multi-modular `CAZyDB` hits reflect full-protein `slen` normalization rather than contig-level domain boundaries.
