# Cat Eye Syndrome — Genomic Profiling of Copy Number Gains in 22q11

**CSE4067 Bioinformatics Project | VIT University**  
**Authors:** B. Adhvaitha (22MIA1128) · P.J. Thiruchelvan (22MIA1178)  
**Submitted:** April 2026

---

## What This Project Does

This project analyses **63 real patient records** from the NCBI ClinVar database to build a complete genomic profile of **Cat Eye Syndrome (CES)** — a rare chromosomal disorder caused by extra copies of a segment on chromosome 22 (region 22q11).

Using Python, we:
- Parsed and cleaned a ClinVar CSV dataset
- Computed duplication lengths and ran descriptive statistics
- Identified cytogenetic hotspots and key driver genes (TBX1, CRKL)
- Produced 6 publication-quality visualisation figures
- Ran statistical tests (Shapiro-Wilk, t-test, outlier detection)

---

## Repository Structure

```
cat-eye-syndrome-genomics/
│
├── ces_analysis_REV3.py           # Main analysis script (final, Review 3)
├── clinvar_22q11_CES_FINAL.csv    # Dataset (63 GRCh38 copy number gain records)
├── README.md                      # This file
│
├── figures/                       # Output figures (generated when you run the script)
│   ├── fig1_length_distribution.png
│   ├── fig2_clinical_significance.png
│   ├── fig3_cytogenetic_bands.png
│   ├── fig4_scatter_start_vs_length.png
│   ├── fig5_gene_group_length.png
│   └── fig6_evidence_quality.png
│
└── reports/
    ├── REV1_BI.docx                # Review 1 — Project plan & background
    ├── REV2_CES_Bioinformatics.docx  # Review 2 — Implementation (Obj 1–3)
    └── REV3_CES_Bioinformatics.docx  # Review 3 — Final report (Obj 4–5)
```

---

## Dataset

| Parameter | Value |
|---|---|
| Source | NCBI ClinVar — variant_summary filtered extract |
| Reference Genome | GRCh38 / hg38 |
| Chromosome | 22 |
| Region | 22q11 (chr22: 18.09 – 22.65 Mb) |
| Variant Type | Copy Number Gain (Duplication) |
| Total Variants | 63 |
| Pathogenic | 58 (92.1%) |
| Uncertain Significance (VUS) | 5 (7.9%) |

> The CSV has embedded commas in phenotype columns. The script uses a custom regex-based parser to handle this — do NOT open and re-save it in Excel as that will corrupt the format.

---

## Setup & Installation

### Requirements
- Python 3.8 or higher
- pip

### Install dependencies

```bash
pip install pandas numpy matplotlib seaborn scipy
```

---

## How to Run

1. Clone this repository (see Git guide below)
2. Make sure `ces_analysis_REV3.py` and `clinvar_22q11_CES_FINAL.csv` are in the **same folder**
3. Open a terminal in that folder
4. Run:

```bash
python ces_analysis_REV3.py
```

> **Important:** Run from the terminal, not the VS Code Run button (▶), so figures display correctly.

All 6 figures will be saved as PNG files in the same folder, and will also pop up on screen one by one. Close each figure window to continue to the next.

---

## Results Summary

### Duplication Length Statistics

| Statistic | Value |
|---|---|
| Mean | 2.525 Mb |
| Median | 2.772 Mb |
| Std Dev | 0.698 Mb |
| IQR | 0.741 Mb |
| Min | 1.028 Mb |
| Max | 4.384 Mb |
| Skewness | −0.731 (left-skewed) |

### Key Findings

- **92.1%** of variants are Pathogenic; **7.9%** are Variants of Uncertain Significance (VUS)
- **85.7%** of variants are located in the **22q11.21** cytogenetic sub-band
- **TBX1** is present in 85.7% of variants — confirmed as the primary driver gene
- **CRKL** is present in 77.8% of variants and co-duplicates with TBX1 in 73.0% of cases
- Strong correlation between duplication length and gene count: **r = 0.895, p < 0.0001**
- All 25 expert-reviewed (criteria-provided) variants are classified **100% Pathogenic**

---

## Figures

| Figure | Description |
|---|---|
| Fig 1 | Histogram + Boxplot of duplication lengths |
| Fig 2 | Clinical significance bar chart |
| Fig 3 | Cytogenetic sub-band frequency |
| Fig 4 | Scatter plot — genomic start position vs length |
| Fig 5 | Box plot — duplication length by gene group (TBX1/CRKL) |
| Fig 6 | Evidence quality — review status pie + stacked bar |

---

## Project Objectives Status

| Objective | Description | Status |
|---|---|---|
| 1 | Descriptive genomic profiling | ✅ Complete |
| 2 | Duplication length analysis | ✅ Complete |
| 3 | Cytogenetic sub-band identification | ✅ Complete |
| 4 | Gene-level enrichment (TBX1, CRKL) | ✅ Complete |
| 5 | Clinical significance & confidence analysis | ✅ Complete |

---

## References

1. NCBI ClinVar. https://www.ncbi.nlm.nih.gov/clinvar/
2. Mears et al. (1995). Autosomal tetrasomy 22pter-q11 associated with Cat Eye Syndrome. *Nature Genetics*, 11(4), 443–448.
3. McDonald-McGinn et al. (2015). 22q11.2 deletion syndrome. *Nature Reviews Disease Primers*, 1, 15071.
4. Shaikh et al. (2000). Chromosome 22-specific low copy repeats and the 22q11.2 deletion syndrome. *Human Molecular Genetics*, 9(4), 489–501.
5. Jerome & Bhatt (2011). TBX1 and the DiGeorge/velocardiofacial syndrome critical region. *Trends in Molecular Medicine*, 17(5), 247–253.
6. Guris et al. (2001). Mice lacking the homologue of CRKL phenocopy neurocristopathies of DiGeorge syndrome. *Nature Genetics*, 27(3), 293–298.

---

*CSE4067 — Bioinformatics | School of Computer Science and Engineering | VIT University*
