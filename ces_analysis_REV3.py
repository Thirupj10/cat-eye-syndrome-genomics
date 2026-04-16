"""
=============================================================================
CSE4067 - Bioinformatics Project | Review 3 (Final)
Cat Eye Syndrome (CES): Genomic Profiling of Copy Number Gains in 22q11
=============================================================================
Authors : B. Adhvaitha (22MIA1128) | P.J. Thiruchelvan (22MIA1178)
Dataset : ClinVar 22q11 CES Filtered Dataset (clinvar_22q11_CES_FINAL.csv)
Platform: Python 3.x | VS Code
=============================================================================

HOW TO RUN IN VS CODE:
  1. Place this file and clinvar_22q11_CES_FINAL.csv in the SAME folder.
  2. Open that folder in VS Code (File → Open Folder).
  3. Open a terminal: View → Terminal  (or  Ctrl + ` )
  4. Install dependencies once:
         pip install pandas numpy matplotlib seaborn scipy
  5. Run:
         python ces_analysis_REV3.py
  6. All 6 figures will be saved as PNG files in the same folder,
     and every figure will also pop up on screen (close each to continue).

NOTE: If you use the VS Code "Run" button (▶), figures may not appear.
      Always run from the integrated terminal as shown in step 5.
=============================================================================
"""

# ──────────────────────────────────────────────────────────────────────────
# SECTION 1 ── IMPORTS
# ──────────────────────────────────────────────────────────────────────────
import re
import os
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('TkAgg')          # interactive backend for VS Code terminal
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
from scipy import stats
from collections import Counter

print("=" * 65)
print("  CSE4067 | Cat Eye Syndrome – 22q11 Genomic Profiling (Rev 3)")
print("=" * 65)

# ──────────────────────────────────────────────────────────────────────────
# SECTION 2 ── DATA LOADING & PARSING
# ──────────────────────────────────────────────────────────────────────────
# ClinVar CSVs embed commas inside PhenotypeIDs / PhenotypeList fields,
# so we use a regex-based parser to reliably extract the columns we need.

DATA_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                         "clinvar_22q11_CES_FINAL.csv")


def parse_clinvar_csv(path):
    """
    Parse a ClinVar variant_summary CSV that has embedded commas.

    Returns
    -------
    pd.DataFrame with columns:
        AlleleID, Type, Assembly, Chromosome, Start, Stop,
        ClinicalSignificance, Cytogenetic, Length, LengthMb,
        Genes, NumGenes, ReviewStatus
    """
    records = []
    with open(path, "r") as fh:
        lines = fh.readlines()

    for line in lines[1:]:                   # skip header
        line = line.rstrip()
        if not line:
            continue

        # ── Assembly block: GRCh3x, accession, chrom, start, stop ──────
        m = re.search(r"(GRCh3[678]),(NC_\d+\.\d+),(\d+),(\d+),(\d+)", line)
        if not m:
            continue

        assembly = m.group(1)
        chrom    = m.group(3)
        start    = int(m.group(4))
        stop     = int(m.group(5))

        # ── AlleleID & Type ─────────────────────────────────────────────
        first_fields = line.split(",", 3)
        allele_id    = first_fields[0].lstrip("#")
        variant_type = first_fields[1]

        # ── Clinical significance ────────────────────────────────────────
        cs_match = re.search(
            r",(Pathogenic|Benign|Likely pathogenic|"
            r"Uncertain significance|Likely benign|not provided),",
            line,
        )
        clinsig = cs_match.group(1) if cs_match else "Other"

        # ── Cytogenetic sub-band ─────────────────────────────────────────
        cyto_match = re.search(r"(22q11\.\d+(?:-\d+\.\d+)?)", line)
        cyto = cyto_match.group(1) if cyto_match else "unknown"

        # ── Gene symbols ────────────────────────────────────────────────
        # The GeneSymbol field lists genes as  "subset of N genes: A:B:C"
        # or a single gene name.
        gene_match = re.search(r"subset of \d+ genes: ([^,]+)", line)
        if gene_match:
            raw = gene_match.group(1).replace(":", ",")
            genes = [g.strip() for g in raw.split(",")
                     if g.strip() and not g.strip().startswith("covers")]
        else:
            # Single-gene field is col 4 (0-indexed)
            fields = line.split(",")
            sym = fields[4].strip() if len(fields) > 4 else ""
            genes = [sym] if sym and sym not in ("-1", "-", "") else []

        # ── Review status ────────────────────────────────────────────────
        rev_match = re.search(
            r"(criteria provided[^,]*|no assertion criteria provided"
            r"|reviewed by expert panel)",
            line, re.IGNORECASE
        )
        review_status = rev_match.group(1).strip() if rev_match else "not provided"

        records.append({
            "AlleleID"            : allele_id,
            "Type"                : variant_type,
            "Assembly"            : assembly,
            "Chromosome"          : chrom,
            "Start"               : start,
            "Stop"                : stop,
            "ClinicalSignificance": clinsig,
            "Cytogenetic"         : cyto,
            "Length"              : stop - start,
            "Genes"               : genes,
            "ReviewStatus"        : review_status,
        })

    df = pd.DataFrame(records)
    df["LengthMb"] = df["Length"] / 1_000_000
    df["NumGenes"] = df["Genes"].apply(len)
    return df


# ── Load & filter ────────────────────────────────────────────────────────
df_all = parse_clinvar_csv(DATA_PATH)

df = df_all[
    (df_all["Assembly"] == "GRCh38") &
    (df_all["Length"]   >  1_000)
].copy().reset_index(drop=True)

df["CytoBand"] = df["Cytogenetic"].apply(
    lambda x: "22q11.21-11.22" if "11.22" in x else "22q11.21"
)

print(f"\n[1] Raw records parsed        : {len(df_all)}")
print(f"    GRCh38 filtered variants  : {len(df)}")


# ──────────────────────────────────────────────────────────────────────────
# SECTION 3 ── DESCRIPTIVE STATISTICS (Rev 1 & 2)
# ──────────────────────────────────────────────────────────────────────────
stats_series = df["LengthMb"].describe()
iqr          = df["LengthMb"].quantile(0.75) - df["LengthMb"].quantile(0.25)
skewness     = df["LengthMb"].skew()
kurtosis_val = df["LengthMb"].kurt()

print("\n[2] Descriptive Statistics – Duplication Length (Mb)")
print("-" * 45)
print(f"    Count            : {int(stats_series['count'])}")
print(f"    Mean             : {stats_series['mean']:.3f} Mb")
print(f"    Median           : {stats_series['50%']:.3f} Mb")
print(f"    Std Dev          : {stats_series['std']:.3f} Mb")
print(f"    Min              : {stats_series['min']:.3f} Mb")
print(f"    Max              : {stats_series['max']:.3f} Mb")
print(f"    Q1 (25th pct)    : {stats_series['25%']:.3f} Mb")
print(f"    Q3 (75th pct)    : {stats_series['75%']:.3f} Mb")
print(f"    IQR              : {iqr:.3f} Mb")
print(f"    Skewness         : {skewness:.3f}")
print(f"    Kurtosis         : {kurtosis_val:.3f}")

# Clinical significance breakdown
cs_counts = df["ClinicalSignificance"].value_counts()
print("\n[3] Clinical Significance Breakdown")
print("-" * 45)
for sig, cnt in cs_counts.items():
    print(f"    {sig:<30}: {cnt}  ({cnt/len(df)*100:.1f}%)")

# Cytogenetic sub-band summary
cyto_counts = df["Cytogenetic"].value_counts()
print("\n[4] Cytogenetic Sub-band Summary (top 5)")
print("-" * 45)
for cyto, cnt in cyto_counts.head(5).items():
    print(f"    {cyto:<40}: {cnt}")

# Per-group length stats
print("\n[5] Mean Length by Clinical Significance (Mb)")
print("-" * 45)
group_stats = df.groupby("ClinicalSignificance")["LengthMb"].agg(
    ["count", "mean", "median", "std"]
).round(3)
print(group_stats.to_string())


# ──────────────────────────────────────────────────────────────────────────
# SECTION 4 ── REV 3 : GENE-LEVEL ENRICHMENT ANALYSIS (Objective 4)
# ──────────────────────────────────────────────────────────────────────────
print("\n" + "=" * 65)
print("  REVIEW 3 ANALYSES")
print("=" * 65)

# Gene frequency
all_genes = []
for g_list in df["Genes"]:
    all_genes.extend(g_list)
gene_freq = Counter(all_genes)

print("\n[6] Gene Frequency in 22q11 CNV Dataset")
print("-" * 45)
for gene, cnt in gene_freq.most_common(10):
    pct = cnt / len(df) * 100
    print(f"    {gene:<12}: {cnt}  ({pct:.1f}% of variants)")

# Focus genes: TBX1 and CRKL
tbx1_count = gene_freq.get("TBX1", 0)
crkl_count = gene_freq.get("CRKL", 0)

tbx1_only  = sum(1 for g in df["Genes"] if "TBX1" in g and "CRKL" not in g)
crkl_only  = sum(1 for g in df["Genes"] if "CRKL" in g and "TBX1" not in g)
both       = sum(1 for g in df["Genes"] if "TBX1" in g and "CRKL" in g)

print(f"\n[7] TBX1 / CRKL Co-occurrence Analysis  (n={len(df)})")
print("-" * 45)
print(f"    TBX1 present                  : {tbx1_count}  ({tbx1_count/len(df)*100:.1f}%)")
print(f"    CRKL present                  : {crkl_count}  ({crkl_count/len(df)*100:.1f}%)")
print(f"    Both TBX1 + CRKL co-duplicated: {both}  ({both/len(df)*100:.1f}%)")
print(f"    TBX1 only (no CRKL)           : {tbx1_only}")
print(f"    CRKL only (no TBX1)           : {crkl_only}")

# Mean length by gene group
df["GeneGroup"] = "Neither"
df.loc[df["Genes"].apply(lambda g: "TBX1" in g and "CRKL" in g), "GeneGroup"] = "TBX1 + CRKL"
df.loc[df["Genes"].apply(lambda g: "TBX1" in g and "CRKL" not in g), "GeneGroup"] = "TBX1 only"
df.loc[df["Genes"].apply(lambda g: "CRKL" in g and "TBX1" not in g), "GeneGroup"] = "CRKL only"

print("\n[8] Mean Duplication Length by Gene Group (Mb)")
print("-" * 45)
print(df.groupby("GeneGroup")["LengthMb"].agg(["count", "mean", "median", "std"]).round(3).to_string())

# Length–NumGenes correlation
r_val, p_val = stats.pearsonr(df["LengthMb"], df["NumGenes"])
print(f"\n[9] Correlation: Duplication Length (Mb) vs. Gene Count")
print(f"    Pearson r = {r_val:.4f}   p = {p_val:.4e}")
print(f"    Interpretation: {'Strong positive' if r_val > 0.7 else 'Moderate'} correlation"
      f" ({'significant' if p_val < 0.05 else 'not significant'})")


# ──────────────────────────────────────────────────────────────────────────
# SECTION 5 ── REV 3 : EVIDENCE QUALITY ANALYSIS (Objective 5)
# ──────────────────────────────────────────────────────────────────────────
print("\n[10] Evidence Quality – Review Status Distribution")
print("-" * 45)
rev_counts = df["ReviewStatus"].value_counts()
for s, c in rev_counts.items():
    print(f"    {s:<45}: {c}  ({c/len(df)*100:.1f}%)")

print("\n[11] Review Status × Clinical Significance (Cross-tab)")
print("-" * 45)
print(pd.crosstab(df["ReviewStatus"], df["ClinicalSignificance"]).to_string())

print("\n[12] Length Stats by Cytogenetic Sub-band")
print("-" * 45)
print(df.groupby("CytoBand")["LengthMb"].agg(["count", "mean", "median", "std"]).round(3).to_string())


# ──────────────────────────────────────────────────────────────────────────
# SECTION 6 ── STATISTICAL TESTS
# ──────────────────────────────────────────────────────────────────────────
_, p_shapiro = stats.shapiro(df["LengthMb"])
print(f"\n[13] Shapiro-Wilk normality test p-value: {p_shapiro:.4f}")
print(f"     {'Normal' if p_shapiro > 0.05 else 'Non-normal'} distribution (alpha=0.05)")

path_lengths = df[df["ClinicalSignificance"] == "Pathogenic"]["LengthMb"]
vus_lengths  = df[df["ClinicalSignificance"] == "Uncertain significance"]["LengthMb"]
if len(vus_lengths) > 1:
    t_stat, t_p = stats.ttest_ind(path_lengths, vus_lengths)
    print(f"\n[14] Independent t-test: Pathogenic vs VUS duplication lengths")
    print(f"     t-statistic : {t_stat:.3f}")
    print(f"     p-value     : {t_p:.4f}")
    print(f"     Result      : {'Significant difference' if t_p < 0.05 else 'No significant difference'} (alpha=0.05)")

Q1, Q3 = df["LengthMb"].quantile([0.25, 0.75])
upper_fence = Q3 + 1.5 * (Q3 - Q1)
outliers = df[df["LengthMb"] > upper_fence]
print(f"\n[15] Outlier detection (>1.5×IQR above Q3: >{upper_fence:.2f} Mb)")
print(f"     Number of outlier variants: {len(outliers)}")
if len(outliers):
    print(outliers[["AlleleID", "LengthMb", "ClinicalSignificance", "CytoBand"]].to_string(index=False))


# ──────────────────────────────────────────────────────────────────────────
# SECTION 7 ── VISUALISATIONS (6 Figures)
# ──────────────────────────────────────────────────────────────────────────
PALETTE = {
    "Pathogenic"            : "#e74c3c",
    "Uncertain significance": "#3498db",
    "Likely pathogenic"     : "#e67e22",
    "Other"                 : "#95a5a6",
}
sns.set_theme(style="whitegrid", font_scale=1.05)


# ── Figure 1 : Histogram + Boxplot of Duplication Lengths ─────────────────
fig, axes = plt.subplots(1, 2, figsize=(13, 5))
fig.suptitle("Distribution of Copy Number Gain Lengths – 22q11 (GRCh38)",
             fontsize=13, fontweight="bold", y=1.02)

axes[0].hist(df["LengthMb"], bins=14, color="#2980b9",
             edgecolor="white", linewidth=0.8, alpha=0.88)
axes[0].axvline(df["LengthMb"].mean(), color="#e74c3c", linestyle="--",
                linewidth=1.8, label=f"Mean: {df['LengthMb'].mean():.2f} Mb")
axes[0].axvline(df["LengthMb"].median(), color="#27ae60", linestyle="-.",
                linewidth=1.8, label=f"Median: {df['LengthMb'].median():.2f} Mb")
axes[0].set_xlabel("Duplication Length (Mb)", fontsize=11)
axes[0].set_ylabel("Number of Variants", fontsize=11)
axes[0].set_title("Histogram of Duplication Lengths", fontsize=11)
axes[0].legend(fontsize=9)

axes[1].boxplot(df["LengthMb"], vert=True, patch_artist=True, widths=0.5,
                boxprops=dict(facecolor="#aed6f1", color="#2980b9"),
                medianprops=dict(color="#e74c3c", linewidth=2.2),
                whiskerprops=dict(color="#2980b9", linewidth=1.5),
                capprops=dict(color="#2980b9", linewidth=1.5),
                flierprops=dict(marker="o", color="#e74c3c", markersize=6, alpha=0.7))
axes[1].set_ylabel("Duplication Length (Mb)", fontsize=11)
axes[1].set_title("Boxplot of Duplication Lengths", fontsize=11)
axes[1].set_xticks([1])
axes[1].set_xticklabels(["22q11 CNVs"])
axes[1].annotate(f"IQR: {iqr:.2f} Mb",
                 xy=(1.22, df['LengthMb'].quantile(0.5)), fontsize=9, color="#555555")
plt.tight_layout()
plt.savefig("fig1_length_distribution.png", dpi=150, bbox_inches="tight")
plt.show()
print("\n[Fig 1] Saved → fig1_length_distribution.png")


# ── Figure 2 : Clinical Significance Bar Chart ────────────────────────────
fig, ax = plt.subplots(figsize=(8, 5))
colors = [PALETTE.get(s, "#95a5a6") for s in cs_counts.index]
bars = ax.bar(cs_counts.index, cs_counts.values,
              color=colors, edgecolor="white", linewidth=0.8, width=0.55)
ax.set_xlabel("Clinical Significance", fontsize=11)
ax.set_ylabel("Number of Variants", fontsize=11)
ax.set_title("Clinical Significance of 22q11 Copy Number Gains (GRCh38)",
             fontsize=12, fontweight="bold")
for bar, val in zip(bars, cs_counts.values):
    ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.4,
            f"{val}\n({val/len(df)*100:.1f}%)", ha="center", fontsize=10, color="#333333")
ax.set_ylim(0, cs_counts.max() * 1.18)
ax.tick_params(axis="x", labelsize=10)
plt.tight_layout()
plt.savefig("fig2_clinical_significance.png", dpi=150, bbox_inches="tight")
plt.show()
print("[Fig 2] Saved → fig2_clinical_significance.png")


# ── Figure 3 : Cytogenetic Sub-band Frequency ────────────────────────────
band_counts = df["CytoBand"].value_counts()
fig, ax = plt.subplots(figsize=(8, 5))
ax.bar(band_counts.index, band_counts.values,
       color=["#1abc9c", "#e67e22"], edgecolor="white", linewidth=0.8, width=0.45)
ax.set_xlabel("Cytogenetic Sub-band", fontsize=11)
ax.set_ylabel("Number of Variants", fontsize=11)
ax.set_title("Variant Frequency by Cytogenetic Sub-band (22q11)",
             fontsize=12, fontweight="bold")
for i, (band, cnt) in enumerate(band_counts.items()):
    ax.text(i, cnt + 0.5, f"{cnt}  ({cnt/len(df)*100:.1f}%)",
            ha="center", fontsize=11, color="#333333")
ax.set_ylim(0, band_counts.max() * 1.15)
plt.tight_layout()
plt.savefig("fig3_cytogenetic_bands.png", dpi=150, bbox_inches="tight")
plt.show()
print("[Fig 3] Saved → fig3_cytogenetic_bands.png")


# ── Figure 4 : Scatter – Genomic Start vs. Duplication Length ─────────────
fig, ax = plt.subplots(figsize=(11, 5.5))
for sig, grp in df.groupby("ClinicalSignificance"):
    ax.scatter(grp["Start"] / 1e6, grp["LengthMb"],
               label=sig, color=PALETTE.get(sig, "#95a5a6"),
               alpha=0.78, s=65, edgecolors="white", linewidths=0.5)
ax.axvline(18.34, color="#7f8c8d", linestyle=":", linewidth=1.4, alpha=0.8)
ax.text(18.38, df["LengthMb"].max() * 0.96,
        "Canonical\nBreakpoint\n(~18.34 Mb)", fontsize=8, color="#7f8c8d")
ax.set_xlabel("Genomic Start Position (Mb, GRCh38 Chr22)", fontsize=11)
ax.set_ylabel("Duplication Length (Mb)", fontsize=11)
ax.set_title("Genomic Start vs. Duplication Length – Coloured by Clinical Significance",
             fontsize=12, fontweight="bold")
ax.legend(title="Clinical Significance", fontsize=9, title_fontsize=9)
plt.tight_layout()
plt.savefig("fig4_scatter_start_vs_length.png", dpi=150, bbox_inches="tight")
plt.show()
print("[Fig 4] Saved → fig4_scatter_start_vs_length.png")


# ── Figure 5 : Gene Group – Duplication Length Box Plot (NEW – Rev 3) ─────
fig, ax = plt.subplots(figsize=(9, 5))
order = ["TBX1 + CRKL", "TBX1 only", "CRKL only", "Neither"]
data_by_group = [df[df["GeneGroup"] == g]["LengthMb"].values for g in order]
bp = ax.boxplot(data_by_group, labels=order, patch_artist=True,
                boxprops=dict(facecolor="#d5eaf7"),
                medianprops=dict(color="#e74c3c", linewidth=2),
                flierprops=dict(marker="o", color="#e74c3c", markersize=5, alpha=0.7))
colors_bp = ["#2980b9", "#1abc9c", "#e67e22", "#95a5a6"]
for patch, color in zip(bp["boxes"], colors_bp):
    patch.set_facecolor(color)
    patch.set_alpha(0.7)
ax.set_xlabel("Gene Group", fontsize=11)
ax.set_ylabel("Duplication Length (Mb)", fontsize=11)
ax.set_title("Duplication Length by TBX1/CRKL Gene Presence (Rev 3)",
             fontsize=12, fontweight="bold")
plt.tight_layout()
plt.savefig("fig5_gene_group_length.png", dpi=150, bbox_inches="tight")
plt.show()
print("[Fig 5] Saved → fig5_gene_group_length.png")


# ── Figure 6 : Review Status Evidence Quality (NEW – Rev 3) ───────────────
fig, axes = plt.subplots(1, 2, figsize=(13, 5))
fig.suptitle("Evidence Quality & Variant Confidence – 22q11 CNVs (Rev 3)",
             fontsize=13, fontweight="bold", y=1.02)

# Left: Review status pie
rev_counts_plot = df["ReviewStatus"].value_counts()
axes[0].pie(
    rev_counts_plot.values,
    labels=[s.replace(" criteria provided", "\ncriteria provided") for s in rev_counts_plot.index],
    autopct="%1.1f%%",
    colors=["#2ecc71", "#e74c3c"],
    startangle=90,
    textprops={"fontsize": 10},
)
axes[0].set_title("Review Status Distribution", fontsize=11)

# Right: Stacked bar – Review Status × ClinSig
ct = pd.crosstab(df["ReviewStatus"], df["ClinicalSignificance"])
ct.plot(kind="bar", ax=axes[1], color=["#e74c3c", "#3498db"],
        edgecolor="white", linewidth=0.7, width=0.55)
axes[1].set_xlabel("Review Status", fontsize=10)
axes[1].set_ylabel("Number of Variants", fontsize=11)
axes[1].set_title("Review Status × Clinical Significance", fontsize=11)
axes[1].tick_params(axis="x", rotation=15, labelsize=9)
axes[1].legend(title="Clinical Significance", fontsize=9, title_fontsize=9)

plt.tight_layout()
plt.savefig("fig6_evidence_quality.png", dpi=150, bbox_inches="tight")
plt.show()
print("[Fig 6] Saved → fig6_evidence_quality.png")


# ──────────────────────────────────────────────────────────────────────────
# DONE
# ──────────────────────────────────────────────────────────────────────────
print("\n" + "=" * 65)
print("  Analysis complete.  6 figures saved in the current folder.")
print("=" * 65)
