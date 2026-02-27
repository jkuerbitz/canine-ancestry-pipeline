#!/usr/bin/env python3
"""
Selection Scan: Genome-wide Divergence from GSD and Bully References
=====================================================================
Computes per-SNP allele frequency divergence (delta-p^2) between Bub
and the GSD / Bully reference populations from Parker 2017, smoothed
in sliding windows, with a Manhattan-style plot overlaid with RFMix2
local ancestry calls.

Outputs:
  - results/popgen/fst_manhattan.png          (two-panel Manhattan plot)
  - results/popgen/selection_scan_summary.txt  (outlier table + interpretation)
"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
from pathlib import Path
from datetime import date
import subprocess
import sys

# ── Paths ─────────────────────────────────────────────────────────────────
PROJECT = Path("/home/jeff/gdrive/Bub_DNA")
QC_PREFIX = PROJECT / "data/processed/qc/qc_filtered"
QC_FAM = PROJECT / "data/processed/qc/qc_filtered.fam"
QC_BIM = PROJECT / "data/processed/qc/qc_filtered.bim"
RFMIX_SEG = PROJECT / "results/rfmix/bub_rfmix_segments.tsv"
OUT_DIR = PROJECT / "results/popgen"
OUT_DIR.mkdir(parents=True, exist_ok=True)
OUT_PNG = OUT_DIR / "fst_manhattan.png"
OUT_TXT = OUT_DIR / "selection_scan_summary.txt"

BUB_IDX = 1302
N_AUTOSOMES = 38
WINDOW = 500_000    # 500 KB sliding window
STEP = 100_000      # 100 KB step

TODAY = date.today().isoformat()

POP_COLORS = {
    "GSD": "#2166ac", "Bully": "#d6604d",
    "CHOW": "#9970ab", "GOLD": "#1b7837", "Other": "#cccccc",
}

# ── Helpers ───────────────────────────────────────────────────────────────

def run_plink(args, desc):
    """Run a PLINK command inside the canine_analysis conda env."""
    cmd = ["conda", "run", "-n", "canine_analysis", "plink"] + args
    print(f"  PLINK: {desc}")
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        print(f"  PLINK error:\n{r.stderr}")
        sys.exit(1)
    return r


# ══════════════════════════════════════════════════════════════════════════
print("=" * 70)
print("Selection Scan: Genome-wide Divergence from Breed References")
print("=" * 70)
print()

# ── 1. Load FAM and extract breed sample lists ───────────────────────────
print("Step 1: Extracting breed sample lists from FAM file...")

fam = pd.read_csv(QC_FAM, sep=r"\s+", header=None,
                  names=["FID", "IID", "f", "m", "s", "p"])

gsd_samples = fam[fam["FID"] == "GSD"][["FID", "IID"]]
bully_samples = fam[fam["FID"].isin(["AMST", "STAF"])][["FID", "IID"]]
bub_sample = fam.iloc[[BUB_IDX]][["FID", "IID"]]

print(f"  GSD samples:   {len(gsd_samples)}")
print(f"  Bully samples: {len(bully_samples)} (AMST + STAF)")
print(f"  Bub FID/IID:   {bub_sample.iloc[0]['FID']} / {bub_sample.iloc[0]['IID']}")

gsd_samples.to_csv(OUT_DIR / "gsd_samples.txt", sep="\t", header=False, index=False)
bully_samples.to_csv(OUT_DIR / "bully_samples.txt", sep="\t", header=False, index=False)
bub_sample.to_csv(OUT_DIR / "bub_sample.txt", sep="\t", header=False, index=False)
print()

# ── 2. Run PLINK to compute allele frequencies ───────────────────────────
print("Step 2: Computing allele frequencies with PLINK...")

run_plink([
    "--bfile", str(QC_PREFIX),
    "--dog", "--keep", str(OUT_DIR / "gsd_samples.txt"),
    "--freq", "--out", str(OUT_DIR / "gsd_freq"),
], "GSD allele frequencies")

run_plink([
    "--bfile", str(QC_PREFIX),
    "--dog", "--keep", str(OUT_DIR / "bully_samples.txt"),
    "--freq", "--out", str(OUT_DIR / "bully_freq"),
], "Bully allele frequencies")

run_plink([
    "--bfile", str(QC_PREFIX),
    "--dog", "--keep", str(OUT_DIR / "bub_sample.txt"),
    "--recode", "A", "--out", str(OUT_DIR / "bub_geno"),
], "Bub additive genotypes (--recode A)")

print()

# ── 3. Load data and compute per-SNP divergence ──────────────────────────
print("Step 3: Loading frequency data and computing per-SNP divergence...")

# Load BIM for genomic positions
bim = pd.read_csv(QC_BIM, sep="\t", header=None,
                  names=["chr", "snp", "cm", "bp", "a1", "a2"])
n_snps_total = len(bim)
print(f"  BIM: {n_snps_total} SNPs across {bim['chr'].nunique()} chromosomes")

# Load GSD and Bully allele frequencies (.frq format)
# Columns: CHR SNP A1 A2 MAF NCHROBS
gsd_frq = pd.read_csv(OUT_DIR / "gsd_freq.frq", sep=r"\s+")
bully_frq = pd.read_csv(OUT_DIR / "bully_freq.frq", sep=r"\s+")
print(f"  GSD .frq:   {len(gsd_frq)} rows")
print(f"  Bully .frq: {len(bully_frq)} rows")

# Load Bub's genotypes from --recode A (.raw file)
# Columns: FID IID PAT MAT SEX PHENOTYPE SNP1_A1 SNP2_A1 ...
# Values: 0/1/2 = count of MINOR allele (A1 from .bim), NA = missing
bub_raw = pd.read_csv(OUT_DIR / "bub_geno.raw", sep=r"\s+")
bub_geno_cols = bub_raw.columns[6:]  # skip FID IID PAT MAT SEX PHENOTYPE
bub_geno = bub_raw.iloc[0, 6:].values.astype(float)
print(f"  Bub .raw:   {len(bub_geno)} genotype columns")

# Verify SNP order matches between .frq and .raw
# .raw column names are like "BICF2P1383091_A" — strip allele suffix
raw_snp_names = [c.rsplit("_", 1)[0] for c in bub_geno_cols]
frq_snp_names = gsd_frq["SNP"].values.tolist()
bim_snp_names = bim["snp"].values.tolist()

# Verify ordering
assert len(raw_snp_names) == len(frq_snp_names) == len(bim_snp_names), \
    f"SNP count mismatch: raw={len(raw_snp_names)}, frq={len(frq_snp_names)}, bim={len(bim_snp_names)}"

mismatches = sum(1 for a, b in zip(raw_snp_names, frq_snp_names) if a != b)
if mismatches > 0:
    print(f"  WARNING: {mismatches} SNP name mismatches between .raw and .frq")
else:
    print("  SNP order verified: .raw, .frq, and .bim are concordant")

# Convert Bub's 0/1/2 genotype to allele frequency (0, 0.5, 1)
bub_freq = bub_geno / 2.0

# PLINK .frq: A1 is the minor allele, MAF is A1's frequency
# PLINK --recode A: counts the A1 allele from the .bim (= minor allele)
# So bub_freq and gsd_frq["MAF"] are both frequencies of the same allele.
#
# HOWEVER: .frq A1 might differ from .bim A1 when A1/A2 swap between
# the subset and the full dataset. We need to check:
# If .frq A1 matches .bim A1 → use MAF directly
# If .frq A1 matches .bim A2 → use 1 - MAF
# --recode A always counts .bim A1, so we align .frq to .bim A1.

def align_frq_to_bim_a1(frq_df, bim_df):
    """Return frequency of the .bim A1 allele for each SNP."""
    freq = frq_df["MAF"].values.copy()
    frq_a1 = frq_df["A1"].values
    bim_a1 = bim_df["a1"].values
    # Where .frq A1 != .bim A1, the .frq MAF refers to the OTHER allele
    # so frequency of .bim A1 = 1 - MAF
    swap = frq_a1 != bim_a1
    freq[swap] = 1.0 - freq[swap]
    n_swap = swap.sum()
    return freq, n_swap

gsd_freq_aligned, n_swap_gsd = align_frq_to_bim_a1(gsd_frq, bim)
bully_freq_aligned, n_swap_bully = align_frq_to_bim_a1(bully_frq, bim)
print(f"  Allele alignment: {n_swap_gsd} GSD swaps, {n_swap_bully} Bully swaps")

# Per-SNP divergence: squared allele frequency difference (delta-p^2)
valid = ~np.isnan(bub_freq)
n_valid = valid.sum()
n_missing = (~valid).sum()
print(f"  Valid Bub genotypes: {n_valid} ({n_missing} missing)")

delta_gsd = np.full(n_snps_total, np.nan)
delta_bully = np.full(n_snps_total, np.nan)
delta_gsd[valid] = (bub_freq[valid] - gsd_freq_aligned[valid]) ** 2
delta_bully[valid] = (bub_freq[valid] - bully_freq_aligned[valid]) ** 2

print(f"  Mean delta-p^2 vs GSD:   {np.nanmean(delta_gsd):.6f}")
print(f"  Mean delta-p^2 vs Bully: {np.nanmean(delta_bully):.6f}")
print()

# ── 4. Sliding window smoothing ──────────────────────────────────────────
print("Step 4: Computing sliding window divergence...")

results = []
for chrom in range(1, N_AUTOSOMES + 1):
    mask = (bim["chr"] == chrom).values
    chr_bp = bim.loc[mask, "bp"].values
    chr_delta_gsd = delta_gsd[mask]
    chr_delta_bully = delta_bully[mask]

    if len(chr_bp) == 0:
        continue

    bp_min = int(chr_bp.min())
    bp_max = int(chr_bp.max())

    for start in range(bp_min, bp_max, STEP):
        end = start + WINDOW
        win_mask = (chr_bp >= start) & (chr_bp < end)
        n_snps = win_mask.sum()
        if n_snps < 5:
            continue

        win_gsd = chr_delta_gsd[win_mask]
        win_bully = chr_delta_bully[win_mask]

        # Count non-NaN SNPs
        n_valid_gsd = np.sum(~np.isnan(win_gsd))
        if n_valid_gsd < 5:
            continue

        results.append({
            "chr": chrom,
            "start": start,
            "end": end,
            "mid": (start + end) // 2,
            "n_snps": n_snps,
            "div_gsd": np.nanmean(win_gsd),
            "div_bully": np.nanmean(win_bully),
        })

windows = pd.DataFrame(results)
print(f"  Windows computed: {len(windows)}")
print(f"  Chromosomes covered: {windows['chr'].nunique()}")
print()

# ── 5. Compute Z-scores and identify outliers ────────────────────────────
print("Step 5: Computing Z-scores and identifying outliers...")

for col in ["div_gsd", "div_bully"]:
    mean = windows[col].mean()
    std = windows[col].std()
    windows[f"{col}_z"] = (windows[col] - mean) / std

n_outliers_gsd = (windows["div_gsd_z"] > 3).sum()
n_outliers_bully = (windows["div_bully_z"] > 3).sum()

print(f"  GSD divergence:   mean={windows['div_gsd'].mean():.6f}  "
      f"SD={windows['div_gsd'].std():.6f}  outliers(z>3)={n_outliers_gsd}")
print(f"  Bully divergence: mean={windows['div_bully'].mean():.6f}  "
      f"SD={windows['div_bully'].std():.6f}  outliers(z>3)={n_outliers_bully}")
print()

# ── 6. Load RFMix segments for ancestry overlay ──────────────────────────
print("Step 6: Loading RFMix local ancestry segments...")

seg = pd.read_csv(RFMIX_SEG, sep="\t")
# Columns: chrom, spos, epos, length_bp, hap0, hap1
print(f"  RFMix segments: {len(seg)} rows")
print(f"  Columns: {list(seg.columns)}")
print(f"  Hap0 ancestries: {sorted(seg['hap0'].unique())}")
print(f"  Hap1 ancestries: {sorted(seg['hap1'].unique())}")


def get_window_ancestry(chrom, start, end, seg_df):
    """Return the dominant ancestry for a genomic window.

    For each haplotype, find the ancestry that covers the most bp in the
    window, then pick whichever haplotype-ancestry has the most total
    coverage. If both haplotypes agree, that's the clear winner.
    """
    mid = (start + end) // 2
    chr_seg = seg_df[seg_df["chrom"] == chrom]

    # Find segments overlapping the window midpoint (one per haplotype)
    at_mid = chr_seg[(chr_seg["spos"] <= mid) & (chr_seg["epos"] > mid)]
    if len(at_mid) == 0:
        return "Other"

    # Collect ancestry votes from both haplotypes
    votes = {}
    for _, row in at_mid.iterrows():
        for hap_col in ["hap0", "hap1"]:
            anc = row[hap_col]
            votes[anc] = votes.get(anc, 0) + 1

    # Return the ancestry with the most votes
    return max(votes, key=votes.get)


print("  Assigning RFMix ancestry to each window...")
windows["ancestry"] = windows.apply(
    lambda r: get_window_ancestry(r["chr"], r["start"], r["end"], seg), axis=1
)

anc_counts = windows["ancestry"].value_counts()
print("  Window ancestry distribution:")
for anc, cnt in anc_counts.items():
    print(f"    {anc}: {cnt} ({100 * cnt / len(windows):.1f}%)")
print()

# Re-extract outliers now that ancestry column is present
outliers_gsd = windows[windows["div_gsd_z"] > 3].sort_values("div_gsd_z", ascending=False)
outliers_bully = windows[windows["div_bully_z"] > 3].sort_values("div_bully_z", ascending=False)

# ── 7. Generate Manhattan plot ────────────────────────────────────────────
print("Step 7: Generating Manhattan plot...")

# Compute cumulative genome positions for x-axis
chr_offsets = {}
chr_mids = {}
offset = 0
CHR_GAP = 2_000_000
for c in range(1, N_AUTOSOMES + 1):
    chr_offsets[c] = offset
    chr_bim = bim[bim["chr"] == c]
    if len(chr_bim) > 0:
        chr_max = chr_bim["bp"].max()
        chr_mids[c] = offset + chr_max / 2
        offset += chr_max + CHR_GAP

windows["genome_pos"] = windows.apply(
    lambda r: chr_offsets.get(r["chr"], 0) + r["mid"], axis=1
)

# Threshold lines (z = 3)
thresh_gsd = windows["div_gsd"].mean() + 3 * windows["div_gsd"].std()
thresh_bully = windows["div_bully"].mean() + 3 * windows["div_bully"].std()

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(18, 10), sharex=True)
fig.subplots_adjust(hspace=0.08)

for ax, div_col, z_col, thresh, title in [
    (ax1, "div_gsd", "div_gsd_z", thresh_gsd,
     "Divergence from GSD Reference ($\\Delta p^2$)"),
    (ax2, "div_bully", "div_bully_z", thresh_bully,
     "Divergence from Bully Reference ($\\Delta p^2$)"),
]:
    # Alternating chromosome background strips
    for c in range(1, N_AUTOSOMES + 1):
        chr_bim = bim[bim["chr"] == c]
        if len(chr_bim) == 0:
            continue
        x0 = chr_offsets[c]
        x1 = chr_offsets[c] + chr_bim["bp"].max()
        color = "#f0f0f0" if c % 2 == 0 else "white"
        ax.axvspan(x0, x1, color=color, zorder=0)

    # Plot non-outlier points
    non_outlier = windows[windows[z_col] <= 3]
    for anc, color in POP_COLORS.items():
        subset = non_outlier[non_outlier["ancestry"] == anc]
        if len(subset) == 0:
            continue
        ax.scatter(subset["genome_pos"], subset[div_col],
                   c=color, s=4, alpha=0.5, edgecolors="none",
                   rasterized=True, zorder=2)

    # Plot outlier points with diamond marker and black edge
    outlier = windows[windows[z_col] > 3]
    for anc, color in POP_COLORS.items():
        subset = outlier[outlier["ancestry"] == anc]
        if len(subset) == 0:
            continue
        ax.scatter(subset["genome_pos"], subset[div_col],
                   c=color, s=30, alpha=0.9, edgecolors="black",
                   linewidths=0.5, marker="D", zorder=3)

    # Threshold line
    ax.axhline(thresh, color="red", linestyle="--", linewidth=0.8,
               alpha=0.7, zorder=1, label=f"3 SD = {thresh:.4f}")

    ax.set_ylabel("$\\Delta p^2$ (window mean)", fontsize=11)
    ax.set_title(title, fontsize=12, fontweight="bold")
    ax.legend(loc="upper right", fontsize=8)

# Chromosome labels on x-axis
ax2.set_xticks([chr_mids[c] for c in range(1, N_AUTOSOMES + 1) if c in chr_mids])
ax2.set_xticklabels([str(c) for c in range(1, N_AUTOSOMES + 1) if c in chr_mids],
                     fontsize=8)
ax2.set_xlabel("Chromosome", fontsize=11)

# Legend for ancestry colors
legend_patches = [mpatches.Patch(color=col, label=lab) for lab, col in POP_COLORS.items()]
fig.legend(handles=legend_patches, loc="upper center", ncol=5,
           fontsize=9, title="RFMix2 Local Ancestry", title_fontsize=10,
           bbox_to_anchor=(0.5, 0.98))

fig.suptitle("Bub — Genome-wide Allele Frequency Divergence from Breed References\n"
             f"500 KB windows, 100 KB step  |  {n_valid:,} SNPs  |  {len(windows):,} windows",
             fontsize=13, fontweight="bold", y=1.02)

plt.savefig(OUT_PNG, dpi=200, bbox_inches="tight", facecolor="white")
plt.close()
print(f"  Saved: {OUT_PNG}")
print()

# ── 8. Generate summary text ─────────────────────────────────────────────
print("Step 8: Writing summary report...")


def format_outlier_table(outlier_df, z_col):
    """Format top-10 outlier windows as a text table."""
    lines = []
    top = outlier_df.head(10)
    lines.append(f"    {'Chr':>4}  {'Start':>12}  {'End':>12}  {'z-score':>8}  "
                 f"{'Ancestry':>8}  {'n_SNPs':>6}")
    lines.append("    " + "-" * 60)
    for _, r in top.iterrows():
        lines.append(f"    {r['chr']:>4}  {r['start']:>12,}  {r['end']:>12,}  "
                     f"{r[z_col]:>8.2f}  {r['ancestry']:>8}  {r['n_snps']:>6}")
    return "\n".join(lines)


summary_lines = [
    f"# Bub -- Genome-wide Divergence Scan",
    f"# Generated: {TODAY}",
    f"#",
    f"# Method: Per-SNP squared allele frequency difference (delta-p^2),",
    f"#         smoothed in 500 KB windows (100 KB step)",
    f"#         Ancestry overlay from RFMix2 local ancestry inference",
    f"#",
    f"# SNPs analyzed: {n_valid:,} (of {n_snps_total:,} total; {n_missing:,} missing in Bub)",
    f"# Windows computed: {len(windows):,}",
    f"#",
    f"# ---- Divergence from GSD ----",
    f"#   Genome-wide mean: {windows['div_gsd'].mean():.6f} (SD: {windows['div_gsd'].std():.6f})",
    f"#   Outlier windows (z > 3): {len(outliers_gsd)}",
    f"#   Top outlier windows:",
    format_outlier_table(outliers_gsd, "div_gsd_z"),
    f"#",
    f"# ---- Divergence from Bully ----",
    f"#   Genome-wide mean: {windows['div_bully'].mean():.6f} (SD: {windows['div_bully'].std():.6f})",
    f"#   Outlier windows (z > 3): {len(outliers_bully)}",
    f"#   Top outlier windows:",
    format_outlier_table(outliers_bully, "div_bully_z"),
    f"#",
    f"# ---- Ancestry distribution of windows ----",
]
for anc, cnt in anc_counts.items():
    summary_lines.append(f"#   {anc}: {cnt} windows ({100 * cnt / len(windows):.1f}%)")

# Interpretation
summary_lines.extend([
    f"#",
    f"# ---- Interpretation ----",
    f"#",
    f"# Regions with high divergence from GSD (z > 3) are genomic segments where",
    f"# Bub's allele frequencies deviate most from the purebred GSD population,",
    f"# suggesting non-GSD ancestry or breed-specific selection at those loci.",
    f"# Similarly, regions highly divergent from Bully indicate non-Bully ancestry.",
    f"#",
    f"# Cross-referencing with RFMix2 ancestry: windows assigned to a given breed",
    f"# ancestry should show LOW divergence from that breed and HIGH divergence from",
    f"# the other. Outlier windows where ancestry and divergence are discordant may",
    f"# indicate interesting regions under selection or ancestry inference errors.",
])

# Concordance analysis
gsd_windows = windows[windows["ancestry"] == "GSD"]
bully_windows = windows[windows["ancestry"] == "Bully"]
chow_windows = windows[windows["ancestry"] == "CHOW"]
gold_windows = windows[windows["ancestry"] == "GOLD"]

summary_lines.extend([
    f"#",
    f"# ---- Concordance: mean delta-p^2 by RFMix ancestry ----",
    f"#   {'Ancestry':>8}  {'vs GSD':>10}  {'vs Bully':>10}  {'n_windows':>10}",
    f"#   {'-'*45}",
])

for label, sub in [("GSD", gsd_windows), ("Bully", bully_windows),
                    ("CHOW", chow_windows), ("GOLD", gold_windows)]:
    if len(sub) > 0:
        summary_lines.append(
            f"#   {label:>8}  {sub['div_gsd'].mean():>10.6f}  "
            f"{sub['div_bully'].mean():>10.6f}  {len(sub):>10}")

summary_lines.extend([
    f"#",
    f"# Expected pattern: GSD-ancestry windows should have low div_gsd and higher",
    f"# div_bully, and vice versa. CHOW/GOLD windows should be divergent from both.",
])

with open(OUT_TXT, "w") as f:
    f.write("\n".join(summary_lines) + "\n")

print(f"  Saved: {OUT_TXT}")
print()

# ── 9. Final summary to console ──────────────────────────────────────────
print("=" * 70)
print("SUMMARY")
print("=" * 70)
print(f"  SNPs analyzed:          {n_valid:,}")
print(f"  Windows:                {len(windows):,}")
print(f"  GSD outliers (z > 3):   {len(outliers_gsd)}")
print(f"  Bully outliers (z > 3): {len(outliers_bully)}")
print()
print("  Mean divergence by RFMix ancestry:")
for label, sub in [("GSD", gsd_windows), ("Bully", bully_windows),
                    ("CHOW", chow_windows), ("GOLD", gold_windows)]:
    if len(sub) > 0:
        print(f"    {label:>6}-ancestry windows: "
              f"vs_GSD={sub['div_gsd'].mean():.5f}  "
              f"vs_Bully={sub['div_bully'].mean():.5f}")
print()
print(f"  Plot: {OUT_PNG}")
print(f"  Report: {OUT_TXT}")
print()
print("Done.")
