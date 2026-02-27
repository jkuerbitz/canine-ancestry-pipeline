#!/usr/bin/env python3
"""
Wolf Haplotype Sharing: IBS-based Comparison of Bub vs Wolves
==============================================================
Computes mean IBS (identity by state) between Bub and the 7 wolf samples
in the Parker 2017 reference panel, compares with GSD and other breed
averages, and visualizes where Bub falls in the wolf-proximity distribution.

Outputs:
  - results/popgen/wolf_sharing_summary.txt
  - results/popgen/wolf_ibs_by_breed.png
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
OUT_DIR = PROJECT / "results/popgen"
OUT_DIR.mkdir(parents=True, exist_ok=True)
OUT_PNG = OUT_DIR / "wolf_ibs_by_breed.png"
OUT_TXT = OUT_DIR / "wolf_sharing_summary.txt"

BUB_IDX = 1302
BUB_PATTERN = "31220412002563"
N_AUTOSOMES = 38
TODAY = date.today().isoformat()

POP_COLORS = {
    "GSD": "#2166ac", "Bully": "#d6604d",
    "CHOW": "#9970ab", "GOLD": "#1b7837",
    "WOLF": "#333333", "BUB": "#ff7f00", "Other": "#cccccc",
}

# Known wolf-proximal breeds (from Parker et al. 2004, vonHoldt et al. 2010)
WOLF_PROXIMAL = {"BSJI", "CHOW", "AKIT", "SHIB", "SHAR", "AFGH", "HUSK", "SAMO"}

# Bully breed codes (proxy for APBT)
BULLY_CODES = {"AMST", "STAF"}


# ── Helpers ───────────────────────────────────────────────────────────────
def run_plink(args, desc="PLINK"):
    """Run PLINK via conda with --dog flag."""
    cmd = ["conda", "run", "-n", "canine_analysis", "plink", "--dog"] + args
    print(f"  [{desc}] {' '.join(cmd[-6:])}")
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        print(f"PLINK STDERR:\n{r.stderr}")
        sys.exit(1)
    return r


# ── 1. Load FAM ──────────────────────────────────────────────────────────
print("=" * 70)
print("WOLF HAPLOTYPE SHARING ANALYSIS")
print("=" * 70)

print("\n[1] Loading sample metadata...")
fam = pd.read_csv(QC_FAM, sep=r"\s+", header=None,
                  names=["FID", "IID", "f", "m", "s", "p"])
print(f"  {len(fam)} samples in QC-filtered dataset")

# Validate Bub
assert BUB_PATTERN in fam.iloc[BUB_IDX]["FID"], "Bub not at expected index!"
print(f"  Bub confirmed at index {BUB_IDX}: {fam.iloc[BUB_IDX]['FID']}")

# Tag breeds
fam["breed"] = fam["FID"].apply(
    lambda x: "BUB" if BUB_PATTERN in x
    else ("WOLF" if x.startswith("WOLF") else x)
)

wolf_mask = fam["breed"] == "WOLF"
wolf_indices = fam[wolf_mask].index.tolist()
wolf_names = fam.loc[wolf_indices, "FID"].values
print(f"  Found {len(wolf_indices)} wolf samples: {', '.join(wolf_names)}")


# ── 2. Find or compute IBS matrix ────────────────────────────────────────
print("\n[2] Loading IBS matrix...")

# Check known locations for pre-computed IBS matrix
IBS_FILE = None
IBS_ID_FILE = None

# Check /tmp first (where ibs_breed_ranking.py stored it)
if Path("/tmp/bub_dist.mibs").exists():
    IBS_FILE = Path("/tmp/bub_dist.mibs")
    IBS_ID_FILE = Path("/tmp/bub_dist.mibs.id")
    print(f"  Found existing IBS matrix: {IBS_FILE}")

# Check results directories
if IBS_FILE is None:
    for search_dir in [PROJECT / "results/summary", OUT_DIR]:
        candidates = list(search_dir.glob("*.mibs"))
        if candidates:
            IBS_FILE = candidates[0]
            IBS_ID_FILE = Path(str(IBS_FILE) + ".id")
            print(f"  Found existing IBS matrix: {IBS_FILE}")
            break

# Compute if needed
if IBS_FILE is None:
    print("  No existing IBS matrix found. Computing with PLINK...")
    run_plink([
        "--bfile", str(QC_PREFIX),
        "--distance", "1-ibs", "flat-missing",
        "--out", str(OUT_DIR / "ibs_matrix"),
    ], "IBS distance matrix")
    IBS_FILE = OUT_DIR / "ibs_matrix.mibs"
    IBS_ID_FILE = OUT_DIR / "ibs_matrix.mibs.id"
    print(f"  Computed IBS matrix: {IBS_FILE}")


# ── 3. Load full IBS matrix ──────────────────────────────────────────────
# The matrix is 1356x1356 (~14 MB), feasible to load in memory.
# We need all rows to compute per-breed wolf-IBS distributions.
print("  Loading full IBS matrix (this may take a moment)...")
ibs = np.loadtxt(IBS_FILE)
assert ibs.shape == (len(fam), len(fam)), \
    f"IBS shape mismatch: {ibs.shape} vs ({len(fam)}, {len(fam)})"
print(f"  Loaded {ibs.shape[0]}x{ibs.shape[1]} IBS matrix")

# Sanity: diagonal should be 1.0 (self-IBS)
assert abs(ibs[BUB_IDX, BUB_IDX] - 1.0) < 1e-6, \
    f"Bub self-IBS should be 1.0, got {ibs[BUB_IDX, BUB_IDX]}"


# ── 4. Compute wolf-IBS for every sample ─────────────────────────────────
print("\n[3] Computing wolf-IBS for all samples...")
wolf_ibs_cols = ibs[:, wolf_indices]   # N x 7
mean_wolf_ibs = np.mean(wolf_ibs_cols, axis=1)
fam["wolf_ibs"] = mean_wolf_ibs

# Bub's values
bub_wolf_ibs = fam.loc[BUB_IDX, "wolf_ibs"]
bub_per_wolf = ibs[BUB_IDX, wolf_indices]
print(f"  Bub's mean IBS to wolves: {bub_wolf_ibs:.6f}")
print(f"  Per-wolf IBS for Bub:")
for wname, wval in zip(wolf_names, bub_per_wolf):
    print(f"    {wname:<22s} {wval:.6f}")


# ── 5. Per-breed wolf proximity statistics ────────────────────────────────
print("\n[4] Per-breed wolf proximity...")
non_wolf_bub = fam[~wolf_mask & (fam["breed"] != "BUB")]
breed_wolf = non_wolf_bub.groupby("breed")["wolf_ibs"].agg(["mean", "std", "count"])
breed_wolf.columns = ["mean_ibs", "std_ibs", "count"]
breed_wolf = breed_wolf.sort_values("mean_ibs", ascending=False)

# Key breed stats
gsd_wolf = fam[fam["breed"] == "GSD"]["wolf_ibs"]
bully_wolf = fam[fam["breed"].isin(BULLY_CODES)]["wolf_ibs"]
chow_wolf = fam[fam["breed"] == "CHOW"]["wolf_ibs"]
gold_wolf = fam[fam["breed"] == "GOLD"]["wolf_ibs"]

# Bub's percentile within GSD distribution
bub_gsd_pctl = (gsd_wolf < bub_wolf_ibs).sum() / len(gsd_wolf) * 100

print(f"\n  Breed comparison (mean IBS to wolves):")
print(f"    Bub:       {bub_wolf_ibs:.6f}")
print(f"    GSD:       {gsd_wolf.mean():.6f} (+/- {gsd_wolf.std():.6f}, n={len(gsd_wolf)})")
print(f"    Bully:     {bully_wolf.mean():.6f} (+/- {bully_wolf.std():.6f}, n={len(bully_wolf)})")
print(f"    CHOW:      {chow_wolf.mean():.6f} (+/- {chow_wolf.std():.6f}, n={len(chow_wolf)})")
print(f"    GOLD:      {gold_wolf.mean():.6f} (+/- {gold_wolf.std():.6f}, n={len(gold_wolf)})")
print(f"\n  Bub's wolf-IBS percentile within GSD: {bub_gsd_pctl:.1f}%")

# GSD rank
gsd_rank = list(breed_wolf.index).index("GSD") + 1 if "GSD" in breed_wolf.index else "N/A"
print(f"  GSD rank among all breeds by wolf proximity: {gsd_rank}")

# Identify wolf-proximal breeds present in the dataset
wp_in_data = [b for b in WOLF_PROXIMAL if b in breed_wolf.index]
print(f"\n  Known wolf-proximal breeds in dataset: {', '.join(sorted(wp_in_data))}")
for b in sorted(wp_in_data):
    r = list(breed_wolf.index).index(b) + 1
    print(f"    {b:<8s}  rank={r:>3d}  mean_ibs={breed_wolf.loc[b, 'mean_ibs']:.6f}")


# ── 6. Top 15 breeds for summary ─────────────────────────────────────────
print(f"\n  Top 15 most wolf-proximal breeds:")
print(f"  {'Rank':<6s} {'Breed':<20s} {'Mean IBS':<12s} {'SD':<12s} {'n'}")
print(f"  {'-'*60}")
for rank, (breed, row) in enumerate(breed_wolf.head(15).iterrows(), 1):
    std_str = f"{row['std_ibs']:.6f}" if pd.notna(row['std_ibs']) else "N/A"
    print(f"  {rank:<6d} {breed:<20s} {row['mean_ibs']:<12.6f} {std_str:<12s} {int(row['count'])}")


# ── 7. Plot: two-panel figure ─────────────────────────────────────────────
print("\n[5] Generating wolf IBS visualization...")

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 8),
                                gridspec_kw={"width_ratios": [2, 1]})

# ── Left panel: Top 25 breeds by mean wolf-IBS (horizontal bar chart) ────
top25 = breed_wolf.head(25).iloc[::-1]  # reversed so top is at the top

bar_colors = []
for breed in top25.index:
    if breed == "GSD":
        bar_colors.append(POP_COLORS["GSD"])
    elif breed in BULLY_CODES:
        bar_colors.append(POP_COLORS["Bully"])
    elif breed == "CHOW":
        bar_colors.append(POP_COLORS["CHOW"])
    elif breed == "GOLD":
        bar_colors.append(POP_COLORS["GOLD"])
    elif breed in WOLF_PROXIMAL:
        bar_colors.append("#555555")
    else:
        bar_colors.append(POP_COLORS["Other"])

y_pos = np.arange(len(top25))
ax1.barh(
    y_pos, top25["mean_ibs"],
    xerr=top25["std_ibs"].fillna(0),
    color=bar_colors, edgecolor="grey", linewidth=0.5,
    capsize=2, error_kw={"linewidth": 0.7, "color": "grey"},
    height=0.7,
)

# Add sample counts
for i, (breed, row) in enumerate(top25.iterrows()):
    ax1.text(
        row["mean_ibs"] + 0.0004, i,
        f"n={int(row['count'])}",
        va="center", fontsize=6.5, color="grey",
    )

# Bub's marker: orange diamond spanning the plot
ax1.axvline(bub_wolf_ibs, color=POP_COLORS["BUB"], linestyle="--",
            linewidth=1.5, alpha=0.8, zorder=5)
ax1.scatter([bub_wolf_ibs], [len(top25) + 0.3], marker="v",
            color=POP_COLORS["BUB"], s=100, zorder=10, clip_on=False)
ax1.annotate(f"Bub ({bub_wolf_ibs:.4f})",
             xy=(bub_wolf_ibs, len(top25) + 0.3),
             xytext=(bub_wolf_ibs + 0.001, len(top25) + 0.3),
             fontsize=9, fontweight="bold", color=POP_COLORS["BUB"],
             va="center", clip_on=False)

ax1.set_yticks(y_pos)
ax1.set_yticklabels(top25.index, fontsize=8)
ax1.set_xlabel("Mean IBS to Wolves", fontsize=11)
ax1.set_title("Top 25 Breeds by Mean IBS to Wolves", fontsize=12, fontweight="bold")

# Zoom x-axis
xpad = 0.003
ax1.set_xlim(top25["mean_ibs"].min() - xpad,
             max(top25["mean_ibs"].max(), bub_wolf_ibs) + 0.005)
ax1.grid(axis="x", alpha=0.2)

# Legend
legend_patches = [
    mpatches.Patch(color=POP_COLORS["GSD"], label="GSD"),
    mpatches.Patch(color=POP_COLORS["Bully"], label="Bully (AMST/STAF)"),
    mpatches.Patch(color=POP_COLORS["CHOW"], label="Chow Chow"),
    mpatches.Patch(color=POP_COLORS["GOLD"], label="Golden Retriever"),
    mpatches.Patch(color="#555555", label="Known wolf-proximal"),
    mpatches.Patch(color=POP_COLORS["Other"], label="Other"),
    plt.Line2D([0], [0], color=POP_COLORS["BUB"], linestyle="--",
               linewidth=2, label="Bub"),
]
ax1.legend(handles=legend_patches, loc="lower right", fontsize=8,
           framealpha=0.9)


# ── Right panel: GSD wolf-IBS distribution + Bub ─────────────────────────
ax2.hist(gsd_wolf, bins=15, color=POP_COLORS["GSD"], alpha=0.6,
         edgecolor="white", linewidth=0.5, label="GSD individuals")

# GSD mean
gsd_mean = gsd_wolf.mean()
ax2.axvline(gsd_mean, color=POP_COLORS["GSD"], linestyle="--",
            linewidth=1.5, alpha=0.8, label=f"GSD mean ({gsd_mean:.4f})")

# Bub
ax2.axvline(bub_wolf_ibs, color=POP_COLORS["BUB"], linestyle="-",
            linewidth=2.5, label=f"Bub ({bub_wolf_ibs:.4f})")

# Percentile annotation
ymax = ax2.get_ylim()[1]
direction = "more" if bub_gsd_pctl > 50 else "less"
ax2.annotate(
    f"Bub: {bub_gsd_pctl:.0f}th percentile\namong GSDs",
    xy=(bub_wolf_ibs, ymax * 0.85),
    xytext=(bub_wolf_ibs + 0.001 * (1 if bub_gsd_pctl < 70 else -1),
            ymax * 0.85),
    fontsize=9, fontweight="bold", color=POP_COLORS["BUB"],
    ha="left" if bub_gsd_pctl < 70 else "right",
    bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=POP_COLORS["BUB"],
              alpha=0.9),
)

ax2.set_xlabel("Mean IBS to Wolves", fontsize=11)
ax2.set_ylabel("Count (GSD individuals)", fontsize=11)
ax2.set_title("Bub vs GSD Wolf-Proximity Distribution",
              fontsize=12, fontweight="bold")
ax2.legend(fontsize=8, loc="upper left", framealpha=0.9)
ax2.grid(axis="y", alpha=0.2)

fig.suptitle("Wolf Haplotype Sharing Analysis  --  Bub (GSD/APBT mix)",
             fontsize=14, fontweight="bold", y=0.98)
fig.tight_layout(rect=[0, 0, 1, 0.95])
fig.savefig(OUT_PNG, dpi=150, bbox_inches="tight")
plt.close(fig)
print(f"  Saved plot: {OUT_PNG}")


# ── 8. Summary text file ─────────────────────────────────────────────────
print("\n[6] Writing summary...")

with open(OUT_TXT, "w") as f:
    f.write(f"# Bub -- Wolf Haplotype Sharing Analysis\n")
    f.write(f"# Generated: {TODAY}\n")
    f.write(f"#\n")
    f.write(f"# Method: Mean IBS (identity by state) to 7 wolf samples\n")
    f.write(f"#         Computed from 143,122 QC-filtered SNPs\n")
    f.write(f"#\n")
    f.write(f"# Bub's mean IBS to wolves: {bub_wolf_ibs:.6f}\n")
    f.write(f"#\n")
    f.write(f"# Per-wolf IBS for Bub:\n")
    for wname, wval in sorted(zip(wolf_names, bub_per_wolf),
                               key=lambda x: x[0]):
        f.write(f"#   {wname:<22s} {wval:.6f}\n")
    f.write(f"#\n")
    f.write(f"# Breed Comparison:\n")
    f.write(f"#   Bub:           {bub_wolf_ibs:.6f}\n")
    f.write(f"#   GSD mean:      {gsd_wolf.mean():.6f} "
            f"(+/- {gsd_wolf.std():.6f}, n={len(gsd_wolf)})\n")
    f.write(f"#   Bully mean:    {bully_wolf.mean():.6f} "
            f"(+/- {bully_wolf.std():.6f}, n={len(bully_wolf)})  [AMST+STAF]\n")
    f.write(f"#   CHOW mean:     {chow_wolf.mean():.6f} "
            f"(+/- {chow_wolf.std():.6f}, n={len(chow_wolf)})\n")
    f.write(f"#   GOLD mean:     {gold_wolf.mean():.6f} "
            f"(+/- {gold_wolf.std():.6f}, n={len(gold_wolf)})\n")
    f.write(f"#\n")
    f.write(f"# Bub's wolf-IBS percentile within GSD: {bub_gsd_pctl:.1f}%\n")

    # Interpretation
    if bub_gsd_pctl > 50:
        interp_dir = "more"
    else:
        interp_dir = "less"

    f.write(f"# Interpretation: Bub is {interp_dir} wolf-proximal than the "
            f"average GSD ({bub_gsd_pctl:.0f}th percentile).\n")

    # Context: compare Bub to known wolf-proximal breeds
    chow_rank = list(breed_wolf.index).index("CHOW") + 1 if "CHOW" in breed_wolf.index else "N/A"
    f.write(f"# German Shepherds rank {gsd_rank} among {len(breed_wolf)} breeds "
            f"for wolf proximity.\n")
    f.write(f"# Chow Chows (a known basal/wolf-proximal breed) rank {chow_rank}.\n")
    f.write(f"# Bub's wolf-IBS ({bub_wolf_ibs:.4f}) reflects his mixed "
            f"GSD/Bully/Chow/Golden heritage.\n")

    # Check if Bub's value is consistent with a weighted average of his components
    # Rough expected: 0.533*GSD + 0.407*Bully + 0.06*avg(CHOW,GOLD)
    expected_ibs = (0.533 * gsd_wolf.mean()
                    + 0.407 * bully_wolf.mean()
                    + 0.03 * chow_wolf.mean()
                    + 0.03 * gold_wolf.mean())
    f.write(f"# Expected from Embark proportions (weighted breed means): "
            f"{expected_ibs:.6f}\n")
    f.write(f"# Observed - Expected: {bub_wolf_ibs - expected_ibs:+.6f}\n")

    f.write(f"#\n")
    f.write(f"# Top 15 most wolf-proximal breeds:\n")
    f.write(f"#   {'Rank':<6s} {'Breed':<20s} {'Mean IBS':<12s} "
            f"{'SD':<12s} {'n'}\n")
    for rank, (breed, row) in enumerate(breed_wolf.head(15).iterrows(), 1):
        std_str = f"{row['std_ibs']:.6f}" if pd.notna(row['std_ibs']) else "N/A"
        f.write(f"#   {rank:<6d} {breed:<20s} {row['mean_ibs']:<12.6f} "
                f"{std_str:<12s} {int(row['count'])}\n")

    f.write(f"#\n")
    f.write(f"# Bottom 5 least wolf-proximal breeds:\n")
    bottom5 = breed_wolf.tail(5)  # sorted descending, so these are ranks N-4..N
    n_breeds = len(breed_wolf)
    for i, (breed, row) in enumerate(bottom5.iterrows()):
        rank_num = n_breeds - 4 + i   # e.g. 166, 167, 168, 169, 170
        std_str = f"{row['std_ibs']:.6f}" if pd.notna(row['std_ibs']) else "N/A"
        f.write(f"#   {rank_num:<6d} {breed:<20s} {row['mean_ibs']:<12.6f} "
                f"{std_str:<12s} {int(row['count'])}\n")

print(f"  Saved summary: {OUT_TXT}")


# ── 9. Console summary ───────────────────────────────────────────────────
print("\n" + "=" * 70)
print("SUMMARY")
print("=" * 70)
print(f"  Bub's mean IBS to wolves: {bub_wolf_ibs:.6f}")
print(f"  GSD mean:                 {gsd_wolf.mean():.6f}")
print(f"  Bully mean:               {bully_wolf.mean():.6f}")
print(f"  CHOW mean:                {chow_wolf.mean():.6f}")
print(f"  GOLD mean:                {gold_wolf.mean():.6f}")
print(f"  Bub percentile in GSD:    {bub_gsd_pctl:.1f}%")
print(f"  GSD wolf-proximity rank:  {gsd_rank}/{len(breed_wolf)}")
print(f"  Expected (Embark wts):    {expected_ibs:.6f}")
print(f"  Observed - Expected:      {bub_wolf_ibs - expected_ibs:+.6f}")
print(f"\n  Outputs:")
print(f"    {OUT_PNG}")
print(f"    {OUT_TXT}")
print("\nDone.")
