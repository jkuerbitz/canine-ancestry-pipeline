#!/usr/bin/env python3
"""
IBS Breed Ranking for Bub
==========================
Loads the PLINK IBS distance matrix, extracts Bub's row (index 1302),
computes mean IBS similarity per breed, and ranks breeds by similarity.

Outputs:
  - Console: top 30 most similar breeds
  - results/summary/ibs_breed_ranking.png (horizontal bar chart)
  - results/summary/ibs_breed_ranking.txt (full ranked list)
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

# ── Paths ─────────────────────────────────────────────────────────────────
IBS_MATRIX = Path("/tmp/bub_dist.mibs")
IBS_IDS = Path("/tmp/bub_dist.mibs.id")
OUT_DIR = Path("/home/jeff/gdrive/Bub_DNA/results/summary")
OUT_DIR.mkdir(parents=True, exist_ok=True)
OUT_PNG = OUT_DIR / "ibs_breed_ranking.png"
OUT_TXT = OUT_DIR / "ibs_breed_ranking.txt"

BUB_IDX = 1302  # 0-indexed row in .fam / IBS matrix
BUB_PATTERN = "31220412002563"

# ── Load IBS IDs ─────────────────────────────────────────────────────────
ids = pd.read_csv(IBS_IDS, sep="\t", header=None, names=["FID", "IID"])
assert BUB_PATTERN in ids.iloc[BUB_IDX]["FID"], "Bub not at expected index!"
print(f"Loaded {len(ids)} sample IDs")
print(f"Bub at index {BUB_IDX}: {ids.iloc[BUB_IDX]['FID']}")

# ── Breed labels ─────────────────────────────────────────────────────────
ids["breed"] = ids["FID"].apply(
    lambda x: "BUB" if BUB_PATTERN in x
    else ("WOLF" if x.startswith("WOLF") else x)
)

# ── Load only Bub's row from the IBS matrix ──────────────────────────────
# The matrix is 1356 x 1356, tab-separated. We only need row 1302.
print(f"Reading Bub's row (index {BUB_IDX}) from IBS matrix...")

# Read the specific line (0-indexed line 1302)
with open(IBS_MATRIX, "r") as f:
    for i, line in enumerate(f):
        if i == BUB_IDX:
            bub_ibs = np.array(line.strip().split("\t"), dtype=np.float64)
            break

print(f"Bub's IBS row has {len(bub_ibs)} values")
assert len(bub_ibs) == len(ids), "Mismatch between IBS row length and ID count"
assert bub_ibs[BUB_IDX] == 1.0, f"Bub's self-IBS should be 1.0, got {bub_ibs[BUB_IDX]}"

# ── Exclude Bub from the comparisons ────────────────────────────────────
ref_mask = ids["breed"] != "BUB"
ref_ids = ids[ref_mask].copy()
ref_ibs = bub_ibs[ref_mask.values]

ref_ids["ibs_to_bub"] = ref_ibs

# ── Top 20 most similar individual dogs ──────────────────────────────────
top_individuals = ref_ids.nlargest(20, "ibs_to_bub")
print("\n" + "=" * 75)
print("TOP 20 MOST IBS-SIMILAR INDIVIDUAL DOGS TO BUB")
print("=" * 75)
print(f"{'Rank':<6s} {'Breed':<15s} {'IBS Similarity':<18s} {'FID'}")
print("-" * 75)
for rank, (idx, row) in enumerate(top_individuals.iterrows(), 1):
    print(f"{rank:<6d} {row['breed']:<15s} {row['ibs_to_bub']:<18.6f} {row['FID']}")

# ── Mean IBS similarity per breed ────────────────────────────────────────
breed_mean_ibs = ref_ids.groupby("breed")["ibs_to_bub"].agg(["mean", "std", "count"])
breed_mean_ibs.columns = ["mean_ibs", "std_ibs", "n_samples"]
breed_mean_ibs = breed_mean_ibs.sort_values("mean_ibs", ascending=False)

print("\n" + "=" * 75)
print("TOP 30 BREEDS BY MEAN IBS SIMILARITY TO BUB")
print("=" * 75)
print(f"{'Rank':<6s} {'Breed':<20s} {'Mean IBS':<14s} {'Std IBS':<14s} {'N samples'}")
print("-" * 75)
for rank, (breed, row) in enumerate(breed_mean_ibs.head(30).iterrows(), 1):
    std_str = f"{row['std_ibs']:.6f}" if pd.notna(row['std_ibs']) else "N/A"
    print(f"{rank:<6d} {breed:<20s} {row['mean_ibs']:<14.6f} {std_str:<14s} {int(row['n_samples'])}")

# ── Also show Embark-relevant breeds specifically ────────────────────────
print("\n" + "=" * 75)
print("EMBARK-RELEVANT BREEDS: IBS RANKING")
print("=" * 75)
key_breeds = ["GSD", "AMST", "STAF", "CHOW", "GOLD", "WOLF"]
for breed in key_breeds:
    if breed in breed_mean_ibs.index:
        row = breed_mean_ibs.loc[breed]
        rank = list(breed_mean_ibs.index).index(breed) + 1
        print(f"  {breed:<12s}  rank={rank:>4d}  mean_IBS={row['mean_ibs']:.6f}  (n={int(row['n_samples'])})")

# ── Save ranked list ─────────────────────────────────────────────────────
with open(OUT_TXT, "w") as f:
    f.write("# IBS Breed Ranking: Mean IBS similarity to Bub\n")
    f.write(f"# Bub sample: {ids.iloc[BUB_IDX]['FID']}\n")
    f.write(f"# IBS computed from {len(bub_ibs)} samples x 140,106 autosomal SNPs\n")
    f.write("#\n")
    f.write(f"# {'Rank':<6s} {'Breed':<20s} {'Mean_IBS':<14s} {'Std_IBS':<14s} {'N_samples'}\n")
    for rank, (breed, row) in enumerate(breed_mean_ibs.iterrows(), 1):
        std_str = f"{row['std_ibs']:.6f}" if pd.notna(row['std_ibs']) else "N/A"
        f.write(f"  {rank:<6d} {breed:<20s} {row['mean_ibs']:<14.6f} {std_str:<14s} {int(row['n_samples'])}\n")
    f.write("\n# Top 20 most similar individual dogs:\n")
    f.write(f"# {'Rank':<6s} {'Breed':<15s} {'IBS':<18s} {'FID'}\n")
    for rank, (idx, row) in enumerate(top_individuals.iterrows(), 1):
        f.write(f"  {rank:<6d} {row['breed']:<15s} {row['ibs_to_bub']:<18.6f} {row['FID']}\n")
print(f"\nSaved ranked list to {OUT_TXT}")

# ── Horizontal bar chart: top 30 breeds ──────────────────────────────────
top30 = breed_mean_ibs.head(30).iloc[::-1]  # reverse for horizontal bars (top at top)

fig, ax = plt.subplots(figsize=(12, 10))

colors = []
for breed in top30.index:
    if breed == "GSD":
        colors.append("blue")
    elif breed in ("AMST", "STAF"):
        colors.append("red")
    elif breed == "CHOW":
        colors.append("purple")
    elif breed == "GOLD":
        colors.append("green")
    elif breed.startswith("WOLF"):
        colors.append("brown")
    else:
        colors.append("steelblue")

bars = ax.barh(
    range(len(top30)), top30["mean_ibs"],
    xerr=top30["std_ibs"].fillna(0),
    color=colors, edgecolor="grey", linewidth=0.5,
    capsize=3, error_kw={"linewidth": 0.8, "color": "grey"}
)

# Add sample counts and IBS values
for i, (breed, row) in enumerate(top30.iterrows()):
    ax.text(
        row["mean_ibs"] + 0.0008, i,
        f"{row['mean_ibs']:.4f} (n={int(row['n_samples'])})",
        va="center", fontsize=7, color="grey"
    )

ax.set_yticks(range(len(top30)))
ax.set_yticklabels([f"{breed}" for breed in top30.index], fontsize=9)
ax.set_xlabel("Mean IBS Similarity to Bub", fontsize=12)
ax.set_title(
    "Top 30 Breeds by IBS Similarity to Bub\n(140K autosomal SNPs, PLINK --distance ibs)",
    fontsize=13, fontweight="bold"
)

# Zoom in on the relevant range to show meaningful variation
xmin = top30["mean_ibs"].min() - 0.005
xmax = top30["mean_ibs"].max() + 0.008
ax.set_xlim(xmin, xmax)

# Add a vertical line at the overall mean for context
overall_mean = ref_ids["ibs_to_bub"].mean()
ax.axvline(overall_mean, color="grey", linestyle="--", alpha=0.5, linewidth=1)
ax.text(
    overall_mean + 0.0003, len(top30) - 0.5,
    f"Overall mean: {overall_mean:.4f}",
    fontsize=8, color="grey", va="bottom"
)

# Color legend
from matplotlib.patches import Patch
legend_elements = [
    Patch(facecolor="blue", edgecolor="grey", label="GSD (German Shepherd)"),
    Patch(facecolor="red", edgecolor="grey", label="AMST/STAF (Staffordshires)"),
    Patch(facecolor="purple", edgecolor="grey", label="CHOW (Chow Chow)"),
    Patch(facecolor="green", edgecolor="grey", label="GOLD (Golden Retriever)"),
    Patch(facecolor="steelblue", edgecolor="grey", label="Other breeds"),
]
ax.legend(handles=legend_elements, loc="lower right", fontsize=9, framealpha=0.9)

ax.grid(axis="x", alpha=0.2)
fig.tight_layout()
fig.savefig(OUT_PNG, dpi=150)
plt.close(fig)
print(f"Saved bar chart to {OUT_PNG}")

# ── Final summary ────────────────────────────────────────────────────────
print("\n" + "=" * 75)
print("INTERPRETATION")
print("=" * 75)
gsd_rank = list(breed_mean_ibs.index).index("GSD") + 1 if "GSD" in breed_mean_ibs.index else "N/A"
amst_rank = list(breed_mean_ibs.index).index("AMST") + 1 if "AMST" in breed_mean_ibs.index else "N/A"
print(f"  GSD rank by mean IBS: {gsd_rank}")
print(f"  AMST rank by mean IBS: {amst_rank}")
print(f"  Total breeds ranked: {len(breed_mean_ibs)}")
print(f"  Overall mean IBS (all ref vs Bub): {overall_mean:.6f}")
if "GSD" in breed_mean_ibs.index:
    print(f"  GSD mean IBS: {breed_mean_ibs.loc['GSD', 'mean_ibs']:.6f}")
if "AMST" in breed_mean_ibs.index:
    print(f"  AMST mean IBS: {breed_mean_ibs.loc['AMST', 'mean_ibs']:.6f}")

print("\nDone.")
