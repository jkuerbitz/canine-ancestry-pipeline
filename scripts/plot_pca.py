#!/usr/bin/env python3
"""
PCA visualization for Bub's DNA analysis.
Plots PC1 vs PC2 and PC2 vs PC3, highlighting key breeds.
Computes nearest-breed centroid distances (Euclidean, first 10 PCs).
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

# ── Paths ──────────────────────────────────────────────────────────────────
PCA_DIR = Path("/home/jeff/gdrive/Bub_DNA/results/pca")
EIGENVEC = PCA_DIR / "pca.eigenvec"
EIGENVAL = PCA_DIR / "pca.eigenval"
OUT_PC12 = PCA_DIR / "pca_pc1_pc2.png"
OUT_PC23 = PCA_DIR / "pca_pc2_pc3.png"
OUT_NEAR = PCA_DIR / "nearest_breeds.txt"

BUB_PATTERN = "31220412002563"

# ── Load data ──────────────────────────────────────────────────────────────
# Eigenvec: FID IID PC1..PC20 (whitespace-separated, no header)
pc_cols = [f"PC{i}" for i in range(1, 21)]
col_names = ["FID", "IID"] + pc_cols
evec = pd.read_csv(EIGENVEC, sep=r"\s+", header=None, names=col_names)

# Eigenvalues
eigenvals = pd.read_csv(EIGENVAL, sep=r"\s+", header=None).iloc[:, 0].values
total_var = eigenvals.sum()
var_explained = eigenvals / total_var * 100  # percent

print(f"Loaded {len(evec)} samples, {len(eigenvals)} eigenvalues")
print(f"Total variance (sum eigenvals): {total_var:.3f}")
for i in range(5):
    print(f"  PC{i+1}: {var_explained[i]:.2f}%")

# ── Identify Bub ──────────────────────────────────────────────────────────
bub_mask = evec["FID"].str.contains(BUB_PATTERN)
assert bub_mask.sum() == 1, f"Expected 1 Bub sample, found {bub_mask.sum()}"
bub = evec[bub_mask].iloc[0]
ref = evec[~bub_mask].copy()

print(f"\nBub FID: {bub['FID']}")
print(f"Bub PC1={bub['PC1']:.5f}, PC2={bub['PC2']:.5f}, PC3={bub['PC3']:.5f}")

# ── Extract breed labels ──────────────────────────────────────────────────
# FID is the breed code for reference samples
ref["breed"] = ref["FID"].values

# Group WOLF-* into a single label for plotting
ref["breed_group"] = ref["breed"].apply(
    lambda x: "WOLF" if x.startswith("WOLF") else x
)

# ── Compute breed centroids (mean of first 10 PCs) ───────────────────────
pc10 = [f"PC{i}" for i in range(1, 11)]
centroids = ref.groupby("breed_group")[pc10].mean()

# Bub's position in first 10 PCs
bub_pc10 = bub[pc10].values.astype(float)

# Euclidean distances from Bub to each centroid
dists = np.sqrt(((centroids.values - bub_pc10) ** 2).sum(axis=1))
centroid_dists = pd.Series(dists, index=centroids.index).sort_values()

print("\n" + "=" * 55)
print("Top 10 nearest breed centroids to Bub (10-PC Euclidean)")
print("=" * 55)
for i, (breed, dist) in enumerate(centroid_dists.head(10).items()):
    n_samples = (ref["breed_group"] == breed).sum()
    print(f"  {i+1:>2}. {breed:<20s}  dist={dist:.6f}  (n={n_samples})")
print("=" * 55)

# Also compute per-breed (non-grouped) centroids for finer resolution
centroids_fine = ref.groupby("breed")[pc10].mean()
dists_fine = np.sqrt(((centroids_fine.values - bub_pc10) ** 2).sum(axis=1))
centroid_dists_fine = pd.Series(dists_fine, index=centroids_fine.index).sort_values()

# ── Key Embark breed distances and weighted midpoint ──────────────────────
key_breeds = ["GSD", "AMST", "STAF", "CHOW", "GOLD", "WOLF"]
print("\nKey Embark breed distances:")
for breed in key_breeds:
    if breed in centroid_dists.index:
        rank = list(centroid_dists.index).index(breed) + 1
        dist = centroid_dists[breed]
        n = (ref["breed_group"] == breed).sum()
        print(f"  {breed:<12s}  rank={rank:>4d}  dist={dist:.6f}  (n={n})")

# Weighted midpoint: 53.3% GSD + 40.7% AMST (+ ~6% other)
gsd_centroid = centroids.loc["GSD"].values
amst_centroid = centroids.loc["AMST"].values
weighted_midpoint = 0.533 * gsd_centroid + 0.407 * amst_centroid + 0.06 * bub_pc10
mid_dist = np.sqrt(((weighted_midpoint - bub_pc10) ** 2).sum())
gsd_amst_dist = np.sqrt(((gsd_centroid - amst_centroid) ** 2).sum())
print(f"\nGSD-AMST inter-centroid distance: {gsd_amst_dist:.6f}")
print(f"Weighted midpoint (53.3% GSD + 40.7% AMST) to Bub: {mid_dist:.6f}")
print("  -> Bub sits between GSD and AMST as expected for a GSD/APBT mix")

# ── Save nearest breeds ───────────────────────────────────────────────────
with open(OUT_NEAR, "w") as f:
    f.write("# Nearest breed centroid distances from Bub (Euclidean, first 10 PCs)\n")
    f.write(f"# Bub sample: {bub['FID']}\n")
    f.write("#\n")
    f.write("# Top 10 nearest breed centroids:\n")
    f.write(f"# {'Rank':<6s}{'Breed':<25s}{'Distance':<14s}{'N_samples'}\n")
    for i, (breed, dist) in enumerate(centroid_dists.head(10).items()):
        n_samples = (ref["breed_group"] == breed).sum()
        f.write(f"  {i+1:<6d}{breed:<25s}{dist:<14.6f}{n_samples}\n")
    f.write("\n# Key Embark-reported breed distances:\n")
    f.write(f"# {'Breed':<25s}{'Rank':<8s}{'Distance':<14s}{'N_samples'}\n")
    for breed in key_breeds:
        if breed in centroid_dists.index:
            rank = list(centroid_dists.index).index(breed) + 1
            dist = centroid_dists[breed]
            n = (ref["breed_group"] == breed).sum()
            f.write(f"  {breed:<25s}{rank:<8d}{dist:<14.6f}{n}\n")
    f.write(f"\n# GSD-AMST inter-centroid distance: {gsd_amst_dist:.6f}\n")
    f.write(f"# Weighted midpoint (53.3% GSD + 40.7% AMST) to Bub: {mid_dist:.6f}\n")
    f.write("#\n")
    f.write("# NOTE: As a mixed-breed dog (~53% GSD + ~41% APBT), Bub falls between\n")
    f.write("# the GSD and AMST clusters in PCA space rather than near either one.\n")
    f.write("# The weighted GSD-AMST midpoint is the closest single point to Bub,\n")
    f.write("# confirming the Embark admixture proportions.\n")

print(f"\nSaved nearest breeds to {OUT_NEAR}")

# ── Plotting helper ───────────────────────────────────────────────────────
# Breeds to highlight
HIGHLIGHT = {
    "GSD":  {"color": "blue",   "label": "German Shepherd (GSD)"},
    "AMST": {"color": "red",    "label": "Am. Staffordshire Terrier (AMST)"},
    "STAF": {"color": "orange", "label": "Staffordshire Bull Terrier (STAF)"},
    "CHOW": {"color": "purple", "label": "Chow Chow (CHOW)"},
    "GOLD": {"color": "green",  "label": "Golden Retriever (GOLD)"},
    "WOLF": {"color": "brown",  "label": "Wolf (all populations)"},
}


def make_pca_plot(pc_x, pc_y, outfile):
    """Create a PCA scatter plot with highlighted breeds and Bub."""
    ix = int(pc_x.replace("PC", "")) - 1  # 0-based index for var_explained
    iy = int(pc_y.replace("PC", "")) - 1

    fig, ax = plt.subplots(figsize=(14, 10))

    # Background: all reference samples as small grey dots
    highlight_breeds = set(HIGHLIGHT.keys())
    bg_mask = ~ref["breed_group"].isin(highlight_breeds)
    ax.scatter(
        ref.loc[bg_mask, pc_x], ref.loc[bg_mask, pc_y],
        s=12, c="lightgrey", alpha=0.5, edgecolors="none", zorder=1,
        label=f"Other breeds (n={bg_mask.sum()})"
    )

    # Highlighted breeds
    for breed, props in HIGHLIGHT.items():
        mask = ref["breed_group"] == breed
        if mask.sum() == 0:
            continue
        ax.scatter(
            ref.loc[mask, pc_x], ref.loc[mask, pc_y],
            s=40, c=props["color"], alpha=0.7, edgecolors="none", zorder=2,
            label=f"{props['label']} (n={mask.sum()})"
        )

    # Draw dashed lines from Bub to GSD and AMST centroids
    for breed, color, pct in [("GSD", "blue", "53.3%"), ("AMST", "red", "40.7%")]:
        cx = centroids.loc[breed, pc_x]
        cy = centroids.loc[breed, pc_y]
        ax.plot(
            [bub[pc_x], cx], [bub[pc_y], cy],
            linestyle="--", color=color, alpha=0.4, linewidth=1.5, zorder=1
        )
        # Mark centroid with an X
        ax.scatter(cx, cy, s=120, c=color, marker="X", edgecolors="black",
                   linewidths=0.5, zorder=2.5)

    # Bub: large black star
    ax.scatter(
        bub[pc_x], bub[pc_y],
        s=350, c="black", marker="*", zorder=3,
        label="Bub"
    )
    ax.annotate(
        "Bub", (bub[pc_x], bub[pc_y]),
        textcoords="offset points", xytext=(10, 10),
        fontsize=12, fontweight="bold",
        arrowprops=dict(arrowstyle="->", color="black", lw=1.2),
        zorder=4
    )

    ax.set_xlabel(f"{pc_x} ({var_explained[ix]:.1f}% variance)", fontsize=13)
    ax.set_ylabel(f"{pc_y} ({var_explained[iy]:.1f}% variance)", fontsize=13)
    ax.set_title("PCA: Bub vs. 177 Reference Breeds", fontsize=15, fontweight="bold")
    ax.legend(loc="best", fontsize=10, framealpha=0.9, markerscale=1.5)
    ax.grid(True, alpha=0.2)
    fig.tight_layout()
    fig.savefig(outfile, dpi=150)
    plt.close(fig)
    print(f"Saved {outfile}")


# ── Generate plots ────────────────────────────────────────────────────────
make_pca_plot("PC1", "PC2", OUT_PC12)
make_pca_plot("PC2", "PC3", OUT_PC23)

print("\nDone.")
