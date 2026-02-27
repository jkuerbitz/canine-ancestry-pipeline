#!/usr/bin/env python3
"""
Zoomed PCA Neighborhood Plot for Bub
======================================
Plots only breeds within 2x Bub's distance to the nearest centroid,
labels breed centroids, shows the weighted GSD-AMST midpoint, and
always includes Bub's Embark-reported breeds.

Two subplots: PC1 vs PC2 and PC1 vs PC3.
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

# ── Paths ─────────────────────────────────────────────────────────────────
PCA_DIR = Path("/home/jeff/gdrive/Bub_DNA/results/pca")
EIGENVEC = PCA_DIR / "pca.eigenvec"
EIGENVAL = PCA_DIR / "pca.eigenval"
OUT_PNG = PCA_DIR / "pca_zoomed_neighborhood.png"

BUB_PATTERN = "31220412002563"

# ── Load data ─────────────────────────────────────────────────────────────
pc_cols = [f"PC{i}" for i in range(1, 21)]
col_names = ["FID", "IID"] + pc_cols
evec = pd.read_csv(EIGENVEC, sep=r"\s+", header=None, names=col_names)

eigenvals = pd.read_csv(EIGENVAL, sep=r"\s+", header=None).iloc[:, 0].values
total_var = eigenvals.sum()
var_explained = eigenvals / total_var * 100

# ── Identify Bub vs. reference ───────────────────────────────────────────
bub_mask = evec["FID"].str.contains(BUB_PATTERN)
assert bub_mask.sum() == 1
bub = evec[bub_mask].iloc[0]
ref = evec[~bub_mask].copy()

# Breed labels (group WOLF-* into WOLF)
ref["breed_group"] = ref["FID"].apply(
    lambda x: "WOLF" if x.startswith("WOLF") else x
)

# ── Compute breed centroids (first 10 PCs) ───────────────────────────────
pc10 = [f"PC{i}" for i in range(1, 11)]
bub_pc10 = bub[pc10].values.astype(float)
centroids = ref.groupby("breed_group")[pc10].mean()

# Distance from Bub to each centroid
dists = np.sqrt(((centroids.values - bub_pc10) ** 2).sum(axis=1))
centroid_dists = pd.Series(dists, index=centroids.index).sort_values()

# ── Determine neighborhood: breeds within 2x nearest-centroid distance ──
nearest_dist = centroid_dists.iloc[0]
radius = 2.0 * nearest_dist

nearby_breeds = set(centroid_dists[centroid_dists <= radius].index.tolist())
print(f"Nearest breed centroid: {centroid_dists.index[0]} (dist={nearest_dist:.6f})")
print(f"Neighborhood radius: {radius:.6f} (2x nearest)")
print(f"Breeds within radius: {len(nearby_breeds)}")
for b in sorted(nearby_breeds):
    print(f"  {b:<20s}  dist={centroid_dists[b]:.6f}")

# Always include Bub's Embark breeds
embark_breeds = {"GSD", "AMST", "CHOW", "GOLD"}
forced_breeds = embark_breeds - nearby_breeds
if forced_breeds:
    print(f"\nForcing inclusion of Embark breeds outside radius: {forced_breeds}")
    for b in sorted(forced_breeds):
        if b in centroid_dists.index:
            print(f"  {b:<20s}  dist={centroid_dists[b]:.6f}")

plot_breeds = nearby_breeds | embark_breeds
# Also keep WOLF and STAF if they're interesting
for extra in ["STAF", "WOLF"]:
    if extra in centroid_dists.index:
        plot_breeds.add(extra)

# ── Weighted GSD-AMST midpoint ───────────────────────────────────────────
gsd_c = centroids.loc["GSD"].values
amst_c = centroids.loc["AMST"].values
weighted_mid = 0.533 * gsd_c + 0.407 * amst_c + 0.06 * bub_pc10

# ── Color scheme for specific breeds ─────────────────────────────────────
BREED_COLORS = {
    "GSD":  "blue",
    "AMST": "red",
    "STAF": "orange",
    "CHOW": "purple",
    "GOLD": "green",
    "WOLF": "brown",
}

# Assign colors: named breeds get fixed colors; others get from a colormap
other_breeds = sorted(plot_breeds - set(BREED_COLORS.keys()))
cmap = matplotlib.colormaps.get_cmap("tab20")
other_colors = {b: cmap(i / max(len(other_breeds), 1)) for i, b in enumerate(other_breeds)}

def get_color(breed):
    if breed in BREED_COLORS:
        return BREED_COLORS[breed]
    return other_colors.get(breed, "grey")

# ── Filter reference samples to only plot_breeds ─────────────────────────
ref_plot = ref[ref["breed_group"].isin(plot_breeds)].copy()
print(f"\nTotal samples to plot: {len(ref_plot)} from {len(plot_breeds)} breeds")

# ── Plotting function ────────────────────────────────────────────────────
def make_subplot(ax, pc_x, pc_y):
    """Create one panel of the zoomed PCA plot."""
    ix = int(pc_x.replace("PC", "")) - 1
    iy = int(pc_y.replace("PC", "")) - 1

    # Plot each breed
    for breed in sorted(plot_breeds):
        mask = ref_plot["breed_group"] == breed
        n = mask.sum()
        if n == 0:
            continue
        color = get_color(breed)
        alpha = 0.7 if breed in BREED_COLORS else 0.5
        size = 40 if breed in embark_breeds else 25
        ax.scatter(
            ref_plot.loc[mask, pc_x], ref_plot.loc[mask, pc_y],
            s=size, c=[color], alpha=alpha, edgecolors="none", zorder=2,
        )

    # Label centroids
    for breed in plot_breeds:
        if breed not in centroids.index:
            continue
        cx_val = centroids.loc[breed, pc_x]
        cy_val = centroids.loc[breed, pc_y]
        color = get_color(breed)
        fontsize = 9 if breed in embark_breeds or breed in BREED_COLORS else 7
        fontweight = "bold" if breed in embark_breeds else "normal"

        # Centroid marker (small X)
        ax.scatter(
            cx_val, cy_val,
            s=80, c=[color], marker="X", edgecolors="black",
            linewidths=0.4, zorder=3, alpha=0.9
        )
        ax.annotate(
            breed, (cx_val, cy_val),
            textcoords="offset points", xytext=(6, 6),
            fontsize=fontsize, fontweight=fontweight, color=color,
            alpha=0.9, zorder=3,
            bbox=dict(boxstyle="round,pad=0.15", facecolor="white",
                      edgecolor="none", alpha=0.7)
        )

    # Weighted midpoint: diamond marker
    mid_x = weighted_mid[ix] if pc_x == f"PC{ix+1}" else float(
        weighted_mid[int(pc_x.replace("PC",""))-1]
    )
    # Actually, let's index into the weighted_mid array properly
    # weighted_mid is indexed 0..9 corresponding to PC1..PC10
    mid_px = weighted_mid[int(pc_x.replace("PC",""))-1]
    mid_py = weighted_mid[int(pc_y.replace("PC",""))-1]

    ax.scatter(
        mid_px, mid_py,
        s=200, c="magenta", marker="D", edgecolors="black",
        linewidths=1.0, zorder=4, alpha=0.9,
        label="Weighted midpoint (53.3%G + 40.7%A)"
    )
    ax.annotate(
        "53.3% GSD\n40.7% AMST", (mid_px, mid_py),
        textcoords="offset points", xytext=(-60, -20),
        fontsize=8, fontweight="bold", color="magenta",
        arrowprops=dict(arrowstyle="->", color="magenta", lw=1.0),
        zorder=5,
        bbox=dict(boxstyle="round,pad=0.2", facecolor="white",
                  edgecolor="magenta", alpha=0.8)
    )

    # Dashed lines from Bub to GSD and AMST centroids
    for breed, color, pct in [("GSD", "blue", "53.3%"), ("AMST", "red", "40.7%")]:
        cx_val = centroids.loc[breed, pc_x]
        cy_val = centroids.loc[breed, pc_y]
        ax.plot(
            [float(bub[pc_x]), cx_val], [float(bub[pc_y]), cy_val],
            linestyle="--", color=color, alpha=0.35, linewidth=1.5, zorder=1
        )

    # Bub: large black star
    ax.scatter(
        float(bub[pc_x]), float(bub[pc_y]),
        s=400, c="black", marker="*", zorder=5,
    )
    ax.annotate(
        "Bub", (float(bub[pc_x]), float(bub[pc_y])),
        textcoords="offset points", xytext=(12, 12),
        fontsize=13, fontweight="bold", color="black",
        arrowprops=dict(arrowstyle="->", color="black", lw=1.5),
        zorder=6
    )

    ax.set_xlabel(f"{pc_x} ({var_explained[ix]:.1f}% variance)", fontsize=12)
    ax.set_ylabel(f"{pc_y} ({var_explained[iy]:.1f}% variance)", fontsize=12)
    ax.grid(True, alpha=0.2)

# ── Create figure with two subplots ──────────────────────────────────────
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(22, 10))

make_subplot(ax1, "PC1", "PC2")
ax1.set_title("PC1 vs PC2 (Zoomed to Bub's Neighborhood)", fontsize=13, fontweight="bold")

make_subplot(ax2, "PC1", "PC3")
ax2.set_title("PC1 vs PC3 (Zoomed to Bub's Neighborhood)", fontsize=13, fontweight="bold")

# ── Build a shared legend ─────────────────────────────────────────────────
from matplotlib.lines import Line2D
legend_elements = []

# Bub
legend_elements.append(
    Line2D([0], [0], marker="*", color="w", markerfacecolor="black",
           markersize=18, label="Bub (mixed breed)")
)
# Weighted midpoint
legend_elements.append(
    Line2D([0], [0], marker="D", color="w", markerfacecolor="magenta",
           markeredgecolor="black", markersize=10,
           label="Weighted midpoint (53.3% GSD + 40.7% AMST)")
)
# Key breeds
for breed in ["GSD", "AMST", "STAF", "CHOW", "GOLD", "WOLF"]:
    if breed in plot_breeds and breed in centroids.index:
        n = (ref["breed_group"] == breed).sum()
        legend_elements.append(
            Line2D([0], [0], marker="o", color="w",
                   markerfacecolor=BREED_COLORS[breed], markersize=8,
                   label=f"{breed} (n={n})")
        )
# Other nearby breeds
for breed in sorted(other_breeds):
    if breed in centroids.index:
        n = (ref["breed_group"] == breed).sum()
        legend_elements.append(
            Line2D([0], [0], marker="o", color="w",
                   markerfacecolor=get_color(breed), markersize=6,
                   label=f"{breed} (n={n})")
        )

fig.legend(
    handles=legend_elements,
    loc="lower center",
    ncol=min(len(legend_elements), 6),
    fontsize=8.5,
    framealpha=0.9,
    bbox_to_anchor=(0.5, -0.02),
    borderpad=0.8,
)

fig.suptitle(
    "Zoomed PCA: Bub's Breed Neighborhood",
    fontsize=16, fontweight="bold", y=1.01
)
fig.tight_layout(rect=[0, 0.06, 1, 0.98])
fig.savefig(OUT_PNG, dpi=150, bbox_inches="tight")
plt.close(fig)

print(f"\nSaved zoomed PCA plot to {OUT_PNG}")
print("Done.")
