#!/usr/bin/env python3
"""
Nearest Neighbors Analysis for Bub
====================================
Identifies Bub's nearest individual dogs (not centroids) in both PCA and UMAP
space. Answers: what breeds are the "grey dots" nearest to Bub?

Outputs:
  - Console: top 20 nearest neighbors in PCA and UMAP space
  - results/pca/umap_with_neighbors.png  (annotated UMAP)
  - results/pca/pca_with_neighbors.png   (annotated PCA PC1 vs PC2)
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
import umap

# ── Paths ─────────────────────────────────────────────────────────────────
PCA_DIR = Path("/home/jeff/gdrive/Bub_DNA/results/pca")
EIGENVEC = PCA_DIR / "pca.eigenvec"
EIGENVAL = PCA_DIR / "pca.eigenval"
OUT_UMAP = PCA_DIR / "umap_with_neighbors.png"
OUT_PCA = PCA_DIR / "pca_with_neighbors.png"

BUB_PATTERN = "31220412002563"

# ── Load PCA data ─────────────────────────────────────────────────────────
pc_cols = [f"PC{i}" for i in range(1, 21)]
col_names = ["FID", "IID"] + pc_cols
evec = pd.read_csv(EIGENVEC, sep=r"\s+", header=None, names=col_names)

# Eigenvalues for axis labels
eigenvals = pd.read_csv(EIGENVAL, sep=r"\s+", header=None).iloc[:, 0].values
total_var = eigenvals.sum()
var_explained = eigenvals / total_var * 100

print(f"Loaded {len(evec)} samples")

# ── Identify Bub ─────────────────────────────────────────────────────────
bub_mask = evec["FID"].str.contains(BUB_PATTERN)
assert bub_mask.sum() == 1
bub_idx = evec.index[bub_mask][0]

# ── Breed labels ─────────────────────────────────────────────────────────
evec["breed"] = evec["FID"].apply(
    lambda x: "BUB" if BUB_PATTERN in x
    else ("WOLF" if x.startswith("WOLF") else x)
)

# =====================================================================
# PART A+B: PCA-space nearest neighbors (first 10 PCs)
# =====================================================================
pc10 = [f"PC{i}" for i in range(1, 11)]
X_pca = evec[pc10].values.astype(np.float64)
bub_pca = X_pca[bub_idx]

# Compute Euclidean distance from Bub to every other sample in 10-PC space
dists_pca = np.sqrt(((X_pca - bub_pca) ** 2).sum(axis=1))
dists_pca[bub_idx] = np.inf  # exclude Bub from its own neighbors

# Sort by distance
order_pca = np.argsort(dists_pca)

print("\n" + "=" * 75)
print("TOP 20 NEAREST INDIVIDUAL DOGS TO BUB IN PCA SPACE (10 PCs, Euclidean)")
print("=" * 75)
print(f"{'Rank':<6s} {'Breed':<12s} {'Distance':<14s} {'FID'}")
print("-" * 75)
pca_nn_indices = []
for rank, idx in enumerate(order_pca[:20], 1):
    breed = evec.iloc[idx]["breed"]
    fid = evec.iloc[idx]["FID"]
    d = dists_pca[idx]
    pca_nn_indices.append(idx)
    print(f"{rank:<6d} {breed:<12s} {d:<14.6f} {fid}")

# =====================================================================
# PART C: UMAP-space nearest neighbors
# =====================================================================
print("\nRunning UMAP (n_neighbors=15, min_dist=0.1, random_state=42)...")
reducer = umap.UMAP(
    n_neighbors=15,
    min_dist=0.1,
    metric="euclidean",
    n_components=2,
    random_state=42,
    n_jobs=1,
)
embedding = reducer.fit_transform(X_pca)
print(f"UMAP embedding shape: {embedding.shape}")

evec["UMAP1"] = embedding[:, 0]
evec["UMAP2"] = embedding[:, 1]

bub_umap = embedding[bub_idx]
dists_umap = np.sqrt(((embedding - bub_umap) ** 2).sum(axis=1))
dists_umap[bub_idx] = np.inf

order_umap = np.argsort(dists_umap)

print("\n" + "=" * 75)
print("TOP 20 NEAREST INDIVIDUAL DOGS TO BUB IN UMAP SPACE")
print("=" * 75)
print(f"{'Rank':<6s} {'Breed':<12s} {'Distance':<14s} {'FID'}")
print("-" * 75)
umap_nn_indices = []
for rank, idx in enumerate(order_umap[:20], 1):
    breed = evec.iloc[idx]["breed"]
    fid = evec.iloc[idx]["FID"]
    d = dists_umap[idx]
    umap_nn_indices.append(idx)
    print(f"{rank:<6d} {breed:<12s} {d:<14.6f} {fid}")

# =====================================================================
# PART D: Summary
# =====================================================================
print("\n" + "=" * 75)
print("SUMMARY: BREED COMPOSITION OF BUB'S 20 NEAREST NEIGHBORS")
print("=" * 75)

for label, nn_list in [("PCA", pca_nn_indices), ("UMAP", umap_nn_indices)]:
    breeds_nn = [evec.iloc[i]["breed"] for i in nn_list]
    breed_counts = pd.Series(breeds_nn).value_counts()
    print(f"\n  {label} nearest 20 -- breed breakdown:")
    for b, c in breed_counts.items():
        print(f"    {b:<15s}: {c}")
    n_gsd = breed_counts.get("GSD", 0)
    n_amst = breed_counts.get("AMST", 0)
    n_other = len(nn_list) - n_gsd - n_amst
    print(f"  => GSD: {n_gsd}, AMST: {n_amst}, Other: {n_other}")

# Overlap between PCA and UMAP neighbors
pca_set = set(pca_nn_indices)
umap_set = set(umap_nn_indices)
overlap = pca_set & umap_set
print(f"\n  Overlap (dogs in BOTH PCA and UMAP top-20): {len(overlap)}")
if overlap:
    print("  Overlapping samples:")
    for idx in sorted(overlap):
        breed = evec.iloc[idx]["breed"]
        fid = evec.iloc[idx]["FID"]
        print(f"    {breed:<12s} {fid}")

# Are these the grey dots?
all_nn = pca_set | umap_set
highlighted_breeds = {"GSD", "AMST", "STAF", "CHOW", "GOLD", "WOLF", "BUB"}
grey_count = sum(1 for i in all_nn if evec.iloc[i]["breed"] not in highlighted_breeds)
total_nn = len(all_nn)
print(f"\n  Of {total_nn} unique neighbors (union of PCA+UMAP top-20):")
print(f"    {grey_count} would appear as GREY dots in the existing plots")
print(f"    (i.e., breeds not in the highlighted set: {highlighted_breeds - {'BUB'}})")
grey_breeds = [evec.iloc[i]["breed"] for i in all_nn if evec.iloc[i]["breed"] not in highlighted_breeds]
if grey_breeds:
    print(f"    Grey-dot breeds: {dict(pd.Series(grey_breeds).value_counts())}")

# =====================================================================
# PART E: Annotated UMAP plot with 15 nearest neighbors labeled
# =====================================================================
HIGHLIGHT = {
    "GSD":  {"color": "blue",   "label": "German Shepherd (GSD)"},
    "AMST": {"color": "red",    "label": "Am. Staffordshire (AMST)"},
    "STAF": {"color": "orange", "label": "Staffordshire Bull (STAF)"},
    "CHOW": {"color": "purple", "label": "Chow Chow"},
    "GOLD": {"color": "green",  "label": "Golden Retriever"},
    "WOLF": {"color": "brown",  "label": "Wolf (all populations)"},
}
highlight_set = set(HIGHLIGHT.keys()) | {"BUB"}


def get_breed_color(breed):
    """Return color for a breed: highlighted color or dark grey for others."""
    if breed in HIGHLIGHT:
        return HIGHLIGHT[breed]["color"]
    return "dimgrey"


# --- UMAP annotated plot ---
fig, ax = plt.subplots(figsize=(16, 13))

# Background: all other breeds
bg = evec[~evec["breed"].isin(highlight_set)]
ax.scatter(
    bg["UMAP1"], bg["UMAP2"],
    s=10, c="lightgrey", alpha=0.4, edgecolors="none", zorder=1,
    label=f"Other breeds (n={len(bg)})"
)

# Highlighted breeds
for breed, props in HIGHLIGHT.items():
    mask = evec["breed"] == breed
    n = mask.sum()
    if n == 0:
        continue
    ax.scatter(
        evec.loc[mask, "UMAP1"], evec.loc[mask, "UMAP2"],
        s=35, c=props["color"], alpha=0.7, edgecolors="none", zorder=2,
        label=f"{props['label']} (n={n})"
    )

# Mark the 15 nearest UMAP neighbors with colored rings + breed labels
nn15_umap = order_umap[:15]
for rank, idx in enumerate(nn15_umap, 1):
    row = evec.iloc[idx]
    breed = row["breed"]
    color = get_breed_color(breed)
    # Ring around the point
    ax.scatter(
        row["UMAP1"], row["UMAP2"],
        s=120, facecolors="none", edgecolors=color, linewidths=2.0, zorder=3
    )
    # Annotate with breed code and rank
    # Offset labels to avoid overlap - alternate directions
    angle = (rank - 1) * (360 / 15)
    rad = np.radians(angle)
    ox = 18 * np.cos(rad)
    oy = 18 * np.sin(rad)
    ax.annotate(
        f"{rank}:{breed}",
        (row["UMAP1"], row["UMAP2"]),
        textcoords="offset points", xytext=(ox, oy),
        fontsize=7.5, fontweight="bold", color=color,
        arrowprops=dict(arrowstyle="-", color=color, lw=0.8, alpha=0.6),
        zorder=5, bbox=dict(boxstyle="round,pad=0.15", facecolor="white",
                            edgecolor=color, alpha=0.85, linewidth=0.5)
    )

# Bub: large black star
bub_row = evec.iloc[bub_idx]
ax.scatter(
    bub_row["UMAP1"], bub_row["UMAP2"],
    s=400, c="black", marker="*", zorder=4,
    label="Bub (GSD/AMST mix)"
)
ax.annotate(
    "BUB", (bub_row["UMAP1"], bub_row["UMAP2"]),
    textcoords="offset points", xytext=(14, 14),
    fontsize=13, fontweight="bold", color="black",
    arrowprops=dict(arrowstyle="->", color="black", lw=1.5),
    zorder=6
)

ax.set_xlabel("UMAP 1", fontsize=13)
ax.set_ylabel("UMAP 2", fontsize=13)
ax.set_title(
    "UMAP: Bub's 15 Nearest Individual Neighbors Labeled",
    fontsize=14, fontweight="bold"
)
ax.legend(loc="best", fontsize=9, framealpha=0.9, markerscale=1.8, ncol=1, borderpad=0.8)
ax.grid(True, alpha=0.15)
fig.tight_layout()
fig.savefig(OUT_UMAP, dpi=150)
plt.close(fig)
print(f"\nSaved annotated UMAP to {OUT_UMAP}")

# =====================================================================
# PART F: Annotated PCA plot (PC1 vs PC2) with 15 nearest neighbors
# =====================================================================
fig, ax = plt.subplots(figsize=(16, 12))

# Background
ref_mask = ~evec["breed"].isin(highlight_set)
ax.scatter(
    evec.loc[ref_mask, "PC1"], evec.loc[ref_mask, "PC2"],
    s=10, c="lightgrey", alpha=0.4, edgecolors="none", zorder=1,
    label=f"Other breeds (n={ref_mask.sum()})"
)

# Highlighted breeds
for breed, props in HIGHLIGHT.items():
    mask = evec["breed"] == breed
    n = mask.sum()
    if n == 0:
        continue
    ax.scatter(
        evec.loc[mask, "PC1"], evec.loc[mask, "PC2"],
        s=35, c=props["color"], alpha=0.7, edgecolors="none", zorder=2,
        label=f"{props['label']} (n={n})"
    )

# Mark the 15 nearest PCA neighbors
nn15_pca = order_pca[:15]
for rank, idx in enumerate(nn15_pca, 1):
    row = evec.iloc[idx]
    breed = row["breed"]
    color = get_breed_color(breed)
    ax.scatter(
        row["PC1"], row["PC2"],
        s=120, facecolors="none", edgecolors=color, linewidths=2.0, zorder=3
    )
    angle = (rank - 1) * (360 / 15)
    rad = np.radians(angle)
    ox = 18 * np.cos(rad)
    oy = 18 * np.sin(rad)
    ax.annotate(
        f"{rank}:{breed}",
        (row["PC1"], row["PC2"]),
        textcoords="offset points", xytext=(ox, oy),
        fontsize=7.5, fontweight="bold", color=color,
        arrowprops=dict(arrowstyle="-", color=color, lw=0.8, alpha=0.6),
        zorder=5, bbox=dict(boxstyle="round,pad=0.15", facecolor="white",
                            edgecolor=color, alpha=0.85, linewidth=0.5)
    )

# Bub
ax.scatter(
    bub_row["PC1"], bub_row["PC2"],
    s=400, c="black", marker="*", zorder=4,
    label="Bub (GSD/AMST mix)"
)
ax.annotate(
    "BUB", (bub_row["PC1"], bub_row["PC2"]),
    textcoords="offset points", xytext=(14, 14),
    fontsize=13, fontweight="bold", color="black",
    arrowprops=dict(arrowstyle="->", color="black", lw=1.5),
    zorder=6
)

ax.set_xlabel(f"PC1 ({var_explained[0]:.1f}% variance)", fontsize=13)
ax.set_ylabel(f"PC2 ({var_explained[1]:.1f}% variance)", fontsize=13)
ax.set_title(
    "PCA (PC1 vs PC2): Bub's 15 Nearest Individual Neighbors Labeled",
    fontsize=14, fontweight="bold"
)
ax.legend(loc="best", fontsize=9, framealpha=0.9, markerscale=1.8, ncol=1, borderpad=0.8)
ax.grid(True, alpha=0.15)
fig.tight_layout()
fig.savefig(OUT_PCA, dpi=150)
plt.close(fig)
print(f"Saved annotated PCA to {OUT_PCA}")

print("\nDone.")
