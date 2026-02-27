#!/usr/bin/env python3
"""
UMAP Projection of PCA Eigenvectors
=====================================
Creates a UMAP embedding from the first 10 PCs, highlighting key breeds
and Bub. UMAP preserves both local and global structure better than t-SNE.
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
OUT_PNG = PCA_DIR / "umap_projection.png"

BUB_PATTERN = "31220412002563"

# ── Load data ─────────────────────────────────────────────────────────────
pc_cols = [f"PC{i}" for i in range(1, 21)]
col_names = ["FID", "IID"] + pc_cols
evec = pd.read_csv(EIGENVEC, sep=r"\s+", header=None, names=col_names)

print(f"Loaded {len(evec)} samples")

# ── Identify Bub ─────────────────────────────────────────────────────────
bub_mask = evec["FID"].str.contains(BUB_PATTERN)
assert bub_mask.sum() == 1

# ── Breed labels ─────────────────────────────────────────────────────────
evec["breed_group"] = evec["FID"].apply(
    lambda x: "BUB" if BUB_PATTERN in x
    else ("WOLF" if x.startswith("WOLF") else x)
)

# ── UMAP on first 10 PCs ─────────────────────────────────────────────────
pc10 = [f"PC{i}" for i in range(1, 11)]
X = evec[pc10].values.astype(np.float64)

print("Running UMAP (n_neighbors=15, min_dist=0.1, metric='euclidean')...")
reducer = umap.UMAP(
    n_neighbors=15,
    min_dist=0.1,
    metric="euclidean",
    n_components=2,
    random_state=42,
    n_jobs=1,
)
embedding = reducer.fit_transform(X)
print(f"UMAP embedding shape: {embedding.shape}")

evec["UMAP1"] = embedding[:, 0]
evec["UMAP2"] = embedding[:, 1]

# ── Highlight breeds ─────────────────────────────────────────────────────
HIGHLIGHT = {
    "GSD":  {"color": "blue",   "label": "German Shepherd (GSD)", "marker": "o"},
    "AMST": {"color": "red",    "label": "Am. Staffordshire (AMST)", "marker": "o"},
    "STAF": {"color": "orange", "label": "Staffordshire Bull (STAF)", "marker": "o"},
    "CHOW": {"color": "purple", "label": "Chow Chow", "marker": "o"},
    "GOLD": {"color": "green",  "label": "Golden Retriever", "marker": "o"},
    "WOLF": {"color": "brown",  "label": "Wolf (all populations)", "marker": "o"},
}

# ── Plot ──────────────────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(14, 11))

# Background: all other breeds
highlight_set = set(HIGHLIGHT.keys()) | {"BUB"}
bg = evec[~evec["breed_group"].isin(highlight_set)]
ax.scatter(
    bg["UMAP1"], bg["UMAP2"],
    s=10, c="lightgrey", alpha=0.4, edgecolors="none", zorder=1,
    label=f"Other breeds (n={len(bg)})"
)

# Highlighted breeds
for breed, props in HIGHLIGHT.items():
    mask = evec["breed_group"] == breed
    n = mask.sum()
    if n == 0:
        continue
    ax.scatter(
        evec.loc[mask, "UMAP1"], evec.loc[mask, "UMAP2"],
        s=35, c=props["color"], alpha=0.7, edgecolors="none",
        marker=props["marker"], zorder=2,
        label=f"{props['label']} (n={n})"
    )

# Bub: large black star
bub_row = evec[evec["breed_group"] == "BUB"].iloc[0]
ax.scatter(
    bub_row["UMAP1"], bub_row["UMAP2"],
    s=400, c="black", marker="*", zorder=4,
    label="Bub (mixed: GSD/AMST/Chow/Gold)"
)
ax.annotate(
    "Bub", (bub_row["UMAP1"], bub_row["UMAP2"]),
    textcoords="offset points", xytext=(12, 12),
    fontsize=13, fontweight="bold", color="black",
    arrowprops=dict(arrowstyle="->", color="black", lw=1.5),
    zorder=5
)

# Draw light dashed lines from Bub to the centroids of GSD and AMST
for breed, color in [("GSD", "blue"), ("AMST", "red")]:
    mask = evec["breed_group"] == breed
    cx = evec.loc[mask, "UMAP1"].mean()
    cy = evec.loc[mask, "UMAP2"].mean()
    ax.plot(
        [bub_row["UMAP1"], cx], [bub_row["UMAP2"], cy],
        linestyle="--", color=color, alpha=0.4, linewidth=1.5, zorder=1
    )

ax.set_xlabel("UMAP 1", fontsize=13)
ax.set_ylabel("UMAP 2", fontsize=13)
ax.set_title(
    "UMAP Projection (from 10 PCs): Bub vs. 177 Reference Breeds",
    fontsize=14, fontweight="bold"
)
ax.legend(
    loc="best", fontsize=9.5, framealpha=0.9, markerscale=1.8,
    ncol=1, borderpad=0.8
)
ax.grid(True, alpha=0.15)

fig.tight_layout()
fig.savefig(OUT_PNG, dpi=150)
plt.close(fig)
print(f"\nSaved UMAP plot to {OUT_PNG}")
print("Done.")
