#!/usr/bin/env python3
"""
RFMix2 Visualization for Bub (mixed-breed dog)
================================================

Generates:
  1. Chromosome painting karyogram (38 canine autosomes)
  2. Genome-wide breed proportions (pie/bar chart)
  3. Grand comparison across all methods
  4. Text summary

Input: results/rfmix/bub_rfmix_segments.tsv, rfmix_summary.txt
"""

import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

# ===========================================================================
# Configuration
# ===========================================================================
PROJECT = "/home/jeff/gdrive/Bub_DNA"
RFMIX_DIR = os.path.join(PROJECT, "results/rfmix")
SEG_FILE = os.path.join(RFMIX_DIR, "bub_rfmix_segments.tsv")

# Colours (consistent with project)
POP_COLORS = {
    "GSD":   "#2166ac",   # blue
    "Bully": "#d6604d",   # red
    "CHOW":  "#9970ab",   # purple
    "GOLD":  "#1b7837",   # green
    "Other": "#cccccc",   # grey
}

POP_LABELS = {
    "GSD":   "German Shepherd Dog",
    "Bully": "Bully (AMST + STAF)",
    "CHOW":  "Chow Chow",
    "GOLD":  "Golden Retriever",
}

N_AUTOSOMES = 38

# ===========================================================================
# Load RFMix segments
# ===========================================================================
print("=" * 70)
print("RFMIX2 VISUALIZATION")
print("=" * 70)

if not os.path.exists(SEG_FILE):
    sys.exit(f"ERROR: Segment file not found: {SEG_FILE}\nRun scripts/run_rfmix.py first.")

seg_df = pd.read_csv(SEG_FILE, sep="\t")
print(f"Loaded {len(seg_df)} segments from {SEG_FILE}")
print(f"Chromosomes: {sorted(seg_df['chrom'].unique())}")

# Calculate genome-wide proportions
genome_total_bp = seg_df["length_bp"].sum()
pop_bp = {}
for _, seg in seg_df.iterrows():
    length = seg["length_bp"]
    for hap_pop in [seg["hap0"], seg["hap1"]]:
        pop_bp[hap_pop] = pop_bp.get(hap_pop, 0) + length / 2

genome_props = {}
for pop in pop_bp:
    genome_props[pop] = pop_bp[pop] / genome_total_bp * 100

print("\nGenome-wide proportions:")
for pop in sorted(genome_props, key=lambda x: -genome_props[x]):
    print(f"  {pop}: {genome_props[pop]:.1f}%")

# ===========================================================================
# Plot 1: Chromosome painting karyogram
# ===========================================================================
print("\n--- Creating karyogram ---")

fig, ax = plt.subplots(figsize=(18, 22))
y_positions = []
y_labels = []
bar_height = 0.35  # half-height for each haplotype

autosomes = sorted([c for c in seg_df["chrom"].unique() if 1 <= c <= N_AUTOSOMES])

for i, chrom in enumerate(autosomes):
    chr_segs = seg_df[seg_df["chrom"] == chrom].sort_values("spos")
    y_center = (len(autosomes) - 1 - i)
    y_positions.append(y_center)
    y_labels.append(f"Chr {chrom}")

    if len(chr_segs) == 0:
        continue

    # Draw haplotype 0 (top half) and haplotype 1 (bottom half)
    for hap_idx, hap_col, y_offset in [(0, "hap0", bar_height / 2),
                                        (1, "hap1", -bar_height / 2)]:
        for _, seg in chr_segs.iterrows():
            spos_mb = seg["spos"] / 1e6
            width_mb = max(seg["length_bp"] / 1e6, 0.01)
            pop = seg[hap_col]
            color = POP_COLORS.get(pop, POP_COLORS["Other"])
            ax.barh(y_center + y_offset, width_mb, left=spos_mb,
                    height=bar_height, color=color, edgecolor="none")

    # Thin line between haplotypes
    chr_start = chr_segs["spos"].min() / 1e6
    chr_end = chr_segs["epos"].max() / 1e6
    ax.plot([chr_start, chr_end], [y_center, y_center],
            color="white", linewidth=0.3)

ax.set_yticks(y_positions)
ax.set_yticklabels(y_labels, fontsize=9)
ax.set_xlabel("Position (Mb)", fontsize=12)
ax.set_title("Bub — RFMix2 Chromosome Painting (Karyogram)\n"
             "Top/bottom halves = maternal/paternal haplotypes",
             fontsize=14, fontweight="bold")

legend_patches = [mpatches.Patch(color=POP_COLORS[p], label=POP_LABELS.get(p, p))
                  for p in ["GSD", "Bully", "CHOW", "GOLD"]]
ax.legend(handles=legend_patches, loc="upper right", fontsize=10,
          framealpha=0.9, title="Ancestry", title_fontsize=11)

ax.set_xlim(left=0)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
plt.tight_layout()

karyogram_path = os.path.join(RFMIX_DIR, "rfmix_karyogram.png")
fig.savefig(karyogram_path, dpi=200, bbox_inches="tight")
plt.close(fig)
print(f"  Saved: {karyogram_path}")

# ===========================================================================
# Plot 2: Genome-wide proportions
# ===========================================================================
print("\n--- Creating proportions plot ---")

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

# Pie chart
pops = sorted(genome_props, key=lambda x: -genome_props[x])
sizes = [genome_props[p] for p in pops]
colors = [POP_COLORS.get(p, POP_COLORS["Other"]) for p in pops]
labels = [f"{POP_LABELS.get(p, p)}\n{genome_props[p]:.1f}%" for p in pops]

wedges, texts = ax1.pie(sizes, labels=labels, colors=colors,
                         startangle=90, textprops={"fontsize": 9})
ax1.set_title("RFMix2 Genome-wide\nBreed Proportions", fontsize=12, fontweight="bold")

# Bar chart
bars = ax2.barh(range(len(pops)), sizes, color=colors, edgecolor="white")
ax2.set_yticks(range(len(pops)))
ax2.set_yticklabels([POP_LABELS.get(p, p) for p in pops], fontsize=10)
ax2.set_xlabel("Proportion (%)", fontsize=11)
ax2.set_title("RFMix2 Breed Proportions", fontsize=12, fontweight="bold")
for bar, val in zip(bars, sizes):
    ax2.text(bar.get_width() + 0.5, bar.get_y() + bar.get_height() / 2,
             f"{val:.1f}%", va="center", fontsize=10, fontweight="bold")
ax2.spines["top"].set_visible(False)
ax2.spines["right"].set_visible(False)
ax2.invert_yaxis()

plt.tight_layout()
props_path = os.path.join(RFMIX_DIR, "rfmix_proportions.png")
fig.savefig(props_path, dpi=150, bbox_inches="tight")
plt.close(fig)
print(f"  Saved: {props_path}")

# ===========================================================================
# Plot 3: Grand comparison (all methods)
# ===========================================================================
print("\n--- Creating all-methods comparison ---")

# Collect data from all methods
breeds = ["GSD", "Bully", "CHOW", "GOLD"]
breed_colors = [POP_COLORS[b] for b in breeds]
breed_labels = ["German Shepherd", "Bully (APBT)", "Chow Chow", "Golden Retriever"]

methods = []

# 1. Supervised ADMIXTURE (if available)
sup_dir = os.path.join(PROJECT, "results/admixture/supervised")
sup_summary = os.path.join(sup_dir, "supervised_summary.txt")
if os.path.exists(sup_summary):
    # Try to parse K=4 results from Q file
    sup_q4 = os.path.join(sup_dir, "supervised_k4.4.Q")
    if os.path.exists(sup_q4):
        # Load fam to find Bub
        fam = pd.read_csv(os.path.join(PROJECT, "data/processed/qc/pruned.fam"),
                          sep=r"\s+", header=None,
                          names=["FID", "IID", "f", "m", "s", "p"])
        bub_idx = fam.index[fam["IID"].str.contains("31220412002563", na=False)][0]

        Q = np.loadtxt(sup_q4)
        bub_row = Q[bub_idx]
        # Supervised K=4 pops are alphabetically: Bully, CHOW, GOLD, GSD
        sup_pops = sorted(["GSD", "Bully", "CHOW", "GOLD"])
        sup_props = {p: bub_row[i] * 100 for i, p in enumerate(sup_pops)}
        methods.append({
            "label": "Supervised\nADMIXTURE K=4",
            **{b: sup_props.get(b, 0) for b in breeds},
        })

# 2. Unsupervised ADMIXTURE K=30
unsup_q = os.path.join(PROJECT, "results/admixture/pruned.30.Q")
if os.path.exists(unsup_q):
    fam = pd.read_csv(os.path.join(PROJECT, "data/processed/qc/pruned.fam"),
                      sep=r"\s+", header=None,
                      names=["FID", "IID", "f", "m", "s", "p"])
    bub_idx = fam.index[fam["IID"].str.contains("31220412002563", na=False)][0]
    Q30 = np.loadtxt(unsup_q)
    bub_k30 = Q30[bub_idx]

    breed_indices = {}
    for i, fid in enumerate(fam["FID"]):
        if i != bub_idx:
            breed_indices.setdefault(fid, []).append(i)

    GROUP_MAP = {"GSD": "GSD", "AMST": "Bully", "STAF": "Bully",
                 "BOX": "Bully", "CHOW": "CHOW", "GOLD": "GOLD"}

    unsup = {b: 0 for b in breeds}
    for j in range(30):
        best_breed, best_val = None, -1
        for breed, idxs in breed_indices.items():
            val = np.mean(Q30[idxs, j])
            if val > best_val:
                best_val = val
                best_breed = breed
        group = GROUP_MAP.get(best_breed, "Other")
        if group in unsup:
            unsup[group] += bub_k30[j] * 100

    methods.append({"label": "Unsupervised\nADMIXTURE K=30", **unsup})

# 3. Local ancestry (sliding window)
local_tsv = os.path.join(PROJECT, "results/local_ancestry/bub_local_ancestry_calls.tsv")
if os.path.exists(local_tsv):
    calls = pd.read_csv(local_tsv, sep="\t")
    counts = calls["ancestry"].value_counts()
    total = len(calls)
    local = {b: counts.get(b, 0) / total * 100 for b in breeds}
    methods.append({"label": "Local Ancestry\n(sliding window)", **local})

# 4. RFMix2
methods.append({"label": "RFMix2", **{b: genome_props.get(b, 0) for b in breeds}})

# 5. Embark
methods.append({
    "label": "Embark",
    "GSD": 53.3, "Bully": 40.7, "CHOW": 3.6, "GOLD": 2.4,
})

# Create the comparison chart
fig, ax = plt.subplots(figsize=(14, 7))

x = np.arange(len(methods))
n_breeds = len(breeds)
bar_width = 0.18
offsets = np.arange(n_breeds) - (n_breeds - 1) / 2

for i, (breed, color, blabel) in enumerate(zip(breeds, breed_colors, breed_labels)):
    vals = [m[breed] for m in methods]
    bars = ax.bar(x + offsets[i] * bar_width, vals, bar_width,
                  color=color, label=blabel, edgecolor="white", linewidth=0.5)
    for bar, val in zip(bars, vals):
        if val >= 2.0:
            ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.5,
                    f"{val:.1f}", ha="center", va="bottom", fontsize=7,
                    fontweight="bold")

ax.set_xticks(x)
ax.set_xticklabels([m["label"] for m in methods], fontsize=10)
ax.set_ylabel("Ancestry Proportion (%)", fontsize=12)
ax.set_title("Bub — All Methods Breed Proportion Comparison\n"
             "Supervised ADMIXTURE | Unsupervised ADMIXTURE | Local Ancestry | RFMix2 | Embark",
             fontsize=13, fontweight="bold")
ax.legend(fontsize=10, framealpha=0.9)
ax.set_ylim(0, max(max(m[b] for b in breeds) for m in methods) * 1.15)
ax.grid(axis="y", alpha=0.2)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

plt.tight_layout()
comp_path = os.path.join(RFMIX_DIR, "all_methods_comparison.png")
fig.savefig(comp_path, dpi=150, bbox_inches="tight")
plt.close(fig)
print(f"  Saved: {comp_path}")

# Stacked version
fig2, ax2 = plt.subplots(figsize=(12, 6))
y = np.arange(len(methods))
bar_height = 0.6

for idx, method in enumerate(methods):
    left = 0
    for breed, color in zip(breeds, breed_colors):
        val = method[breed]
        ax2.barh(idx, val, left=left, height=bar_height,
                 color=color, edgecolor="white", linewidth=0.5)
        if val >= 3.0:
            ax2.text(left + val / 2, idx, f"{val:.1f}%",
                     ha="center", va="center", fontsize=8,
                     fontweight="bold", color="white")
        left += val
    # Other
    total = sum(method[b] for b in breeds)
    if total < 95:
        other = 100 - total
        ax2.barh(idx, other, left=left, height=bar_height,
                 color="#cccccc", edgecolor="white", linewidth=0.5)
        if other >= 5:
            ax2.text(left + other / 2, idx, f"Other\n{other:.0f}%",
                     ha="center", va="center", fontsize=7, color="#333333")

ax2.set_yticks(y)
ax2.set_yticklabels([m["label"] for m in methods], fontsize=10)
ax2.set_xlabel("Ancestry Proportion (%)", fontsize=12)
ax2.set_title("Bub — All Methods: Stacked Breed Proportions", fontsize=13, fontweight="bold")
ax2.set_xlim(0, 105)
ax2.invert_yaxis()
ax2.spines["top"].set_visible(False)
ax2.spines["right"].set_visible(False)

legend_patches = [mpatches.Patch(color=c, label=l)
                  for c, l in zip(breed_colors, breed_labels)]
legend_patches.append(mpatches.Patch(color="#cccccc", label="Other / Unassigned"))
ax2.legend(handles=legend_patches, loc="lower right", fontsize=9, framealpha=0.9)

plt.tight_layout()
stacked_path = os.path.join(RFMIX_DIR, "all_methods_stacked.png")
fig2.savefig(stacked_path, dpi=150, bbox_inches="tight")
plt.close(fig2)
print(f"  Saved: {stacked_path}")

# ===========================================================================
# Done
# ===========================================================================
print("\n" + "=" * 70)
print("RFMIX2 VISUALIZATION COMPLETE")
print("=" * 70)
print(f"\nOutput files:")
print(f"  1. {karyogram_path}")
print(f"  2. {props_path}")
print(f"  3. {comp_path}")
print(f"  4. {stacked_path}")
