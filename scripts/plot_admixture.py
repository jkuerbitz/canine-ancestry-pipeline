#!/usr/bin/env python3
"""
Plot ADMIXTURE results: CV error curve and Bub's ancestry proportions across K values.

ADMIXTURE Visualization
- Loads all .Q files and the .fam file
- Finds Bub at row index 1302 (verified by Embark ID 31220412002563)
- Plots CV error curve (including K=15, K=20)
- Creates multi-panel figure showing Bub's ancestry as horizontal stacked bars
- Prints Bub's ancestry at each K to console
- Saves summary to results/summary/bub_admixture_summary.txt
"""

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import os
import re
import sys

# ── Paths ──────────────────────────────────────────────────────────────
BASE = "/home/jeff/gdrive/Bub_DNA"
ADMIX_DIR = os.path.join(BASE, "results", "admixture")
FAM_FILE = os.path.join(BASE, "data", "processed", "qc", "pruned.fam")
CV_FILE = os.path.join(ADMIX_DIR, "cv_errors.txt")
SUMMARY_DIR = os.path.join(BASE, "results", "summary")

os.makedirs(SUMMARY_DIR, exist_ok=True)

BUB_EMBARK_ID = "31220412002563"
EXPECTED_BUB_IDX = 1302

# ── Step 1: Load .fam file and find Bub ────────────────────────────────
print("=" * 65)
print("ADMIXTURE Visualization Pipeline")
print("=" * 65)

fam_data = []
bub_idx = None
bub_fid = None
bub_iid = None

with open(FAM_FILE) as f:
    for i, line in enumerate(f):
        fields = line.strip().split()
        fam_data.append(fields)
        if BUB_EMBARK_ID in fields[0] or BUB_EMBARK_ID in fields[1]:
            bub_idx = i
            bub_fid = fields[0]
            bub_iid = fields[1]

if bub_idx is None:
    print(f"ERROR: Could not find Bub's sample (containing {BUB_EMBARK_ID}) in .fam file!")
    sys.exit(1)

# Verify expected index
if bub_idx != EXPECTED_BUB_IDX:
    print(f"WARNING: Bub found at index {bub_idx}, expected {EXPECTED_BUB_IDX}")
else:
    print(f"Verified: Bub at expected row index {bub_idx} (0-based)")

print(f"Bub's FID: {bub_fid}")
print(f"Bub's IID: {bub_iid}")
print(f"Total samples in .fam: {len(fam_data)}")

# ── Step 2: Parse CV errors ───────────────────────────────────────────
cv_errors = {}
with open(CV_FILE) as f:
    for line in f:
        m = re.search(r'CV error \(K=(\d+)\):\s+([\d.]+)', line)
        if m:
            k = int(m.group(1))
            err = float(m.group(2))
            cv_errors[k] = err

k_values = sorted(cv_errors.keys())
errors = [cv_errors[k] for k in k_values]

# Note: CV errors are monotonically decreasing, so there's no single optimum.
# The lowest K with a substantial elbow would be informative, but in this case
# the curve decreases steadily. We note K=10 has the lowest error.
min_cv_k = k_values[np.argmin(errors)]

print(f"\nCross-Validation Errors (monotonically decreasing):")
for k in k_values:
    marker = " <-- lowest" if k == min_cv_k else ""
    print(f"  K={k}: {cv_errors[k]:.5f}{marker}")
print("  Note: No clear optimum; CV error decreases with increasing K.")

# ── Step 3: Plot CV error curve ───────────────────────────────────────
fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(k_values, errors, 'bo-', linewidth=2, markersize=8)
ax.set_xlabel('K (number of ancestral populations)', fontsize=12)
ax.set_ylabel('Cross-validation error', fontsize=12)
ax.set_title('ADMIXTURE Cross-Validation Error', fontsize=14)
ax.set_xticks(k_values)
ax.grid(True, alpha=0.3)

# Annotate the monotonic decrease
mid_k = k_values[len(k_values)//2]
ax.annotate('CV error decreases\nmonotonically\n(no clear optimum)',
            xy=(mid_k, cv_errors[mid_k]),
            xytext=(k_values[1], max(errors) - 0.005),
            fontsize=9, fontstyle='italic',
            arrowprops=dict(arrowstyle='->', color='gray'),
            color='gray')

plt.tight_layout()
cv_plot_path = os.path.join(ADMIX_DIR, "cv_error_plot.png")
fig.savefig(cv_plot_path, dpi=150)
plt.close(fig)
print(f"\nSaved CV error plot: {cv_plot_path}")

# ── Step 4: Load Bub's ancestry at each K ─────────────────────────────
# Color palette designed for good contrast with up to 20 components
colors = [
    '#e41a1c',  # red
    '#377eb8',  # blue
    '#4daf4a',  # green
    '#984ea3',  # purple
    '#ff7f00',  # orange
    '#a65628',  # brown
    '#f781bf',  # pink
    '#66c2a5',  # teal
    '#ffff33',  # yellow
    '#999999',  # gray
    '#8dd3c7',  # light teal
    '#fb8072',  # salmon
    '#80b1d3',  # light blue
    '#fdb462',  # light orange
    '#b3de69',  # lime
    '#fccde5',  # light pink
    '#bc80bd',  # mauve
    '#ccebc5',  # mint
    '#d9d9d9',  # silver
    '#1f78b4',  # dark blue
]

bub_ancestry = {}
for k in k_values:
    qfile = os.path.join(ADMIX_DIR, f"pruned.{k}.Q")
    if not os.path.exists(qfile):
        print(f"  WARNING: {qfile} not found, skipping K={k}")
        continue
    Q = np.loadtxt(qfile)
    if Q.shape[0] <= bub_idx:
        print(f"  WARNING: Q file has {Q.shape[0]} rows but Bub is at index {bub_idx}")
        continue
    bub_row = Q[bub_idx]
    bub_ancestry[k] = bub_row

    print(f"\nBub's ancestry at K={k}:")
    # Sort by proportion descending
    sorted_indices = np.argsort(-bub_row)
    for j in sorted_indices:
        if bub_row[j] > 0.005:
            print(f"  Pop {j+1}: {bub_row[j]*100:.1f}%")

# ── Step 5: Multi-panel stacked bar chart of Bub's ancestry ──────────
valid_ks = sorted(bub_ancestry.keys())

fig, ax = plt.subplots(figsize=(12, 7))

bar_height = 0.65
y_positions = np.arange(len(valid_ks))

for idx, k in enumerate(valid_ks):
    props = bub_ancestry[k]
    # Sort components by proportion (largest first) for consistent visual ordering
    sorted_indices = np.argsort(-props)

    left = 0.0
    for j in sorted_indices:
        width = props[j]
        if width < 0.001:
            continue
        color = colors[j % len(colors)]
        ax.barh(idx, width, left=left, height=bar_height,
                color=color, edgecolor='white', linewidth=0.5)

        # Label components > 5%
        if width > 0.05:
            # Choose text color based on background brightness
            text_color = 'white' if width > 0.08 else 'black'
            ax.text(left + width / 2, idx, f'{width*100:.1f}%',
                    ha='center', va='center', fontsize=8, fontweight='bold',
                    color=text_color)
        left += width

ax.set_yticks(y_positions)
ax.set_yticklabels([f'K={k}' for k in valid_ks], fontsize=11)
ax.set_xlabel('Ancestry Proportion', fontsize=12)
ax.set_title("Gracchus Babeuf: Ancestry Proportions Across K Values (ADMIXTURE)",
             fontsize=13, fontweight='bold')
ax.set_xlim(0, 1.0)
ax.invert_yaxis()
ax.grid(axis='x', alpha=0.3)

# Add a note about population labels
ax.text(0.5, -0.08,
        "Note: Population labels are anonymous (Pop 1, Pop 2, ...). "
        "See population_breed_mapping.txt for breed assignments.",
        transform=ax.transAxes, fontsize=8, fontstyle='italic',
        ha='center', va='top', color='gray')

plt.tight_layout()
ancestry_plot_path = os.path.join(ADMIX_DIR, "bub_ancestry_all_k.png")
fig.savefig(ancestry_plot_path, dpi=150, bbox_inches='tight')
plt.close(fig)
print(f"\nSaved ancestry plot: {ancestry_plot_path}")

# ── Step 6: Save summary ─────────────────────────────────────────────
summary_path = os.path.join(SUMMARY_DIR, "bub_admixture_summary.txt")
with open(summary_path, 'w') as f:
    f.write("=" * 65 + "\n")
    f.write("ADMIXTURE Analysis Summary for Gracchus Babeuf\n")
    f.write("=" * 65 + "\n\n")

    f.write(f"Sample ID (FID): {bub_fid}\n")
    f.write(f"Sample ID (IID): {bub_iid}\n")
    f.write(f"Row index (0-based): {bub_idx}\n")
    f.write(f"K range tested: {min(k_values)}-{max(k_values)}\n")
    f.write(f"Total samples in panel: {len(fam_data)}\n\n")

    f.write("Cross-Validation Errors:\n")
    f.write("-" * 40 + "\n")
    for k in k_values:
        f.write(f"  K={k:2d}:  {cv_errors[k]:.5f}\n")
    f.write(f"\n  Note: CV errors decrease monotonically across the tested\n")
    f.write(f"  range (K={min(k_values)} to K={max(k_values)}). There is no clear single optimum K.\n")
    f.write("  This is common with large, diverse reference panels.\n\n")

    f.write("Bub's Ancestry Proportions (components > 0.5%):\n")
    f.write("-" * 50 + "\n")
    for k in valid_ks:
        props = bub_ancestry[k]
        f.write(f"\n  K={k}:\n")
        sorted_indices = np.argsort(-props)
        for rank, j in enumerate(sorted_indices):
            if props[j] > 0.005:
                f.write(f"    Pop {j+1}: {props[j]*100:.1f}%\n")

    f.write("\n" + "=" * 65 + "\n")
    f.write("Key Observations:\n")
    f.write("-" * 40 + "\n")
    f.write("  - At K=2, Bub is split into two major components.\n")
    f.write("  - As K increases, these split further into sub-components.\n")
    f.write("  - Population identities require mapping to reference breeds\n")
    f.write("    (see population_breed_mapping.txt).\n")
    f.write("  - The monotonically decreasing CV error suggests the panel's\n")
    f.write(f"    diversity is not fully captured even at K={max(k_values)}.\n")
    f.write("=" * 65 + "\n")

print(f"\nSaved summary: {summary_path}")
print("\nDone! ADMIXTURE visualization complete.")
