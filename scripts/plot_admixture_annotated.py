#!/usr/bin/env python3
"""
Annotated ADMIXTURE plot: Bub's ancestry with breed labels on each segment.

Improvements over basic plot:
- Maps each ADMIXTURE population to its dominant breed(s)
- Labels bar segments with breed abbreviations + percentages
- Uses consistent breed-group coloring across K values
- Includes a breed-group legend
"""

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import os
import re
import sys
from collections import defaultdict

# ── Paths ──────────────────────────────────────────────────────────────
BASE = "/home/jeff/gdrive/Bub_DNA"
ADMIX_DIR = os.path.join(BASE, "results", "admixture")
FAM_FILE = os.path.join(BASE, "data", "processed", "qc", "pruned.fam")
CV_FILE = os.path.join(ADMIX_DIR, "cv_errors.txt")

BUB_EMBARK_ID = "31220412002563"

# ── Breed group color scheme ──────────────────────────────────────────
# Group breeds into functional categories with consistent colors
BREED_GROUP_MAP = {
    # Herding / GSD group
    'GSD': 'herding', 'BELS': 'herding', 'BMAL': 'herding', 'TURV': 'herding',
    'COLL': 'herding', 'SSHP': 'herding', 'PEMB': 'herding', 'CARD': 'herding',
    'AUSS': 'herding', 'BCOL': 'herding', 'COOK': 'herding', 'BPIC': 'herding',
    # Bully / APBT group
    'AMST': 'bully', 'STAF': 'bully', 'BOX': 'bully', 'BULT': 'bully',
    'MBLT': 'bully', 'BULD': 'bully', 'FBUL': 'bully', 'BULM': 'bully',
    'MAST': 'bully', 'CANE': 'bully', 'DDBX': 'bully', 'BOER': 'bully',
    # Asian spitz / Chow group
    'CHOW': 'asian_spitz', 'AKIT': 'asian_spitz', 'SHIB': 'asian_spitz',
    'SHAR': 'asian_spitz', 'JIND': 'asian_spitz',
    # Northern / spitz
    'HUSK': 'northern', 'AMAL': 'northern', 'SAMO': 'northern',
    'GREE': 'northern', 'KEES': 'northern',
    # Sporting / Golden group
    'GOLD': 'sporting', 'LAB': 'sporting', 'WEIM': 'sporting', 'FCR': 'sporting',
    'ECKR': 'sporting', 'ACKR': 'sporting', 'CKCS': 'sporting', 'ISET': 'sporting',
    'OTTR': 'sporting',
    # Hound
    'BLDH': 'hound', 'DEER': 'hound', 'IWOF': 'hound', 'GREY': 'hound',
    'AFGH': 'hound', 'SALU': 'hound', 'WHIP': 'hound', 'FOXH': 'hound',
    # Working / mountain
    'BMD': 'working', 'GSMD': 'working', 'ROTT': 'working', 'DOBP': 'working',
    # Terrier
    'NORF': 'terrier', 'NOWT': 'terrier', 'SCOT': 'terrier', 'WHWT': 'terrier',
    'CAIR': 'terrier', 'YORK': 'terrier', 'WFOX': 'terrier', 'JACK': 'terrier',
    # Toy / companion
    'PUG': 'toy', 'PEKE': 'toy', 'SHIH': 'toy', 'TIBS': 'toy',
    'MSNZ': 'toy', 'BRUS': 'toy', 'POM': 'toy',
    # Ancient / basal
    'BSJI': 'ancient', 'GDJK': 'ancient',
    # Wolf
    'WOLF': 'wolf',
}

GROUP_COLORS = {
    'herding':     '#2166ac',  # strong blue (GSD)
    'bully':       '#d6604d',  # warm red (APBT/AMST)
    'asian_spitz': '#9970ab',  # purple (Chow)
    'northern':    '#5aae61',  # medium green
    'sporting':    '#1b7837',  # dark green (Golden)
    'hound':       '#f4a582',  # peach/salmon
    'working':     '#b2182b',  # dark red
    'terrier':     '#fddbc7',  # light peach
    'toy':         '#d1e5f0',  # light blue
    'ancient':     '#8c510a',  # brown
    'wolf':        '#543005',  # dark brown
    'other':       '#cccccc',  # gray
}

GROUP_LABELS = {
    'herding':     'Herding (GSD)',
    'bully':       'Bully (APBT)',
    'asian_spitz': 'Asian Spitz (Chow)',
    'northern':    'Northern/Spitz',
    'sporting':    'Sporting (Golden)',
    'hound':       'Hound',
    'working':     'Working (Rott/Dobe)',
    'terrier':     'Terrier',
    'toy':         'Toy/Companion',
    'ancient':     'Ancient/Basal',
    'wolf':        'Wolf',
    'other':       'Other',
}


def get_breed_group(breed_code):
    """Map a breed code to its functional group."""
    # Handle wolf subtypes
    if breed_code.startswith('WOLF'):
        return 'wolf'
    # Handle subtypes with underscores (e.g., SALU_CentAsia)
    base = breed_code.split('_')[0]
    return BREED_GROUP_MAP.get(base, BREED_GROUP_MAP.get(breed_code, 'other'))


# ── Load .fam file ────────────────────────────────────────────────────
print("=" * 70)
print("Annotated ADMIXTURE Visualization")
print("=" * 70)

fam_fids = []
bub_idx = None

with open(FAM_FILE) as f:
    for i, line in enumerate(f):
        fields = line.strip().split()
        fam_fids.append(fields[0])
        if BUB_EMBARK_ID in fields[0] or BUB_EMBARK_ID in fields[1]:
            bub_idx = i

if bub_idx is None:
    print("ERROR: Could not find Bub!")
    sys.exit(1)

n_samples = len(fam_fids)
print(f"Bub at index {bub_idx}, {n_samples} total samples")

# Build breed-to-indices mapping (excluding Bub)
breed_indices = defaultdict(list)
for i, fid in enumerate(fam_fids):
    if i != bub_idx:
        breed_indices[fid].append(i)

# ── Parse CV errors ───────────────────────────────────────────────────
cv_errors = {}
with open(CV_FILE) as f:
    for line in f:
        m = re.search(r'CV error \(K=(\d+)\):\s+([\d.]+)', line)
        if m:
            cv_errors[int(m.group(1))] = float(m.group(2))

k_values = sorted(cv_errors.keys())

# ── Process each K value ──────────────────────────────────────────────
all_results = {}  # k -> list of (breed_label, group, proportion)

for k in k_values:
    qfile = os.path.join(ADMIX_DIR, f"pruned.{k}.Q")
    if not os.path.exists(qfile):
        print(f"  WARNING: {qfile} not found, skipping K={k}")
        continue

    Q = np.loadtxt(qfile)
    bub_row = Q[bub_idx]

    # Map populations to dominant breeds
    breed_means = {}
    for breed, indices in breed_indices.items():
        breed_means[breed] = np.mean(Q[indices], axis=0)

    pop_info = []
    for pop_j in range(k):
        breed_props = [(breed, breed_means[breed][pop_j]) for breed in breed_means]
        breed_props.sort(key=lambda x: -x[1])
        dom_breed = breed_props[0][0]
        dom_prop = breed_props[0][1]
        pop_info.append((dom_breed, dom_prop))

    # Build Bub's ancestry with breed labels, sorted by proportion
    sorted_pops = np.argsort(-bub_row)
    components = []
    for pop_j in sorted_pops:
        prop = bub_row[pop_j]
        if prop < 0.003:
            continue
        breed_label = pop_info[pop_j][0]
        breed_purity = pop_info[pop_j][1]
        group = get_breed_group(breed_label)
        components.append((breed_label, group, prop, breed_purity))

    all_results[k] = components
    print(f"  K={k}: {', '.join(f'{b}({p*100:.1f}%)' for b, _, p, _ in components[:5])}")

valid_ks = sorted(all_results.keys())

# ── Create annotated figure ───────────────────────────────────────────
fig_height = max(10, len(valid_ks) * 0.9 + 3)
fig, ax = plt.subplots(figsize=(16, fig_height))

bar_height = 0.7
y_positions = np.arange(len(valid_ks))

# Track which groups appear (for legend)
groups_seen = set()

for idx, k in enumerate(valid_ks):
    components = all_results[k]
    left = 0.0

    for breed_label, group, prop, purity in components:
        color = GROUP_COLORS.get(group, GROUP_COLORS['other'])
        groups_seen.add(group)

        ax.barh(idx, prop, left=left, height=bar_height,
                color=color, edgecolor='white', linewidth=0.5)

        # Annotate with breed label + percentage
        if prop >= 0.025:
            # Choose label format based on segment width
            if prop >= 0.08:
                label = f"{breed_label}\n{prop*100:.1f}%"
                fontsize = 7.5
            elif prop >= 0.04:
                label = f"{breed_label} {prop*100:.0f}%"
                fontsize = 6.5
            else:
                label = f"{breed_label}"
                fontsize = 5.5

            # Text color: white on dark backgrounds, black on light
            dark_groups = {'herding', 'bully', 'working', 'ancient', 'wolf', 'asian_spitz', 'sporting', 'northern'}
            text_color = 'white' if group in dark_groups else 'black'

            ax.text(left + prop / 2, idx, label,
                    ha='center', va='center', fontsize=fontsize,
                    fontweight='bold', color=text_color)

        left += prop

# Y-axis labels with CV error
y_labels = []
for k in valid_ks:
    cv = cv_errors.get(k, 0)
    y_labels.append(f"K={k}  (CV={cv:.4f})")

ax.set_yticks(y_positions)
ax.set_yticklabels(y_labels, fontsize=10, fontfamily='monospace')
ax.set_xlabel('Ancestry Proportion', fontsize=12)
ax.set_title("Gracchus Babeuf: ADMIXTURE Ancestry with Breed Annotations",
             fontsize=14, fontweight='bold')
ax.set_xlim(0, 1.0)
ax.invert_yaxis()
ax.grid(axis='x', alpha=0.2)

# ── Legend ─────────────────────────────────────────────────────────────
legend_patches = []
# Order legend by importance
legend_order = ['herding', 'bully', 'asian_spitz', 'sporting', 'northern',
                'hound', 'working', 'terrier', 'toy', 'ancient', 'wolf', 'other']
for group in legend_order:
    if group in groups_seen:
        patch = mpatches.Patch(color=GROUP_COLORS[group], label=GROUP_LABELS[group])
        legend_patches.append(patch)

ax.legend(handles=legend_patches, loc='lower right', fontsize=8,
          framealpha=0.95, ncol=2, title='Breed Groups', title_fontsize=9)

# ── Embark reference line ─────────────────────────────────────────────
ax.text(0.5, -0.06,
        "Embark calls: 53.3% GSD  |  40.7% APBT  |  6.0% Supermutt (Chow, Golden traces)",
        transform=ax.transAxes, fontsize=9, ha='center', va='top',
        color='#333333', fontstyle='italic',
        bbox=dict(boxstyle='round,pad=0.3', facecolor='lightyellow', alpha=0.8))

plt.tight_layout()
out_path = os.path.join(ADMIX_DIR, "bub_ancestry_annotated.png")
fig.savefig(out_path, dpi=150, bbox_inches='tight')
plt.close(fig)
print(f"\nSaved annotated plot: {out_path}")

# ── Also create a focused plot for K=7, K=10, K=15, K=20 (+ K=30 if available)
focus_ks = [k for k in [7, 10, 15, 20, 30] if k in all_results]

if len(focus_ks) >= 2:
    fig_h = max(5, len(focus_ks) * 1.2 + 3)
    fig, ax = plt.subplots(figsize=(16, fig_h))

    bar_height = 0.8
    y_positions = np.arange(len(focus_ks))
    groups_seen = set()

    for idx, k in enumerate(focus_ks):
        components = all_results[k]
        left = 0.0

        for breed_label, group, prop, purity in components:
            color = GROUP_COLORS.get(group, GROUP_COLORS['other'])
            groups_seen.add(group)

            ax.barh(idx, prop, left=left, height=bar_height,
                    color=color, edgecolor='white', linewidth=0.5)

            if prop >= 0.02:
                if prop >= 0.10:
                    label = f"{breed_label}\n{prop*100:.1f}%"
                    fontsize = 9
                elif prop >= 0.04:
                    label = f"{breed_label}\n{prop*100:.0f}%"
                    fontsize = 7.5
                else:
                    label = breed_label
                    fontsize = 6

                dark_groups = {'herding', 'bully', 'working', 'ancient', 'wolf', 'asian_spitz', 'sporting', 'northern'}
                text_color = 'white' if group in dark_groups else 'black'

                ax.text(left + prop / 2, idx, label,
                        ha='center', va='center', fontsize=fontsize,
                        fontweight='bold', color=text_color)

            left += prop

    y_labels = [f"K={k}" for k in focus_ks]
    ax.set_yticks(y_positions)
    ax.set_yticklabels(y_labels, fontsize=13, fontweight='bold')
    ax.set_xlabel('Ancestry Proportion', fontsize=12)
    ax.set_title("Bub's Ancestry: Key K Values with Breed Annotations",
                 fontsize=14, fontweight='bold')
    ax.set_xlim(0, 1.0)
    ax.invert_yaxis()
    ax.grid(axis='x', alpha=0.2)

    legend_patches = []
    for group in legend_order:
        if group in groups_seen:
            patch = mpatches.Patch(color=GROUP_COLORS[group], label=GROUP_LABELS[group])
            legend_patches.append(patch)

    ax.legend(handles=legend_patches, loc='lower right', fontsize=9,
              framealpha=0.95, ncol=2, title='Breed Groups', title_fontsize=10)

    ax.text(0.5, -0.08,
            "Embark: 53.3% GSD  |  40.7% APBT  |  6.0% Supermutt (Chow, Golden)",
            transform=ax.transAxes, fontsize=10, ha='center', va='top',
            color='#333333', fontstyle='italic',
            bbox=dict(boxstyle='round,pad=0.3', facecolor='lightyellow', alpha=0.8))

    plt.tight_layout()
    focus_path = os.path.join(ADMIX_DIR, "bub_ancestry_key_k.png")
    fig.savefig(focus_path, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f"Saved focused plot: {focus_path}")

print("\nDone!")
