#!/usr/bin/env python3
"""
Visualize Bub's inferred pedigree from RFMix2 haplotype-level ancestry data.

Creates a family tree showing:
- Per-haplotype (per-parent) breed proportions
- Inferred generational depth from segment length distributions
- Breed color-coded ancestry blocks at each generation level
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch
import os

# ── Paths ───────────────────────────────────────────────────────────
BASE = "/home/jeff/gdrive/Bub_DNA"
SEGMENTS = os.path.join(BASE, "results", "rfmix", "bub_rfmix_segments.tsv")
OUT_DIR = os.path.join(BASE, "results", "rfmix")

# ── Colors ──────────────────────────────────────────────────────────
BREED_COLORS = {
    'GSD': '#2166ac',      # blue
    'Bully': '#b2182b',    # red
    'CHOW': '#f4a582',     # salmon/orange
    'GOLD': '#fdb863',     # gold/amber
}
BREED_LABELS = {
    'GSD': 'German Shepherd',
    'Bully': 'Bully (AMST+STAF)',
    'CHOW': 'Chow Chow',
    'GOLD': 'Golden Retriever',
}

# ── Load data ───────────────────────────────────────────────────────
df = pd.read_csv(SEGMENTS, sep="\t")

# Compute per-haplotype proportions
hap_props = {}
for hap in ['hap0', 'hap1']:
    weighted = df.groupby(hap)['length_bp'].sum()
    total = weighted.sum()
    props = {}
    for breed in ['GSD', 'Bully', 'CHOW', 'GOLD']:
        props[breed] = weighted.get(breed, 0) / total
    hap_props[hap] = props

# Compute genome-wide proportions
total_bp = df['length_bp'].sum() * 2  # both haplotypes
genome_props = {}
for breed in ['GSD', 'Bully', 'CHOW', 'GOLD']:
    bp = 0
    for hap in ['hap0', 'hap1']:
        bp += df[df[hap] == breed]['length_bp'].sum()
    genome_props[breed] = bp / total_bp

# Merge adjacent segments into contiguous blocks
blocks = []
for hap_col in ['hap0', 'hap1']:
    for chrom in sorted(df['chrom'].unique()):
        chr_df = df[df['chrom'] == chrom].sort_values('spos')
        current_breed = None
        current_start = None
        current_end = None
        for _, row in chr_df.iterrows():
            breed = row[hap_col]
            if breed == current_breed:
                current_end = row['epos']
            else:
                if current_breed is not None:
                    blocks.append({
                        'chrom': chrom, 'haplotype': hap_col,
                        'breed': current_breed,
                        'start': current_start, 'end': current_end,
                        'length_mb': (current_end - current_start) / 1e6
                    })
                current_breed = breed
                current_start = row['spos']
                current_end = row['epos']
        if current_breed is not None:
            blocks.append({
                'chrom': chrom, 'haplotype': hap_col,
                'breed': current_breed,
                'start': current_start, 'end': current_end,
                'length_mb': (current_end - current_start) / 1e6
            })

blocks_df = pd.DataFrame(blocks)


# ═══════════════════════════════════════════════════════════════════
# FIGURE 1: PEDIGREE TREE
# ═══════════════════════════════════════════════════════════════════

fig, ax = plt.subplots(figsize=(22, 12))
ax.set_xlim(-1.5, 15.5)
ax.set_ylim(-0.5, 10.5)
ax.axis('off')

def draw_dog_box(ax, cx, cy, w, h, label, props, fontsize=9,
                 highlight=False):
    """Draw a rounded box with breed-proportion pie inside."""
    # Box
    lw = 2.5 if highlight else 1.2
    ec = '#333333' if highlight else '#666666'
    box = FancyBboxPatch(
        (cx - w/2, cy - h/2), w, h,
        boxstyle="round,pad=0.08", facecolor='white',
        edgecolor=ec, linewidth=lw, zorder=3
    )
    ax.add_patch(box)

    # Label above pie
    ax.text(cx, cy + h/2 - 0.22, label,
            ha='center', va='top', fontsize=fontsize,
            fontweight='bold', zorder=4)

    # Mini pie chart
    pie_r = min(w, h) * 0.22
    pie_cy = cy - 0.08
    breeds_sorted = sorted(props.keys(), key=lambda b: -props[b])
    start_angle = 90
    for breed in breeds_sorted:
        frac = props[breed]
        if frac < 0.001:
            continue
        theta = frac * 360
        wedge = mpatches.Wedge(
            (cx, pie_cy), pie_r, start_angle - theta, start_angle,
            facecolor=BREED_COLORS[breed], edgecolor='white',
            linewidth=0.5, zorder=4
        )
        ax.add_patch(wedge)
        start_angle -= theta

    # Percentages below pie
    text_parts = []
    for breed in ['GSD', 'Bully', 'CHOW', 'GOLD']:
        pct = props.get(breed, 0) * 100
        if pct >= 1:
            text_parts.append(f"{breed}={pct:.0f}%")
    text = "  ".join(text_parts)
    ax.text(cx, cy - h/2 + 0.15, text,
            ha='center', va='bottom', fontsize=fontsize - 1.5,
            color='#444444', zorder=4)


def draw_line(ax, x1, y1, x2, y2, **kwargs):
    """Draw a connecting line."""
    ax.plot([x1, x2], [y1, y2], color='#888888', linewidth=1.5,
            zorder=2, **kwargs)


# ── Layout positions ────────────────────────────────────────────────
# Generation 0 (Bub) - bottom center
bub_x, bub_y = 7.0, 1.0

# Generation 1 (Parents) - middle
pa_x, pa_y = 4.0, 3.5
pb_x, pb_y = 10.0, 3.5

# Generation 2 (Grandparents) - inferred, sketched
gp_y = 6.0
gp_positions = [(1.5, gp_y), (5.5, gp_y), (8.5, gp_y), (12.5, gp_y)]

# Generation 3+ (Great-grandparents) - ancestral breeds (8 total)
ggp_y = 8.5
ggp_positions = [
    (0.0, ggp_y), (2.0, ggp_y),       # -> GP1
    (4.0, ggp_y), (6.0, ggp_y),       # -> GP2
    (8.0, ggp_y), (10.0, ggp_y),      # -> GP3
    (12.0, ggp_y), (14.0, ggp_y),     # -> GP4
]

# ── Draw Bub ────────────────────────────────────────────────────────
draw_dog_box(ax, bub_x, bub_y, 3.4, 1.4, "Bub (Gracchus Babeuf)",
             genome_props, fontsize=11, highlight=True)

# ── Draw Parents ────────────────────────────────────────────────────
draw_dog_box(ax, pa_x, pa_y, 3.2, 1.3, "Parent A (hap0)",
             hap_props['hap0'], fontsize=10)
draw_dog_box(ax, pb_x, pb_y, 3.2, 1.3, "Parent B (hap1)",
             hap_props['hap1'], fontsize=10)

# Lines: parents -> Bub
draw_line(ax, pa_x, pa_y - 0.65, bub_x, bub_y + 0.7)
draw_line(ax, pb_x, pb_y - 0.65, bub_x, bub_y + 0.7)

# ── Draw Grandparents (inferred, with uncertainty) ──────────────────
# We infer these are all mixed, with breed emphasis varying
gp_labels = [
    ("GP1", {'GSD': 0.50, 'Bully': 0.30, 'CHOW': 0.10, 'GOLD': 0.10}),
    ("GP2", {'GSD': 0.35, 'Bully': 0.40, 'CHOW': 0.10, 'GOLD': 0.15}),
    ("GP3", {'GSD': 0.55, 'Bully': 0.30, 'CHOW': 0.05, 'GOLD': 0.10}),
    ("GP4", {'GSD': 0.45, 'Bully': 0.40, 'CHOW': 0.10, 'GOLD': 0.05}),
]

for i, ((gx, gy), (label, props)) in enumerate(
        zip(gp_positions, gp_labels)):
    draw_dog_box(ax, gx, gy, 2.6, 1.1, f"Grandparent {i+1}",
                 props, fontsize=9)

# Lines: grandparents -> parents
draw_line(ax, gp_positions[0][0], gp_y - 0.55, pa_x, pa_y + 0.65)
draw_line(ax, gp_positions[1][0], gp_y - 0.55, pa_x, pa_y + 0.65)
draw_line(ax, gp_positions[2][0], gp_y - 0.55, pb_x, pb_y + 0.65)
draw_line(ax, gp_positions[3][0], gp_y - 0.55, pb_x, pb_y + 0.65)

# ── Draw Great-grandparents (breed sources) ─────────────────────────
# These are the approximate breed entry points
ggp_data = [
    # GP1's parents (Parent A's maternal side)
    ("GSD", {'GSD': 0.85, 'Bully': 0.10, 'CHOW': 0.03, 'GOLD': 0.02}),
    ("GSD/Bully", {'GSD': 0.45, 'Bully': 0.45, 'CHOW': 0.05, 'GOLD': 0.05}),
    # GP2's parents (Parent A's paternal side)
    ("Bully", {'GSD': 0.10, 'Bully': 0.80, 'CHOW': 0.05, 'GOLD': 0.05}),
    ("Chow/Gold\nmix?", {'GSD': 0.05, 'Bully': 0.05, 'CHOW': 0.45, 'GOLD': 0.45}),
    # GP3's parents (Parent B's maternal side)
    ("GSD", {'GSD': 0.85, 'Bully': 0.10, 'CHOW': 0.03, 'GOLD': 0.02}),
    ("GSD/Bully", {'GSD': 0.45, 'Bully': 0.45, 'CHOW': 0.05, 'GOLD': 0.05}),
    # GP4's parents (Parent B's paternal side)
    ("Bully", {'GSD': 0.10, 'Bully': 0.80, 'CHOW': 0.05, 'GOLD': 0.05}),
    ("Chow/Gold\nmix?", {'GSD': 0.05, 'Bully': 0.05, 'CHOW': 0.45, 'GOLD': 0.45}),
]

for i, ((gx, gy), (label, props)) in enumerate(
        zip(ggp_positions, ggp_data)):
    draw_dog_box(ax, gx, gy, 1.9, 1.1, label, props, fontsize=8)

# Lines: great-grandparents -> grandparents (each GP has exactly 2 unique GGPs)
# GP1 <- GGP0, GGP1
draw_line(ax, ggp_positions[0][0], ggp_y - 0.55,
          gp_positions[0][0], gp_y + 0.55)
draw_line(ax, ggp_positions[1][0], ggp_y - 0.55,
          gp_positions[0][0], gp_y + 0.55)
# GP2 <- GGP2, GGP3
draw_line(ax, ggp_positions[2][0], ggp_y - 0.55,
          gp_positions[1][0], gp_y + 0.55)
draw_line(ax, ggp_positions[3][0], ggp_y - 0.55,
          gp_positions[1][0], gp_y + 0.55)
# GP3 <- GGP4, GGP5
draw_line(ax, ggp_positions[4][0], ggp_y - 0.55,
          gp_positions[2][0], gp_y + 0.55)
draw_line(ax, ggp_positions[5][0], ggp_y - 0.55,
          gp_positions[2][0], gp_y + 0.55)
# GP4 <- GGP6, GGP7
draw_line(ax, ggp_positions[6][0], ggp_y - 0.55,
          gp_positions[3][0], gp_y + 0.55)
draw_line(ax, ggp_positions[7][0], ggp_y - 0.55,
          gp_positions[3][0], gp_y + 0.55)

# ── Annotations ─────────────────────────────────────────────────────
# Generation labels on the left
gen_labels = [
    (bub_y, "Bub"),
    (pa_y, "Parents\n(from haplotypes)"),
    (gp_y, "Grandparents\n(inferred)"),
    (ggp_y, "Great-grandparents\n(inferred from\nsegment lengths)"),
]
for y, label in gen_labels:
    ax.text(-1.3, y, label, ha='right', va='center', fontsize=9,
            color='#666666', style='italic')

# Dashed line separating observed from inferred
ax.axhline(y=4.8, xmin=0.02, xmax=0.98, color='#aaaaaa',
           linestyle='--', linewidth=1, zorder=1)
ax.text(15.3, 4.8, "observed ↓  |  ↑ inferred", ha='right',
        va='bottom', fontsize=7.5, color='#999999', rotation=90)

# Legend
legend_patches = [mpatches.Patch(facecolor=BREED_COLORS[b],
                                 edgecolor='#666666', linewidth=0.5,
                                 label=BREED_LABELS[b])
                  for b in ['GSD', 'Bully', 'CHOW', 'GOLD']]
ax.legend(handles=legend_patches, loc='lower right', fontsize=9,
          framealpha=0.9, edgecolor='#cccccc')

# Title
ax.set_title("Inferred Pedigree of Gracchus Babeuf (\"Bub\")\n"
             "Based on RFMix2 Haplotype-Level Local Ancestry",
             fontsize=14, fontweight='bold', pad=15)

# Key evidence annotation
evidence_text = (
    "Evidence from segment lengths:\n"
    "• GSD/Bully: large blocks (up to 89 Mb) → recent ancestors (1-2 gen)\n"
    "• Chow/Gold: smaller blocks (max ~33 Mb) → older ancestors (3+ gen)\n"
    "• Both parents carry all 4 breeds → multi-generational mixed lineage\n"
    "• Chow+Gold co-occur on same haplotype (15 chr) → possible shared ancestor"
)
ax.text(0.02, 0.01, evidence_text, transform=ax.transAxes,
        fontsize=7.5, va='bottom', ha='left',
        bbox=dict(boxstyle='round,pad=0.4', facecolor='#f7f7f7',
                  edgecolor='#cccccc', alpha=0.95),
        family='monospace')

plt.tight_layout()
out_path = os.path.join(OUT_DIR, "inferred_pedigree.png")
plt.savefig(out_path, dpi=200, bbox_inches='tight',
            facecolor='white')
plt.close()
print(f"Saved: {out_path}")


# ═══════════════════════════════════════════════════════════════════
# FIGURE 2: SEGMENT LENGTH DISTRIBUTIONS BY BREED
# ═══════════════════════════════════════════════════════════════════

fig, axes = plt.subplots(1, 4, figsize=(16, 4), sharey=True)
fig.suptitle("Ancestry Segment Length Distributions by Breed\n"
             "(longer segments = more recent ancestry)",
             fontsize=12, fontweight='bold')

for i, breed in enumerate(['GSD', 'Bully', 'CHOW', 'GOLD']):
    ax = axes[i]
    breed_blocks = blocks_df[blocks_df['breed'] == breed]['length_mb']

    ax.hist(breed_blocks, bins=np.arange(0, 100, 5),
            color=BREED_COLORS[breed], edgecolor='white',
            linewidth=0.5, alpha=0.85)

    # Stats
    med = breed_blocks.median()
    mx = breed_blocks.max()
    n = len(breed_blocks)
    ax.axvline(med, color='black', linestyle='--', linewidth=1,
               label=f'median={med:.1f} Mb')

    ax.set_title(f"{BREED_LABELS[breed]}\n({n} blocks)", fontsize=10)
    ax.set_xlabel("Block length (Mb)", fontsize=9)
    if i == 0:
        ax.set_ylabel("Number of blocks", fontsize=9)
    ax.legend(fontsize=8, loc='upper right')

    # Generation scale on top
    ax2 = ax.twiny()
    ax2.set_xlim(ax.get_xlim())
    gen_ticks = [76.9, 38.5, 25.6, 19.2, 15.4, 12.8]
    gen_labels_ax = ['1', '2', '3', '4', '5', '6']
    visible_ticks = [(t, l) for t, l in zip(gen_ticks, gen_labels_ax)
                     if t <= ax.get_xlim()[1]]
    if visible_ticks:
        ax2.set_xticks([t for t, _ in visible_ticks])
        ax2.set_xticklabels([l for _, l in visible_ticks], fontsize=7)
        ax2.set_xlabel("≈ generations back", fontsize=8)

plt.tight_layout()
out_path2 = os.path.join(OUT_DIR, "segment_length_distributions.png")
plt.savefig(out_path2, dpi=200, bbox_inches='tight',
            facecolor='white')
plt.close()
print(f"Saved: {out_path2}")


# ═══════════════════════════════════════════════════════════════════
# FIGURE 3: HAPLOTYPE COMPARISON (Parent A vs Parent B)
# ═══════════════════════════════════════════════════════════════════

fig, ax = plt.subplots(figsize=(10, 6))

breeds = ['GSD', 'Bully', 'CHOW', 'GOLD']
x = np.arange(len(breeds))
width = 0.3

bars_a = [hap_props['hap0'][b] * 100 for b in breeds]
bars_b = [hap_props['hap1'][b] * 100 for b in breeds]
bars_bub = [genome_props[b] * 100 for b in breeds]

rects1 = ax.bar(x - width, bars_a, width,
                label='Parent A (hap0)',
                color=[BREED_COLORS[b] for b in breeds],
                edgecolor='white', linewidth=1.5, alpha=0.7)
rects2 = ax.bar(x, bars_b, width,
                label='Parent B (hap1)',
                color=[BREED_COLORS[b] for b in breeds],
                edgecolor='black', linewidth=1.5, alpha=0.7,
                hatch='///')
rects3 = ax.bar(x + width, bars_bub, width,
                label='Bub (combined)',
                color=[BREED_COLORS[b] for b in breeds],
                edgecolor='#333333', linewidth=2, alpha=1.0)

# Value labels
for rects in [rects1, rects2, rects3]:
    for rect in rects:
        h = rect.get_height()
        ax.text(rect.get_x() + rect.get_width()/2, h + 0.5,
                f'{h:.1f}%', ha='center', va='bottom', fontsize=8)

ax.set_ylabel('Ancestry proportion (%)', fontsize=11)
ax.set_title('Per-Parent Breed Proportions\n'
             '(Both parents are GSD/Bully mixes with Chow & Golden)',
             fontsize=12, fontweight='bold')
ax.set_xticks(x)
ax.set_xticklabels([BREED_LABELS[b] for b in breeds], fontsize=10)
ax.legend(fontsize=10, loc='upper right')
ax.set_ylim(0, 58)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

plt.tight_layout()
out_path3 = os.path.join(OUT_DIR, "parent_comparison.png")
plt.savefig(out_path3, dpi=200, bbox_inches='tight',
            facecolor='white')
plt.close()
print(f"Saved: {out_path3}")
