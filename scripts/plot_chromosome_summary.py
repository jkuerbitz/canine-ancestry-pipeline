#!/usr/bin/env python3
"""
Summarize chromosome painting results: total breed proportions from local ancestry
and comparison with ADMIXTURE and Embark results.
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import os

BASE = "/home/jeff/gdrive/Bub_DNA"
LAI_FILE = os.path.join(BASE, "results", "local_ancestry", "bub_local_ancestry_calls.tsv")
OUT_DIR = os.path.join(BASE, "results", "local_ancestry")

# ── Load local ancestry calls ─────────────────────────────────────────
print("Loading local ancestry calls...")
df = pd.read_csv(LAI_FILE, sep='\t')
print(f"  Loaded {len(df)} SNP calls across {df['chr'].nunique()} chromosomes")

# ── Genome-wide proportions ───────────────────────────────────────────
total_snps = len(df)
ancestry_counts = df['ancestry'].value_counts()
ancestry_pct = (ancestry_counts / total_snps * 100).sort_values(ascending=False)

print("\nGenome-wide local ancestry proportions:")
for anc, pct in ancestry_pct.items():
    print(f"  {anc}: {pct:.1f}% ({ancestry_counts[anc]:,} SNPs)")

# ── Per-chromosome proportions ────────────────────────────────────────
chr_props = df.groupby('chr')['ancestry'].value_counts().unstack(fill_value=0)
chr_props_pct = chr_props.div(chr_props.sum(axis=1), axis=0) * 100

# ── Color scheme ──────────────────────────────────────────────────────
COLORS = {
    'GSD': '#2166ac',
    'Bully': '#d6604d',
    'CHOW': '#9970ab',
    'GOLD': '#1b7837',
}

LABELS = {
    'GSD': 'German Shepherd Dog',
    'Bully': 'Am. Pit Bull Terrier (AMST+STAF)',
    'CHOW': 'Chow Chow',
    'GOLD': 'Golden Retriever',
}

# ── Figure 1: Overall breed proportions comparison ────────────────────
fig, axes = plt.subplots(1, 3, figsize=(16, 6))

# Panel A: Local Ancestry (chromosome painting)
ax = axes[0]
ancestries = ['GSD', 'Bully', 'CHOW', 'GOLD']
lai_values = [ancestry_pct.get(a, 0) for a in ancestries]
lai_colors = [COLORS[a] for a in ancestries]
bars = ax.barh(range(len(ancestries)), lai_values, color=lai_colors, height=0.6)
ax.set_yticks(range(len(ancestries)))
ax.set_yticklabels([LABELS[a] for a in ancestries], fontsize=10)
ax.set_xlabel('Percentage (%)', fontsize=11)
ax.set_title('Local Ancestry\n(Chromosome Painting)', fontsize=12, fontweight='bold')
ax.set_xlim(0, 60)
ax.invert_yaxis()
for bar, val in zip(bars, lai_values):
    ax.text(bar.get_width() + 0.5, bar.get_y() + bar.get_height()/2,
            f'{val:.1f}%', va='center', fontsize=10, fontweight='bold')

# Panel B: ADMIXTURE K=30 weighted loadings
ax = axes[1]
admix_values = [36.3, 13.9, 6.9, 4.7]  # GSD, AMST+STAF combined, CHOW, GOLD at K=30
bars = ax.barh(range(len(ancestries)), admix_values, color=lai_colors, height=0.6)
ax.set_yticks(range(len(ancestries)))
ax.set_yticklabels([LABELS[a] for a in ancestries], fontsize=10)
ax.set_xlabel('Percentage (%)', fontsize=11)
ax.set_title('ADMIXTURE K=30\n(Weighted Breed Loadings)', fontsize=12, fontweight='bold')
ax.set_xlim(0, 60)
ax.invert_yaxis()
for bar, val in zip(bars, admix_values):
    ax.text(bar.get_width() + 0.5, bar.get_y() + bar.get_height()/2,
            f'{val:.1f}%', va='center', fontsize=10, fontweight='bold')

# Panel C: Embark
ax = axes[2]
embark_values = [53.3, 40.7, 3.0, 3.0]  # GSD, APBT, Chow trace, Golden trace
embark_labels_extra = ['53.3%', '40.7%', '~3%*', '~3%*']
bars = ax.barh(range(len(ancestries)), embark_values, color=lai_colors, height=0.6)
ax.set_yticks(range(len(ancestries)))
ax.set_yticklabels([LABELS[a] for a in ancestries], fontsize=10)
ax.set_xlabel('Percentage (%)', fontsize=11)
ax.set_title("Embark\n(Proprietary Algorithm)", fontsize=12, fontweight='bold')
ax.set_xlim(0, 60)
ax.invert_yaxis()
for bar, val, lbl in zip(bars, embark_values, embark_labels_extra):
    ax.text(bar.get_width() + 0.5, bar.get_y() + bar.get_height()/2,
            lbl, va='center', fontsize=10, fontweight='bold')

fig.suptitle("Bub's Breed Composition: Three Independent Methods Compared",
             fontsize=14, fontweight='bold', y=1.02)

# Footnote
fig.text(0.5, -0.04,
         "*Embark reports 6% Supermutt with Chow Chow and Golden Retriever traces (exact split unknown)\n"
         "Local Ancestry uses sliding-window genotype similarity | ADMIXTURE uses weighted breed loadings at K=30",
         ha='center', fontsize=8, fontstyle='italic', color='gray')

plt.tight_layout()
out1 = os.path.join(OUT_DIR, "breed_comparison_3methods.png")
fig.savefig(out1, dpi=150, bbox_inches='tight')
plt.close(fig)
print(f"\nSaved: {out1}")

# ── Figure 2: Clean pie chart of local ancestry ──────────────────────
fig, ax = plt.subplots(figsize=(8, 8))
sizes = [ancestry_pct.get(a, 0) for a in ancestries]
explode = (0.03, 0.03, 0.03, 0.03)
wedges, texts, autotexts = ax.pie(
    sizes, explode=explode, labels=None,
    colors=lai_colors, autopct='%1.1f%%',
    shadow=False, startangle=90, pctdistance=0.75,
    textprops={'fontsize': 14, 'fontweight': 'bold'}
)
# White text on dark wedges
for at in autotexts:
    at.set_color('white')

ax.legend(
    [f"{LABELS[a]}" for a in ancestries],
    loc='lower center', bbox_to_anchor=(0.5, -0.08),
    fontsize=11, ncol=2, frameon=False
)
ax.set_title("Bub's Genome: Local Ancestry Proportions\n(Based on Chromosome Painting)",
             fontsize=14, fontweight='bold', pad=20)

out2 = os.path.join(OUT_DIR, "breed_proportions_pie.png")
fig.savefig(out2, dpi=150, bbox_inches='tight')
plt.close(fig)
print(f"Saved: {out2}")

# ── Save text summary ─────────────────────────────────────────────────
summary_path = os.path.join(OUT_DIR, "local_ancestry_summary.txt")
with open(summary_path, 'w') as f:
    f.write("=" * 60 + "\n")
    f.write("Local Ancestry Inference Summary: Gracchus Babeuf\n")
    f.write("=" * 60 + "\n\n")
    f.write("Method: Sliding-window genotype similarity (100 SNPs, step 25)\n")
    f.write("Reference populations: GSD (10), AMST+STAF as 'Bully' (16), CHOW (10), GOLD (10)\n")
    f.write(f"Total SNPs analyzed: {total_snps:,}\n")
    f.write(f"Chromosomes: {df['chr'].nunique()}\n\n")

    f.write("Genome-wide Ancestry Proportions:\n")
    f.write("-" * 40 + "\n")
    for anc in ancestries:
        pct = ancestry_pct.get(anc, 0)
        cnt = ancestry_counts.get(anc, 0)
        f.write(f"  {LABELS[anc]:>45s}: {pct:5.1f}% ({cnt:>6,} SNPs)\n")

    f.write(f"\n{'Total':>47s}: 100.0% ({total_snps:>6,} SNPs)\n")

    f.write("\n\nPer-Chromosome Proportions:\n")
    f.write("-" * 60 + "\n")
    f.write(f"{'Chr':>5s}  {'GSD':>6s}  {'Bully':>6s}  {'CHOW':>6s}  {'GOLD':>6s}  {'SNPs':>6s}\n")
    f.write("-" * 60 + "\n")
    for chrom in sorted(chr_props_pct.index):
        snp_count = chr_props.loc[chrom].sum()
        vals = [chr_props_pct.loc[chrom].get(a, 0) for a in ancestries]
        f.write(f"  {chrom:>3d}  {vals[0]:5.1f}%  {vals[1]:5.1f}%  {vals[2]:5.1f}%  {vals[3]:5.1f}%  {snp_count:>6.0f}\n")

    f.write("\n" + "=" * 60 + "\n")
    f.write("Comparison with Other Methods:\n")
    f.write("-" * 60 + "\n")
    f.write(f"{'Method':>20s}  {'GSD':>6s}  {'Bully':>6s}  {'CHOW':>6s}  {'GOLD':>6s}\n")
    f.write("-" * 60 + "\n")
    f.write(f"{'Local Ancestry':>20s}  {lai_values[0]:5.1f}%  {lai_values[1]:5.1f}%  {lai_values[2]:5.1f}%  {lai_values[3]:5.1f}%\n")
    f.write(f"{'ADMIXTURE K=30':>20s}  {admix_values[0]:5.1f}%  {admix_values[1]:5.1f}%  {admix_values[2]:5.1f}%  {admix_values[3]:5.1f}%\n")
    f.write(f"{'Embark':>20s}  53.3%  40.7%   ~3%*   ~3%*\n")
    f.write("\n*Embark reports 6% Supermutt with Chow Chow and Golden Retriever traces\n")
    f.write("=" * 60 + "\n")

print(f"Saved: {summary_path}")
print("\nDone!")
