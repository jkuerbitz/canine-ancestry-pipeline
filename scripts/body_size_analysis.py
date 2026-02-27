#!/usr/bin/env python3
"""
Body Size Loci Analysis for Bub (Gracchus Babeuf)
==================================================
Loads Embark genotype calls for the 5 major canine body size loci,
classifies each as Large/Intermediate/Small based on allele dosage,
computes total large-allele count, and compares predicted vs actual
weight in breed context.

Outputs:
  - results/traits/body_size_alleles.png  (allele chart + weight number line)
  - results/traits/body_size_summary.txt  (locus table + interpretation)
"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import pandas as pd
from pathlib import Path
from datetime import date

# ── Paths ─────────────────────────────────────────────────────────────────
PROJECT = Path("/home/jeff/gdrive/Bub_DNA")
EMBARK_XLSX = PROJECT / "Embark_Download" / "Embark-full-results-data-31220412002563.xlsx"
OUT_DIR = PROJECT / "results" / "traits"
OUT_DIR.mkdir(parents=True, exist_ok=True)
OUT_PNG = OUT_DIR / "body_size_alleles.png"
OUT_TXT = OUT_DIR / "body_size_summary.txt"

TODAY = date.today().isoformat()

# ── Size loci definitions ─────────────────────────────────────────────────
SIZE_LOCI = [
    {"embark_name": "Body Size 1", "gene": "IGF1", "chr": 15, "position_mb": 41.2,
     "effect": "Largest single size effect (~15+ lbs)", "large_allele": "N", "small_allele": "T"},
    {"embark_name": "Body Size 2", "gene": "LCORL/NCAPG", "chr": 3, "position_mb": 91.0,
     "effect": "Height / leg length", "large_allele": "G", "small_allele": "A"},
    {"embark_name": "Body Size 3", "gene": "STC2", "chr": 4, "position_mb": 39.2,
     "effect": "Size modifier", "large_allele": "T", "small_allele": "A"},
    {"embark_name": "Body Size 4", "gene": "GHR", "chr": 4, "position_mb": 67.0,
     "effect": "Growth hormone receptor", "large_allele": "G", "small_allele": "A"},
    {"embark_name": "Body Size 5", "gene": "HMGA2", "chr": 10, "position_mb": 8.1,
     "effect": "Toy / small body size", "large_allele": "C", "small_allele": "T"},
]

# ── Morphology traits to extract ──────────────────────────────────────────
MORPHOLOGY_TRAITS = {
    "Muzzle Length": {"normal_geno": "CC", "description": "Normal"},
    "Back Muscling & Bulk (Large Breed)": {"normal_geno": "CC", "description": "Normal"},
    "Tail Length": {"normal_geno": "CC", "description": "Normal bobtail-free"},
    "Hind Dew Claws": {"normal_geno": "CC", "description": "Normal, no extra dew claws"},
}

# ── Breed weight context ──────────────────────────────────────────────────
BREED_CONTEXT = {
    "GSD typical (male)":  (65, 90),
    "APBT typical (male)": (35, 60),
    "Expected mix range":  (50, 75),
}
EMBARK_PREDICTED = 65.65
ACTUAL_WEIGHT = 70.0

# ── 1. Load Embark data ──────────────────────────────────────────────────
print("=" * 70)
print("Body Size Loci Analysis for Bub (Gracchus Babeuf)")
print("=" * 70)
print()

print("Loading Embark data...")
df = pd.read_excel(EMBARK_XLSX)
print(f"  Total rows: {len(df)}")
print(f"  Columns: {list(df.columns)}")

traits = df[df["category"] == "Trait"].copy()
stats = df[df["category"] == "Genetic Stats"].copy()
print(f"  Trait rows: {len(traits)}")
print(f"  Genetic Stats rows: {len(stats)}")
print()

# Build lookup dicts
trait_lookup = dict(zip(traits["name"], traits["value"]))
stats_lookup = dict(zip(stats["name"], stats["value"]))

# ── 2. Extract predicted weight ──────────────────────────────────────────
predicted_weight_str = stats_lookup.get("Predicted Adult Weight", None)
assert predicted_weight_str is not None, "Could not find 'Predicted Adult Weight' in Genetic Stats"
print(f"Embark Predicted Adult Weight: {predicted_weight_str}")

# Parse numeric value
predicted_weight_lbs = float(predicted_weight_str.replace("lbs", "").strip())
prediction_error = abs(ACTUAL_WEIGHT - predicted_weight_lbs)
prediction_error_pct = (prediction_error / predicted_weight_lbs) * 100
print(f"Actual weight: ~{ACTUAL_WEIGHT:.0f} lbs")
print(f"Prediction error: ~{prediction_error:.2f} lbs ({prediction_error_pct:.1f}%)")
print()

# ── 3. Extract and classify body size genotypes ──────────────────────────
print("Body Size Loci:")
print("-" * 70)
print(f"{'Locus':<10} {'Gene':<12} {'Chr':<5} {'Genotype':<10} {'Alleles':<18} {'Class':<10} {'Effect'}")
print("-" * 70)

locus_results = []
total_large = 0

for locus in SIZE_LOCI:
    name = locus["embark_name"]
    gene = locus["gene"]
    chrom = locus["chr"]
    large = locus["large_allele"]
    small = locus["small_allele"]
    effect = locus["effect"]

    # Extract genotype from Embark
    genotype = trait_lookup.get(name, None)
    assert genotype is not None, f"Could not find '{name}' in Embark Trait data"
    assert len(genotype) == 2, f"Unexpected genotype format for {name}: {genotype}"

    # Count large allele copies
    n_large = sum(1 for a in genotype if a == large)
    n_small = sum(1 for a in genotype if a == small)

    # Classify
    if n_large == 2:
        size_class = "Large"
        allele_desc = "Large/Large"
    elif n_large == 1:
        size_class = "Intermediate"
        allele_desc = "Large/Small"
    else:
        size_class = "Small"
        allele_desc = "Small/Small"

    total_large += n_large

    result = {
        "locus_name": name,
        "gene": gene,
        "chr": chrom,
        "position_mb": locus["position_mb"],
        "genotype": genotype,
        "n_large": n_large,
        "size_class": size_class,
        "allele_desc": allele_desc,
        "effect": effect,
        "large_allele": large,
        "small_allele": small,
    }
    locus_results.append(result)

    print(f"{name:<10} {gene:<12} {chrom:<5} {genotype:<10} {allele_desc:<18} {size_class:<10} {effect}")

print("-" * 70)
print()

# ── 4. Overall size classification ───────────────────────────────────────
max_large = len(SIZE_LOCI) * 2  # 10
if total_large >= 8:
    overall_class = "Large"
elif total_large >= 5:
    overall_class = "Medium-Large"
elif total_large >= 3:
    overall_class = "Medium"
else:
    overall_class = "Small"

print(f"Total large allele copies: {total_large}/{max_large}")
print(f"Overall size class: {overall_class}")
print()

# ── 5. Extract morphology traits ─────────────────────────────────────────
print("Additional Morphology Traits:")
print("-" * 50)

morph_results = {}
for trait_name, info in MORPHOLOGY_TRAITS.items():
    value = trait_lookup.get(trait_name, None)
    if value is not None:
        morph_results[trait_name] = {"genotype": value, "description": info["description"]}
        print(f"  {trait_name}: {value} ({info['description']})")
    else:
        print(f"  {trait_name}: NOT FOUND")

print()

# ── 6. Breed context ─────────────────────────────────────────────────────
print("Breed Context:")
print("-" * 50)
for label, (lo, hi) in BREED_CONTEXT.items():
    print(f"  {label + ':':<25} {lo}-{hi} lbs")
print(f"  {'Embark prediction:':<25} {predicted_weight_lbs} lbs")
print(f"  {'Actual weight:':<25} ~{ACTUAL_WEIGHT:.0f} lbs")
print()

# ── 7. Generate figure ───────────────────────────────────────────────────
print("Generating figure...")

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 8), height_ratios=[3, 2])

# ── Top panel: Body size allele chart ──────────────────────────────────
y_positions = list(range(len(locus_results)))
y_labels = []

for i, res in enumerate(locus_results):
    y = len(locus_results) - 1 - i  # Plot from top to bottom
    gene = res["gene"]
    chrom = res["chr"]
    genotype = res["genotype"]
    n_large = res["n_large"]
    size_class = res["size_class"]

    y_labels.append(f"{gene} (chr{chrom})")

    # Draw 2 segments for the 2 allele copies
    for j in range(2):
        x_start = j * 1.1  # Small gap between alleles
        if n_large == 2:
            color = "#3274A1"  # Blue for large
        elif n_large == 0:
            color = "#E1812C"  # Red for small
        else:
            # Heterozygous: first allele large, second small
            color = "#3274A1" if j == 0 else "#E1812C"

        ax1.barh(y, 1.0, left=x_start, height=0.6, color=color,
                 edgecolor="white", linewidth=1.5)

    # Annotate with genotype and size class on right
    ax1.text(2.6, y, f"{genotype}  ({size_class})",
             va="center", ha="left", fontsize=11, fontweight="bold")

ax1.set_yticks(list(range(len(locus_results))))
ax1.set_yticklabels(y_labels[::-1], fontsize=11)
ax1.set_xlim(-0.3, 5.5)
ax1.set_xticks([])
ax1.set_title(f"Bub's Body Size Alleles — {total_large}/{max_large} Large Allele Copies",
              fontsize=13, fontweight="bold", pad=12)
ax1.spines["top"].set_visible(False)
ax1.spines["right"].set_visible(False)
ax1.spines["bottom"].set_visible(False)

# Legend for alleles
legend_elements = [
    mpatches.Patch(facecolor="#3274A1", edgecolor="white", label="Large allele"),
    mpatches.Patch(facecolor="#E1812C", edgecolor="white", label="Small allele"),
]
ax1.legend(handles=legend_elements, loc="lower right", fontsize=10,
           framealpha=0.9)

# ── Bottom panel: Weight number line ───────────────────────────────────
# Order: GSD at top, Expected mix in middle, APBT at bottom
breed_order = [
    ("APBT typical (male)", (35, 60), "#E1812C"),
    ("Expected mix range",  (50, 75), "#AAAAAA"),
    ("GSD typical (male)",  (65, 90), "#3274A1"),
]
bar_height = 0.5
marker_y = len(breed_order)  # Place markers above the bars

for y_pos, (label, (lo, hi), color) in enumerate(breed_order):
    ax2.barh(y_pos, hi - lo, left=lo, height=bar_height,
             color=color, alpha=0.7, edgecolor="none", label=label)
    text_color = "black" if label == "Expected mix range" else "white"
    ax2.text(lo + (hi - lo) / 2, y_pos, label,
             ha="center", va="center", fontsize=9, fontweight="bold",
             color=text_color)

# Embark prediction marker (on its own row above the bars)
ax2.plot(predicted_weight_lbs, marker_y, marker="D", color="#E8B931", markersize=14,
         markeredgecolor="black", markeredgewidth=1.0, zorder=5,
         label=f"Embark prediction ({predicted_weight_lbs} lbs)")
ax2.annotate(f"{predicted_weight_lbs} lbs", (predicted_weight_lbs, marker_y),
             textcoords="offset points", xytext=(0, 12), ha="center",
             fontsize=9, fontweight="bold", color="#B8860B")

# Actual weight marker
ax2.plot(ACTUAL_WEIGHT, marker_y, marker="*", color="#3CB371", markersize=18,
         markeredgecolor="black", markeredgewidth=0.8, zorder=5,
         label=f"Actual weight (~{ACTUAL_WEIGHT:.0f} lbs)")
ax2.annotate(f"~{ACTUAL_WEIGHT:.0f} lbs", (ACTUAL_WEIGHT, marker_y),
             textcoords="offset points", xytext=(0, -15), ha="center",
             fontsize=9, fontweight="bold", color="#2E8B57")

# Vertical reference lines from markers down through the bars
for x_val, color, ls in [(predicted_weight_lbs, "#E8B931", "--"),
                          (ACTUAL_WEIGHT, "#3CB371", "--")]:
    ax2.axvline(x_val, color=color, linestyle=ls, linewidth=1.0, alpha=0.5, zorder=1)

ax2.set_xlim(25, 100)
ax2.set_ylim(-0.5, marker_y + 0.8)
ax2.set_yticks([])
ax2.set_xlabel("Weight (lbs)", fontsize=11)
ax2.set_title("Weight in Breed Context", fontsize=13, fontweight="bold", pad=12)
ax2.spines["top"].set_visible(False)
ax2.spines["right"].set_visible(False)
ax2.spines["left"].set_visible(False)
ax2.legend(loc="upper right", fontsize=9, framealpha=0.9)

plt.tight_layout()
fig.savefig(OUT_PNG, dpi=150, bbox_inches="tight")
plt.close()
print(f"  Saved: {OUT_PNG}")

# ── 8. Generate summary text ─────────────────────────────────────────────
print("Generating summary text...")

lines = []
lines.append(f"# Bub (Gracchus Babeuf) — Body Size Loci Analysis")
lines.append(f"# Generated: {TODAY}")
lines.append(f"#")
lines.append(f"# Embark Predicted Weight: {predicted_weight_lbs} lbs")
lines.append(f"# Actual Weight: ~{ACTUAL_WEIGHT:.0f} lbs")
lines.append(f"# Prediction Error: ~{prediction_error:.2f} lbs ({prediction_error_pct:.1f}%)")
lines.append(f"#")
lines.append(f"# Large Allele Count: {total_large}/{max_large}")
lines.append(f"# Size Class: {overall_class}")
lines.append(f"#")
lines.append(f"# {'Locus':<10} {'Gene':<12} {'Chr':<5} {'Genotype':<10} {'Alleles':<18} {'Size Class'}")
for res in locus_results:
    lines.append(f"# {res['locus_name']:<10} {res['gene']:<12} {res['chr']:<5} "
                 f"{res['genotype']:<10} {res['allele_desc']:<18} {res['size_class']}")
lines.append(f"#")
lines.append(f"# Breed Context:")
for label, (lo, hi) in BREED_CONTEXT.items():
    lines.append(f"#   {label + ':':<25} {lo}-{hi} lbs")
lines.append(f"#   {'Embark prediction:':<25} {predicted_weight_lbs} lbs")
lines.append(f"#   {'Actual weight:':<25} ~{ACTUAL_WEIGHT:.0f} lbs")
lines.append(f"#")
lines.append(f"# Interpretation: All 5 major body size loci carry homozygous large alleles.")
lines.append(f"# This is expected given Bub's breeds: both GSD and APBT segregate")
lines.append(f"# predominantly large alleles at these loci. His actual weight (70 lbs)")
lines.append(f"# is within the expected range and close to Embark's prediction.")
lines.append(f"#")
lines.append(f"# Additional Morphology Traits:")
# Use short display names for cleaner output
morph_display = {
    "Muzzle Length": ("Muzzle Length", "Normal"),
    "Back Muscling & Bulk (Large Breed)": ("Back Muscling", "Normal"),
    "Tail Length": ("Tail Length", "Normal bobtail-free"),
    "Hind Dew Claws": ("Hind Dew Claws", "Normal, no extra dew claws"),
}
for trait_name, (display_name, desc) in morph_display.items():
    if trait_name in morph_results:
        geno = morph_results[trait_name]["genotype"]
        lines.append(f"#   {display_name}: {geno} ({desc})")

summary_text = "\n".join(lines) + "\n"
OUT_TXT.write_text(summary_text)
print(f"  Saved: {OUT_TXT}")

# ── Done ──────────────────────────────────────────────────────────────────
print()
print("=" * 70)
print("Body Size Loci Analysis complete.")
print("=" * 70)
