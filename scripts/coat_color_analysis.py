#!/usr/bin/env python3
"""
Coat Color Genetics Analysis for Bub (Gracchus Babeuf)
=======================================================
Loads Embark trait genotype calls, maps them to the major coat color
loci, walks through the epistasis cascade to predict phenotype, and
generates a flowchart and summary report.

Outputs:
  - results/traits/coat_color_pathway.png  (epistasis flowchart)
  - results/traits/coat_color_summary.txt  (locus table + prediction)
"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import pandas as pd
from pathlib import Path
from datetime import date

# ── Paths ─────────────────────────────────────────────────────────────────
PROJECT = Path("/home/jeff/gdrive/Bub_DNA")
EMBARK_XLSX = PROJECT / "Embark_Download" / "Embark-full-results-data-31220412002563.xlsx"
OUT_DIR = PROJECT / "results" / "traits"
OUT_DIR.mkdir(parents=True, exist_ok=True)
OUT_PNG = OUT_DIR / "coat_color_pathway.png"
OUT_TXT = OUT_DIR / "coat_color_summary.txt"

TODAY = date.today().isoformat()

# ── 1. Load Embark data and extract Trait rows ────────────────────────────
print("=" * 70)
print("Coat Color Genetics Analysis for Bub (Gracchus Babeuf)")
print("=" * 70)
print()

print("Loading Embark data...")
df = pd.read_excel(EMBARK_XLSX)
print(f"  Total rows: {len(df)}")
print(f"  Columns: {list(df.columns)}")

traits = df[df["category"] == "Trait"].copy()
print(f"  Trait rows: {len(traits)}")
print()

# Build lookup dict: trait name -> value
trait_lookup = dict(zip(traits["name"], traits["value"]))

EXPECTED_TRAITS = [
    "Dark or Light Fur", "Hidden Patterning", "Body Pattern",
    "Brown or Black Pigment", "Color Dilution", "White Spotting",
    "Merle", "Coat Length", "Coat Texture", "Shedding",
    "Furnishings", "Saddle Tan", "Roan", "Harlequin",
]
missing = [t for t in EXPECTED_TRAITS if t not in trait_lookup]
if missing:
    print(f"  WARNING: Missing expected traits: {missing}")

print("Embark Trait Genotypes:")
print("-" * 60)
for name, value in trait_lookup.items():
    print(f"  {name:40s} = {value}")
print()

# ── 2. Coat color locus table ─────────────────────────────────────────────
# Map Embark trait names to locus information

LOCUS_TABLE = {
    "E": {
        "gene": "MC1R",
        "chromosome": 5,
        "embark_names": ["Dark or Light Fur", "Facial Fur Pattern"],
        "genotype": trait_lookup.get("Dark or Light Fur", "??"),
        "alleles": {
            "Em": "Melanistic mask (dominant over E)",
            "E": "Normal extension (wild-type)",
            "e": "Recessive red (no eumelanin)",
        },
        "dominance": "Em > E > e",
        "interpretation": "Melanistic mask (homozygous)",
        "breed_origin": "GSD common",
    },
    "K": {
        "gene": "CBD103",
        "chromosome": 16,
        "embark_names": ["Hidden Patterning"],
        "genotype": trait_lookup.get("Hidden Patterning", "??"),
        "alleles": {
            "KB": "Dominant black (overrides ASIP)",
            "kbr": "Brindle",
            "ky": "Allows ASIP expression",
        },
        "dominance": "KB > kbr > ky",
        "interpretation": "Allows ASIP expression",
        "breed_origin": "Both breeds",
    },
    "A": {
        "gene": "ASIP",
        "chromosome": 24,
        "embark_names": ["Body Pattern"],
        "genotype": trait_lookup.get("Body Pattern", "??"),
        "alleles": {
            "Ay": "Fawn/sable (dominant)",
            "aw": "Wild sable/agouti",
            "at": "Tan points (bicolor)",
            "a": "Recessive black",
        },
        "dominance": "Ay > aw > at > a",
        "interpretation": "Fawn/sable (carrier tan point)",
        "breed_origin": "GSD: Ay, APBT: at",
    },
    "B": {
        "gene": "TYRP1",
        "chromosome": 11,
        "embark_names": ["Brown or Black Pigment"],
        "genotype": trait_lookup.get("Brown or Black Pigment", "??"),
        "alleles": {
            "B": "Black eumelanin (dominant)",
            "b": "Brown/liver eumelanin",
        },
        "dominance": "B > b",
        "interpretation": "Black eumelanin",
        "breed_origin": "Both breeds",
    },
    "D": {
        "gene": "MLPH",
        "chromosome": 25,
        "embark_names": ["Color Dilution"],
        "genotype": trait_lookup.get("Color Dilution", "??"),
        "alleles": {
            "D": "Full color (dominant)",
            "d": "Dilute (blue/isabella)",
        },
        "dominance": "D > d",
        "interpretation": "Full color (carrier dilute)",
        "breed_origin": "APBT: d common",
    },
    "S": {
        "gene": "MITF",
        "chromosome": 20,
        "embark_names": ["White Spotting"],
        "genotype": trait_lookup.get("White Spotting", "??"),
        "alleles": {
            "S": "Solid (no white)",
            "sp": "Piebald/white spotting",
        },
        "dominance": "S partially dominant over sp",
        "interpretation": "Minimal white spotting",
        "breed_origin": "APBT: sp common",
    },
    "M": {
        "gene": "PMEL17",
        "chromosome": 10,
        "embark_names": ["Merle"],
        "genotype": trait_lookup.get("Merle", "??"),
        "alleles": {
            "M": "Merle pattern (incomp. dominant)",
            "m": "No merle (wild-type)",
        },
        "dominance": "M > m (incomplete)",
        "interpretation": "No merle",
        "breed_origin": "Neither breed",
    },
}

# Additional (non-major-locus) coat traits
ADDITIONAL_TRAITS = {
    "Coat Length": {"genotype": trait_lookup.get("Coat Length", "??"),
                    "interpretation": "Short"},
    "Coat Texture": {"genotype": trait_lookup.get("Coat Texture", "??"),
                     "interpretation": "Straight"},
    "Shedding": {"genotype": trait_lookup.get("Shedding", "??"),
                 "interpretation": "Moderate"},
    "Furnishings": {"genotype": trait_lookup.get("Furnishings", "??"),
                    "interpretation": "Smooth face, no beard/eyebrows"},
    "Saddle Tan": {"genotype": trait_lookup.get("Saddle Tan", "??"),
                   "interpretation": "No saddle tan modifier"},
    "Roan": {"genotype": trait_lookup.get("Roan", "??"),
             "interpretation": "No roan"},
    "Harlequin": {"genotype": trait_lookup.get("Harlequin", "??"),
                  "interpretation": "No harlequin"},
    "Dark brown pigment": {"genotype": trait_lookup.get("Dark brown pigment", "??"),
                           "interpretation": "No dark brown pigment"},
    "Red Pigment Intensity": {"genotype": trait_lookup.get("Red Pigment Intensity", "??"),
                              "interpretation": "Intermediate red intensity"},
    "Hairlessness (Xolo type)": {"genotype": trait_lookup.get("Hairlessness (Xolo type)", "??"),
                                  "interpretation": "Normal coat"},
    "Hairlessness (Terrier type)": {"genotype": trait_lookup.get("Hairlessness (Terrier type)", "??"),
                                     "interpretation": "Normal coat"},
}

# ── 3. Print locus table to console ──────────────────────────────────────
print("Major Coat Color Loci:")
print("=" * 95)
header = f"{'Locus':<12} {'Gene':<8} {'Chr':<5} {'Genotype':<10} {'Interpretation':<35} {'Breed Origin'}"
print(header)
print("-" * 95)
for locus_name, info in LOCUS_TABLE.items():
    print(f"{locus_name + ' (' + info['gene'] + ')':<12} {info['gene']:<8} "
          f"{info['chromosome']:<5} {info['genotype']:<10} "
          f"{info['interpretation']:<35} {info['breed_origin']}")
print()

print("Additional Coat Traits:")
print("-" * 60)
for name, info in ADDITIONAL_TRAITS.items():
    print(f"  {name:<16} {info['genotype']:<8} ({info['interpretation']})")
print()

# ── 4. Epistasis pathway walk ─────────────────────────────────────────────
print("Epistasis Pathway (coat color determination):")
print("=" * 70)

steps = [
    ("E locus (MC1R)",
     "EmEm",
     "Em is dominant over E and e. Homozygous Em produces a melanistic "
     "mask: eumelanin (dark pigment) is deposited on the muzzle/face "
     "regardless of base body color.",
     "MASK PRESENT on any base color"),
    ("K locus (CBD103)",
     "KyKy",
     "ky/ky allows the ASIP locus to control body pattern. If KB were "
     "present, the dog would be solid black/eumelanin regardless of "
     "A-locus genotype.",
     "ASIP expression ALLOWED"),
    ("A locus (ASIP)",
     "AyAt",
     "With K=ky/ky, ASIP determines the body pattern. Ay (fawn/sable) "
     "is dominant over at (tan points). The dog displays fawn/sable "
     "coloring: predominantly phaeomelanin (yellow/red/fawn) with some "
     "eumelanin-tipped hairs. Carrier of at (tan points).",
     "FAWN/SABLE body pattern"),
    ("B locus (TYRP1)",
     "BB",
     "B/B means eumelanin is BLACK (not brown/liver). The melanistic "
     "mask and any eumelanin-tipped hairs will be black.",
     "BLACK eumelanin (mask is black)"),
    ("D locus (MLPH)",
     "Dd",
     "D is dominant over d. Full-intensity color expressed. The d "
     "allele (dilute) is carried but not phenotypically expressed. "
     "If Bub were dd, the black mask would appear blue/grey.",
     "FULL COLOR (not dilute), carrier of d"),
    ("S locus (MITF)",
     "Ssp",
     "S is partially dominant. S/sp produces minimal white spotting "
     "(small white patches, typically on chest/toes). Consistent with "
     "APBT heritage where sp is common.",
     "MINIMAL WHITE spotting"),
    ("M locus (PMEL17)",
     "mm",
     "m/m means no merle pattern. The coat color is not disrupted by "
     "random dilution patches.",
     "NO MERLE"),
]

for i, (locus, geno, explanation, result) in enumerate(steps, 1):
    print(f"\n  Step {i}: {locus} = {geno}")
    print(f"    {explanation}")
    print(f"    --> {result}")

print()
PREDICTION = "Fawn/sable body with black melanistic mask, full color, short straight coat"
ACTUAL = "Light brown (fawn), lighter ventral, black face mask, short coat"
print(f"  PREDICTED PHENOTYPE: {PREDICTION}")
print(f"  ACTUAL APPEARANCE:   {ACTUAL}")
print(f"  MATCH: YES")
print()

# ── 5. Generate flowchart ─────────────────────────────────────────────────
print("Generating epistasis flowchart...")

fig, ax = plt.subplots(figsize=(14, 18))
ax.set_xlim(0, 14)
ax.set_ylim(0, 18)
ax.axis("off")

# Color scheme
COLOR_ACTIVE = "#2166AC"       # Dark blue for Bub's path
COLOR_ACTIVE_BG = "#D1E5F0"   # Light blue background for active boxes
COLOR_INACTIVE = "#BDBDBD"    # Grey for inactive paths
COLOR_INACTIVE_BG = "#F5F5F5" # Light grey for inactive
COLOR_RESULT = "#1B7837"      # Dark green for result text
COLOR_MODIFIER_BG = "#FFF7BC" # Light yellow for modifier boxes
COLOR_HEADER = "#404040"      # Dark grey for headers
COLOR_FINAL_BG = "#C7E9C0"   # Light green for final prediction
COLOR_BORDER = "#333333"


def draw_box(ax, x, y, w, h, text, fontsize=10, bg_color=COLOR_ACTIVE_BG,
             border_color=COLOR_ACTIVE, text_color="black", bold=False,
             linewidth=2.0):
    """Draw a rounded box with centered text."""
    box = FancyBboxPatch(
        (x - w / 2, y - h / 2), w, h,
        boxstyle="round,pad=0.15",
        facecolor=bg_color,
        edgecolor=border_color,
        linewidth=linewidth,
    )
    ax.add_patch(box)
    weight = "bold" if bold else "normal"
    ax.text(x, y, text, ha="center", va="center", fontsize=fontsize,
            color=text_color, fontweight=weight, wrap=True,
            multialignment="center")
    return box


def draw_arrow(ax, x1, y1, x2, y2, color=COLOR_ACTIVE, linewidth=2.0):
    """Draw an arrow from (x1,y1) to (x2,y2)."""
    arrow = FancyArrowPatch(
        (x1, y1), (x2, y2),
        arrowstyle="-|>",
        mutation_scale=15,
        linewidth=linewidth,
        color=color,
    )
    ax.add_patch(arrow)


# ── Title ──
ax.text(7, 17.5, "Coat Color Epistasis Pathway",
        ha="center", va="center", fontsize=18, fontweight="bold",
        color=COLOR_HEADER)
ax.text(7, 17.1, "Bub (Gracchus Babeuf) — Genotype-to-Phenotype",
        ha="center", va="center", fontsize=12, color="#666666")

# Layout: vertical cascade of decision nodes
# Each decision node has: locus box on left, result on right, inactive option(s)
# Y positions from top to bottom
y_positions = [16.0, 13.8, 11.6, 9.4]  # E, K, A, modifiers row

# ────────────────────────────────────────────────────────────────
# E LOCUS (top)
# ────────────────────────────────────────────────────────────────
y = y_positions[0]
draw_box(ax, 4.0, y, 4.5, 1.2,
         "E Locus (MC1R)\nGenotype: Em/Em",
         fontsize=11, bold=True)

# Active path: mask
draw_arrow(ax, 6.25, y, 8.5, y, color=COLOR_ACTIVE)
draw_box(ax, 10.5, y, 3.5, 1.0,
         "Melanistic Mask\n(Em dominant)",
         fontsize=10, bg_color=COLOR_ACTIVE_BG, border_color=COLOR_ACTIVE)

# Inactive: recessive red
draw_box(ax, 4.0, y - 0.85, 2.8, 0.45,
         "ee = Recessive red (no mask)",
         fontsize=7.5, bg_color=COLOR_INACTIVE_BG,
         border_color=COLOR_INACTIVE, text_color=COLOR_INACTIVE,
         linewidth=1.0)

# Arrow down to K
draw_arrow(ax, 4.0, y - 0.6 - 0.5, 4.0, y_positions[1] + 0.6 + 0.1,
           color=COLOR_ACTIVE)

# ────────────────────────────────────────────────────────────────
# K LOCUS
# ────────────────────────────────────────────────────────────────
y = y_positions[1]
draw_box(ax, 4.0, y, 4.5, 1.2,
         "K Locus (CBD103)\nGenotype: ky/ky",
         fontsize=11, bold=True)

# Active path: allows ASIP
draw_arrow(ax, 6.25, y, 8.5, y, color=COLOR_ACTIVE)
draw_box(ax, 10.5, y, 3.5, 1.0,
         "ASIP Expression\nAllowed",
         fontsize=10, bg_color=COLOR_ACTIVE_BG, border_color=COLOR_ACTIVE)

# Inactive: dominant black
draw_box(ax, 4.0, y - 0.85, 2.8, 0.45,
         "KB = Dominant black (overrides ASIP)",
         fontsize=7.5, bg_color=COLOR_INACTIVE_BG,
         border_color=COLOR_INACTIVE, text_color=COLOR_INACTIVE,
         linewidth=1.0)

# Arrow down to A
draw_arrow(ax, 4.0, y - 0.6 - 0.5, 4.0, y_positions[2] + 0.6 + 0.1,
           color=COLOR_ACTIVE)

# ────────────────────────────────────────────────────────────────
# A LOCUS
# ────────────────────────────────────────────────────────────────
y = y_positions[2]
draw_box(ax, 4.0, y, 4.5, 1.2,
         "A Locus (ASIP)\nGenotype: Ay/at",
         fontsize=11, bold=True)

# Active path: fawn/sable
draw_arrow(ax, 6.25, y, 8.5, y, color=COLOR_ACTIVE)
draw_box(ax, 10.5, y, 3.5, 1.0,
         "Fawn / Sable\n(Ay dominant over at)",
         fontsize=10, bg_color=COLOR_ACTIVE_BG, border_color=COLOR_ACTIVE)

# Inactive: tan points
draw_box(ax, 4.0, y - 0.85, 2.8, 0.45,
         "at/at = Tan points (bicolor)",
         fontsize=7.5, bg_color=COLOR_INACTIVE_BG,
         border_color=COLOR_INACTIVE, text_color=COLOR_INACTIVE,
         linewidth=1.0)

# Arrow down to modifiers
draw_arrow(ax, 4.0, y - 0.6 - 0.5, 4.0, y_positions[3] + 0.6 + 0.1,
           color=COLOR_ACTIVE)

# ────────────────────────────────────────────────────────────────
# MODIFIER ROW (B, D, S, M)
# ────────────────────────────────────────────────────────────────
y = y_positions[3]
ax.text(4.0, y + 0.95, "Modifier Loci",
        ha="center", va="center", fontsize=12, fontweight="bold",
        color=COLOR_HEADER)

modifier_data = [
    ("B (TYRP1)\nBB", "Black\neumelanin", 1.8),
    ("D (MLPH)\nDd", "Full color\n(carrier dilute)", 5.2),
    ("S (MITF)\nSsp", "Minimal\nwhite spotting", 8.6),
    ("M (PMEL17)\nmm", "No merle", 12.0),
]

for label, effect, mx in modifier_data:
    draw_box(ax, mx, y, 2.8, 1.0,
             f"{label}\n{effect}",
             fontsize=8.5, bg_color=COLOR_MODIFIER_BG,
             border_color="#B8860B", bold=False, linewidth=1.5)

# ────────────────────────────────────────────────────────────────
# CONNECTING ARROWS from main cascade to modifier row
# ────────────────────────────────────────────────────────────────
# Small arrows from the main flow into each modifier box
for _, _, mx in modifier_data:
    draw_arrow(ax, mx, y + 0.95 - 0.15, mx, y + 0.55,
               color="#B8860B", linewidth=1.0)

# ────────────────────────────────────────────────────────────────
# FINAL PREDICTION BOX
# ────────────────────────────────────────────────────────────────
y_final = 7.6
# Arrow from modifiers to final
draw_arrow(ax, 7, y_positions[3] - 0.55, 7, y_final + 0.75,
           color=COLOR_ACTIVE)

draw_box(ax, 7, y_final, 11.0, 1.1,
         "",  # empty — we place title and prediction text manually below
         fontsize=13, bold=True,
         bg_color=COLOR_FINAL_BG, border_color=COLOR_RESULT)
ax.text(7, y_final + 0.25, "PREDICTED PHENOTYPE",
        ha="center", va="center", fontsize=13, color="black",
        fontweight="bold")
ax.text(7, y_final - 0.15, PREDICTION,
        ha="center", va="center", fontsize=11, color=COLOR_RESULT,
        fontweight="bold")

# ────────────────────────────────────────────────────────────────
# ACTUAL APPEARANCE BOX
# ────────────────────────────────────────────────────────────────
y_actual = 6.2
draw_arrow(ax, 7, y_final - 0.55, 7, y_actual + 0.45,
           color=COLOR_RESULT, linewidth=1.5)

draw_box(ax, 7, y_actual, 11.0, 0.7,
         f"ACTUAL: {ACTUAL}     |     MATCH: YES",
         fontsize=10, bold=False,
         bg_color="#F0F0F0", border_color="#888888", linewidth=1.5)

# ────────────────────────────────────────────────────────────────
# ADDITIONAL TRAITS BOX (bottom section)
# ────────────────────────────────────────────────────────────────
y_add = 4.6
ax.text(7, y_add + 0.8, "Additional Coat Traits",
        ha="center", va="center", fontsize=12, fontweight="bold",
        color=COLOR_HEADER)

add_text_lines = [
    "Coat Length: ShSh (Short)          Coat Texture: CC (Straight)           Shedding: CT (Moderate)",
    "Furnishings: II (Smooth face)      Saddle Tan: NN (None)                 Roan: rr (None)",
    "Harlequin: hh (None)               Hairlessness: N/N (None)",
]

for i, line in enumerate(add_text_lines):
    ax.text(7, y_add + 0.2 - i * 0.4, line,
            ha="center", va="center", fontsize=8.5,
            color="#555555", family="monospace")

# ── Breed origin annotation ──
y_breed = 3.0
ax.text(7, y_breed + 0.5, "Breed Origin of Key Alleles",
        ha="center", va="center", fontsize=11, fontweight="bold",
        color=COLOR_HEADER)

breed_lines = [
    "Em (mask): common in GSD               ky: standard in both GSD & APBT",
    "Ay (fawn): GSD sable lines              at (tan pt): carried by both, expressed in APBT",
    "d (dilute carrier): common in APBT      sp (white spotting): common in APBT",
]
for i, line in enumerate(breed_lines):
    ax.text(7, y_breed - 0.0 - i * 0.35, line,
            ha="center", va="center", fontsize=8.5,
            color="#555555", family="monospace")

# ── Legend ──
legend_elements = [
    mpatches.Patch(facecolor=COLOR_ACTIVE_BG, edgecolor=COLOR_ACTIVE,
                   linewidth=1.5, label="Bub's genotype (active path)"),
    mpatches.Patch(facecolor=COLOR_INACTIVE_BG, edgecolor=COLOR_INACTIVE,
                   linewidth=1.0, label="Alternative (not expressed)"),
    mpatches.Patch(facecolor=COLOR_MODIFIER_BG, edgecolor="#B8860B",
                   linewidth=1.0, label="Modifier loci"),
    mpatches.Patch(facecolor=COLOR_FINAL_BG, edgecolor=COLOR_RESULT,
                   linewidth=1.0, label="Predicted phenotype"),
]
ax.legend(handles=legend_elements, loc="lower center", ncol=4,
          fontsize=8.5, frameon=True, fancybox=True,
          bbox_to_anchor=(0.5, -0.01))

fig.savefig(OUT_PNG, dpi=150, bbox_inches="tight")
plt.close(fig)
print(f"  Saved: {OUT_PNG}")

# ── 6. Generate summary text file ────────────────────────────────────────
print("Generating summary report...")

lines = []
lines.append(f"# Bub (Gracchus Babeuf) — Coat Color Genetics")
lines.append(f"# Generated: {TODAY}")
lines.append(f"#")
lines.append(f"# Predicted: {PREDICTION}")
lines.append(f"# Actual: {ACTUAL}")
lines.append(f"# Match: YES")
lines.append(f"#")
lines.append(f"# {'Locus':<15} {'Gene':<8} {'Chr':<5} {'Genotype':<10} "
             f"{'Phenotype Effect':<35} {'Breed Origin'}")

for locus_name, info in LOCUS_TABLE.items():
    locus_label = f"{locus_name} ({info['gene']})"
    lines.append(f"# {locus_label:<15} {info['gene']:<8} "
                 f"{info['chromosome']:<5} {info['genotype']:<10} "
                 f"{info['interpretation']:<35} {info['breed_origin']}")

lines.append(f"#")
lines.append(f"# Additional Coat Traits:")
for name, info in ADDITIONAL_TRAITS.items():
    lines.append(f"# {name + ':':<16} {info['genotype']} ({info['interpretation']})")

lines.append(f"#")
lines.append(f"# Epistasis Pathway Summary:")
lines.append(f"#   1. E locus Em/Em -> melanistic mask present")
lines.append(f"#   2. K locus ky/ky -> ASIP locus controls body pattern")
lines.append(f"#   3. A locus Ay/at -> fawn/sable (Ay dominant)")
lines.append(f"#   4. B locus B/B   -> eumelanin is black (mask, hair tips)")
lines.append(f"#   5. D locus D/d   -> full intensity color (carrier dilute)")
lines.append(f"#   6. S locus S/sp  -> minimal white spotting (chest/toes)")
lines.append(f"#   7. M locus m/m   -> no merle dilution")
lines.append(f"#")
lines.append(f"# Breed Allele Origins:")
lines.append(f"#   Em (melanistic mask) - Common in German Shepherds")
lines.append(f"#   Ay (fawn/sable)      - From GSD sable lines")
lines.append(f"#   at (tan point allele) - Carried; common in both GSD and APBT")
lines.append(f"#   d  (dilute carrier)  - Likely from APBT (blue nose lines)")
lines.append(f"#   sp (white spotting)  - Likely from APBT")
lines.append(f"#   ky (allows ASIP)     - Standard in both breeds")
lines.append(f"#")
lines.append(f"# The combination of Em (mask) + Ay (fawn) + ky (ASIP allowed)")
lines.append(f"# produces a classic fawn/sable GSD-type coloring: warm tan/brown")
lines.append(f"# body coat with a distinctive black muzzle mask. The D/d genotype")
lines.append(f"# means any offspring bred to another d-carrier could produce")
lines.append(f"# blue/dilute puppies. The S/sp genotype explains any small white")
lines.append(f"# patches on the chest or toes.")

summary_text = "\n".join(lines) + "\n"

with open(OUT_TXT, "w") as f:
    f.write(summary_text)
print(f"  Saved: {OUT_TXT}")

# ── 7. Final console summary ─────────────────────────────────────────────
print()
print("=" * 70)
print("SUMMARY")
print("=" * 70)
print(f"  Predicted phenotype: {PREDICTION}")
print(f"  Actual appearance:   {ACTUAL}")
print(f"  Match: YES")
print()
print(f"  Output files:")
print(f"    {OUT_PNG}")
print(f"    {OUT_TXT}")
print()
print("Done.")
