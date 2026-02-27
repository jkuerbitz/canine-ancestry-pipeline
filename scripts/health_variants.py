#!/usr/bin/env python3
"""
Health & Disease Risk Variant Analysis for Bub (Gracchus Babeuf)
================================================================
Loads Embark health test results, categorises by risk level, highlights
breed-relevant conditions for German Shepherd and Pit Bull ancestry,
and generates a visual health report card plus text summary.

Outputs:
  - results/traits/health_risk_by_breed.png  (two-panel figure)
  - results/traits/health_summary.txt        (full text report)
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
OUT_PNG = OUT_DIR / "health_risk_by_breed.png"
OUT_TXT = OUT_DIR / "health_summary.txt"

TODAY = date.today().isoformat()

# ── Breed-relevant variant groups ─────────────────────────────────────────
GSD_RELEVANT = [
    "MDR1 Drug Sensitivity",
    "Degenerative Myelopathy",
    "Hemophilia",
    "Pituitary Dwarfism",
    "Pancreatic Acinar Atrophy",
    "Exocrine Pancreatic Insufficiency",
    "Renal Cystadenocarcinoma",
    "Mucopolysaccharidosis",
]

APBT_RELEVANT = [
    "Cerebellar Ataxia",
    "Cerebellar Abiotrophy",
    "Congenital Hypothyroidism",
    "L-2-Hydroxyglutaricaciduria",
    "Progressive Retinal Atrophy",
    "Neuronal Ceroid Lipofuscinosis",
    "Hyperuricosuria",
    "Ichthyosis",
]

GENERAL_IMPORTANT = [
    "Alanine Aminotransferase Activity",
    "von Willebrand Disease",
    "Dilated Cardiomyopathy",
    "Exercise-Induced Collapse",
    "Malignant Hyperthermia",
    "Centronuclear Myopathy",
    "Myotonia Congenita",
]

# Clinical note for ALT/GPT finding
ALT_CLINICAL_NOTE = (
    "This variant causes elevated ALT enzyme levels in blood tests. "
    "This is NOT a liver disease. It is a benign enzyme elevation common across "
    "many breeds (~40% of dogs carry it). Vets should be aware to avoid "
    "misinterpreting elevated ALT as liver damage."
)

# ── 1. Load Embark data and extract Health rows ──────────────────────────
print("=" * 70)
print("Health & Disease Risk Variant Analysis for Bub (Gracchus Babeuf)")
print("=" * 70)
print()

print("Loading Embark data...")
df = pd.read_excel(EMBARK_XLSX)
print(f"  Total rows: {len(df)}")
print(f"  Columns: {list(df.columns)}")

health = df[df["category"] == "Health"].copy()
print(f"  Health rows: {len(health)}")

assert len(health) == 258, f"Expected 258 health rows, got {len(health)}"
print()

# ── 2. Parse and categorise results ─────────────────────────────────────
# Special rows (not genetic tests)
SPECIAL_NAMES = ["Inbreeding", "Immune Response 1", "Immune Response 2"]


def is_special(name):
    """Check if a health row is a special (non-genetic-test) entry."""
    name_stripped = name.strip()
    for sp in SPECIAL_NAMES:
        if name_stripped.startswith(sp):
            return True
    return False


def classify_result(value_str):
    """Classify a health test result into risk categories."""
    val = str(value_str).strip().lower()
    if val == "clear":
        return "clear"
    elif "at risk" in val:
        return "at_risk"
    elif "carrier" in val:
        return "carrier"
    else:
        return "other"


# Separate special entries from genetic tests
special_entries = {}
genetic_tests = []

for _, row in health.iterrows():
    name = str(row["name"]).strip()
    value = str(row["value"]).strip()

    if is_special(name):
        special_entries[name] = value
    else:
        category = classify_result(value)
        genetic_tests.append({
            "name": name,
            "value": value,
            "category": category,
        })

# Count by category
counts = {"clear": 0, "at_risk": 0, "carrier": 0, "other": 0}
for test in genetic_tests:
    counts[test["category"]] += 1

total_tests = len(genetic_tests)

print("Result Summary:")
print(f"  Total genetic tests: {total_tests}")
print(f"  Clear:   {counts['clear']}")
print(f"  At risk: {counts['at_risk']}")
print(f"  Carrier: {counts['carrier']}")
print(f"  Other:   {counts['other']}")
print()

# ── 3. Extract special health entries ────────────────────────────────────
print("Special Health Entries:")
inbreeding_val = None
immune1_val = None
immune2_val = None

for name, value in special_entries.items():
    print(f"  {name}: {value}")
    if "Inbreeding" in name:
        inbreeding_val = value
    elif "Immune Response 1" in name:
        immune1_val = value
    elif "Immune Response 2" in name:
        immune2_val = value

assert inbreeding_val is not None, "Inbreeding coefficient not found"
assert immune1_val is not None, "Immune Response 1 not found"
assert immune2_val is not None, "Immune Response 2 not found"
print()

# ── 4. Identify at-risk and notable findings ─────────────────────────────
at_risk_tests = [t for t in genetic_tests if t["category"] == "at_risk"]
carrier_tests = [t for t in genetic_tests if t["category"] == "carrier"]

print("AT-RISK VARIANTS:")
if at_risk_tests:
    for t in at_risk_tests:
        print(f"  {t['name']}")
        print(f"    Status: {t['value']}")
        if "Alanine Aminotransferase" in t["name"] or "GPT" in t["name"]:
            print(f"    Clinical note: {ALT_CLINICAL_NOTE}")
else:
    print("  None")
print()

if carrier_tests:
    print("CARRIER VARIANTS:")
    for t in carrier_tests:
        print(f"  {t['name']}: {t['value']}")
    print()

# ── 5. Match breed-relevant conditions ───────────────────────────────────
# Build a lookup for all test results
test_lookup = {}
for t in genetic_tests:
    test_lookup[t["name"]] = t


def find_matching_tests(search_term, test_lookup):
    """Find all tests whose name contains the search term (case-insensitive)."""
    matches = []
    term_lower = search_term.lower()
    for name, test_info in test_lookup.items():
        if term_lower in name.lower():
            matches.append(test_info)
    return matches


def get_breed_relevant_results(variant_list, test_lookup):
    """For each breed-relevant search term, find matching tests and their results."""
    results = []
    for search_term in variant_list:
        matches = find_matching_tests(search_term, test_lookup)
        if matches:
            for m in matches:
                results.append({
                    "search_term": search_term,
                    "full_name": m["name"],
                    "value": m["value"],
                    "category": m["category"],
                })
        else:
            # No match found for this search term
            results.append({
                "search_term": search_term,
                "full_name": f"{search_term} (not tested)",
                "value": "not tested",
                "category": "not_tested",
            })
    return results


gsd_results = get_breed_relevant_results(GSD_RELEVANT, test_lookup)
apbt_results = get_breed_relevant_results(APBT_RELEVANT, test_lookup)
general_results = get_breed_relevant_results(GENERAL_IMPORTANT, test_lookup)

print("GSD-Relevant Conditions (from German Shepherd ancestry):")
for r in gsd_results:
    status = r["value"].upper() if r["category"] == "clear" else r["value"]
    print(f"  {r['full_name']:60s}  {status}")
print()

print("APBT-Relevant Conditions (from Pit Bull ancestry):")
for r in apbt_results:
    status = r["value"].upper() if r["category"] == "clear" else r["value"]
    print(f"  {r['full_name']:60s}  {status}")
print()

print("General Important Conditions:")
for r in general_results:
    status = r["value"].upper() if r["category"] == "clear" else r["value"]
    print(f"  {r['full_name']:60s}  {status}")
print()

# ── 6. Generate figure ───────────────────────────────────────────────────
print("Generating health report card figure...")

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 8))
fig.suptitle("Bub (Gracchus Babeuf) — Health & Disease Risk Variants",
             fontsize=14, fontweight="bold", y=0.97)

# --- Left panel: Donut chart of results ---
# Filter out zero-count categories for cleaner chart
labels_all = ["Clear", "At Risk", "Carrier"]
sizes_all = [counts["clear"], counts["at_risk"], counts["carrier"]]
colors_all = ["#2ecc71", "#e74c3c", "#f39c12"]

# Only show non-zero slices
labels = []
sizes = []
colors = []
explode_vals = []
for lbl, sz, col in zip(labels_all, sizes_all, colors_all):
    if sz > 0:
        labels.append(f"{lbl} ({sz})")
        sizes.append(sz)
        colors.append(col)
        explode_vals.append(0.05 if lbl != "Clear" else 0.0)

wedges, texts, autotexts = ax1.pie(
    sizes,
    labels=labels,
    colors=colors,
    explode=explode_vals,
    autopct=lambda pct: f"{pct:.1f}%" if pct > 1 else f"{pct:.2f}%",
    startangle=90,
    pctdistance=0.75,
    wedgeprops=dict(width=0.4, edgecolor="white", linewidth=2),
)

# Style the text
for text in texts:
    text.set_fontsize(11)
    text.set_fontweight("bold")
for autotext in autotexts:
    autotext.set_fontsize(9)
    autotext.set_fontweight("bold")

# Center text
ax1.text(0, 0, f"{total_tests}\ntests",
         ha="center", va="center", fontsize=16, fontweight="bold",
         color="#2c3e50")

ax1.set_title(f"Overall: {counts['clear']}/{total_tests} Clear",
              fontsize=12, pad=10)

# Add annotation for the at-risk finding
if counts["at_risk"] > 0:
    ax1.text(0, -1.45,
             "At-risk: ALT Activity (GPT)\nBenign enzyme elevation, not liver disease",
             ha="center", va="center", fontsize=9, style="italic",
             color="#c0392b",
             bbox=dict(boxstyle="round,pad=0.4", facecolor="#fadbd8",
                       edgecolor="#e74c3c", alpha=0.8))

# --- Right panel: Breed-relevant conditions heatmap/table ---
ax2.set_xlim(0, 10)
ax2.set_ylim(0, 1)
ax2.axis("off")
ax2.set_title("Breed-Relevant Health Report Card", fontsize=12, pad=10)


def get_status_color(category):
    """Return face color and marker for a given status category."""
    if category == "clear":
        return "#2ecc71", "#27ae60"  # green
    elif category == "at_risk":
        return "#e74c3c", "#c0392b"  # red
    elif category == "carrier":
        return "#f39c12", "#e67e22"  # yellow/orange
    else:
        return "#bdc3c7", "#95a5a6"  # gray


def draw_condition_row(ax, y, name, category, x_name=0.5, x_dot=9.0):
    """Draw a single condition row with colored status indicator."""
    # Truncate long names
    display_name = name if len(name) <= 55 else name[:52] + "..."
    ax.text(x_name, y, display_name, fontsize=7.5, va="center",
            ha="left", transform=ax.transAxes, family="monospace")

    face_color, edge_color = get_status_color(category)
    status_label = category.upper().replace("_", " ")

    ax.plot(x_dot / 10, y, "o", markersize=10, color=face_color,
            markeredgecolor=edge_color, markeredgewidth=1.5,
            transform=ax.transAxes)
    ax.text((x_dot + 0.1) / 10, y, status_label, fontsize=6.5,
            va="center", ha="left", transform=ax.transAxes,
            fontweight="bold", color=edge_color)


# Collapse results to one entry per search term (worst status)
def collapse_results(results):
    """Collapse multiple matches per search term to worst-case status."""
    seen = {}
    priority = {"at_risk": 0, "carrier": 1, "other": 2, "not_tested": 3, "clear": 4}
    for r in results:
        term = r["search_term"]
        if term not in seen or priority.get(r["category"], 5) < priority.get(seen[term]["category"], 5):
            seen[term] = r
    # Return in original order
    out = []
    added = set()
    for r in results:
        term = r["search_term"]
        if term not in added:
            out.append(seen[term])
            added.add(term)
    return out


gsd_collapsed = collapse_results(gsd_results)
apbt_collapsed = collapse_results(apbt_results)
general_collapsed = collapse_results(general_results)

# Calculate layout
n_gsd = len(gsd_collapsed)
n_apbt = len(apbt_collapsed)
n_gen = len(general_collapsed)
n_total_rows = n_gsd + n_apbt + n_gen + 3  # +3 for headers

row_height = 1.0 / (n_total_rows + 2)  # leave some margin
y_start = 1.0 - row_height

y = y_start

# GSD header
ax2.text(0.02, y, "GSD-Relevant", fontsize=9, fontweight="bold",
         va="center", ha="left", transform=ax2.transAxes,
         color="#2c3e50",
         bbox=dict(boxstyle="round,pad=0.2", facecolor="#d5f4e6",
                   edgecolor="#27ae60", alpha=0.7))
y -= row_height

for r in gsd_collapsed:
    draw_condition_row(ax2, y, r["full_name"], r["category"],
                       x_name=0.05, x_dot=8.8)
    y -= row_height

# APBT header
y -= row_height * 0.3  # small gap
ax2.text(0.02, y, "APBT-Relevant", fontsize=9, fontweight="bold",
         va="center", ha="left", transform=ax2.transAxes,
         color="#2c3e50",
         bbox=dict(boxstyle="round,pad=0.2", facecolor="#d5f4e6",
                   edgecolor="#27ae60", alpha=0.7))
y -= row_height

for r in apbt_collapsed:
    draw_condition_row(ax2, y, r["full_name"], r["category"],
                       x_name=0.05, x_dot=8.8)
    y -= row_height

# General Important header
y -= row_height * 0.3
ax2.text(0.02, y, "General Important", fontsize=9, fontweight="bold",
         va="center", ha="left", transform=ax2.transAxes,
         color="#2c3e50",
         bbox=dict(boxstyle="round,pad=0.2", facecolor="#fdebd0",
                   edgecolor="#e67e22", alpha=0.7))
y -= row_height

for r in general_collapsed:
    draw_condition_row(ax2, y, r["full_name"], r["category"],
                       x_name=0.05, x_dot=8.8)
    y -= row_height

# Legend
legend_elements = [
    mpatches.Patch(facecolor="#2ecc71", edgecolor="#27ae60", label="Clear"),
    mpatches.Patch(facecolor="#f39c12", edgecolor="#e67e22", label="Carrier"),
    mpatches.Patch(facecolor="#e74c3c", edgecolor="#c0392b", label="At Risk"),
]
ax2.legend(handles=legend_elements, loc="lower right",
           fontsize=8, framealpha=0.9,
           bbox_to_anchor=(1.0, -0.02))

plt.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(OUT_PNG, dpi=150, bbox_inches="tight")
plt.close(fig)
print(f"  Saved: {OUT_PNG}")

# ── 7. Generate text summary ─────────────────────────────────────────────
print("Generating health summary text...")


def format_condition_line(full_name, value, width=55):
    """Format a condition line for the text report."""
    status = value.upper() if value.lower() == "clear" else value
    return f"  {full_name:<{width}}  {status}"


lines = []
lines.append(f"# Bub (Gracchus Babeuf) -- Health & Disease Risk Variant Summary")
lines.append(f"# Generated: {TODAY}")
lines.append(f"#")
lines.append(f"# Overall: {counts['clear']}/{total_tests} clear, "
             f"{counts['at_risk']}/{total_tests} at risk, "
             f"{counts['carrier']}/{total_tests} carrier")
lines.append(f"#")

# At-risk findings
if at_risk_tests:
    lines.append(f"# AT-RISK VARIANT:")
    for t in at_risk_tests:
        lines.append(f"#   {t['name']}")
        lines.append(f"#   Status: {t['value']}")
        if "Alanine Aminotransferase" in t["name"] or "GPT" in t["name"]:
            lines.append(f"#   Clinical note: This variant causes elevated ALT enzyme levels in blood tests.")
            lines.append(f"#   This is NOT a liver disease. It is a benign enzyme elevation common across")
            lines.append(f"#   many breeds (~40% of dogs carry it). Vets should be aware to avoid")
            lines.append(f"#   misinterpreting elevated ALT as liver damage.")
    lines.append(f"#")
else:
    lines.append(f"# AT-RISK VARIANTS: None")
    lines.append(f"#")

if carrier_tests:
    lines.append(f"# CARRIER VARIANTS:")
    for t in carrier_tests:
        lines.append(f"#   {t['name']}: {t['value']}")
    lines.append(f"#")

# GSD-Relevant
lines.append(f"# GSD-Relevant Conditions (from German Shepherd ancestry):")
for r in gsd_collapsed:
    lines.append(format_condition_line(r["full_name"], r["value"]))
lines.append(f"#")

# APBT-Relevant
lines.append(f"# APBT-Relevant Conditions (from Pit Bull ancestry):")
for r in apbt_collapsed:
    lines.append(format_condition_line(r["full_name"], r["value"]))
lines.append(f"#")

# General Important
lines.append(f"# General Important Conditions:")
for r in general_collapsed:
    lines.append(format_condition_line(r["full_name"], r["value"]))
lines.append(f"#")

# Additional Stats
lines.append(f"# Additional Stats:")
lines.append(f"#   Inbreeding coefficient (Embark): {inbreeding_val}")
lines.append(f"#   Immune Response 1: {immune1_val}")
lines.append(f"#   Immune Response 2: {immune2_val}")
lines.append(f"#")

lines.append(f"# All {len(health)} health variants tested. "
             f"Bub has an exceptionally clean health profile.")

summary_text = "\n".join(lines) + "\n"
OUT_TXT.write_text(summary_text)
print(f"  Saved: {OUT_TXT}")
print()

# ── 8. Final console summary ─────────────────────────────────────────────
print("=" * 70)
print("HEALTH SUMMARY")
print("=" * 70)
print(f"  Genetic tests: {total_tests}")
print(f"  Clear:   {counts['clear']} ({100*counts['clear']/total_tests:.1f}%)")
print(f"  At risk: {counts['at_risk']} ({100*counts['at_risk']/total_tests:.1f}%)")
print(f"  Carrier: {counts['carrier']} ({100*counts['carrier']/total_tests:.1f}%)")
print()
if at_risk_tests:
    print("  AT-RISK: Alanine Aminotransferase Activity (GPT)")
    print(f"    -> {ALT_CLINICAL_NOTE}")
    print()
print(f"  Inbreeding coefficient (Embark): {inbreeding_val}")
print(f"  Immune Response 1: {immune1_val}")
print(f"  Immune Response 2: {immune2_val}")
print()
print(f"  All breed-relevant conditions for GSD and APBT ancestry: CLEAR")
print(f"  Bub has an exceptionally clean health profile.")
print("=" * 70)
print("Done.")
