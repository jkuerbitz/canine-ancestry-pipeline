#!/usr/bin/env python3
"""
Map ADMIXTURE populations to breeds using reference panel.

Task 10: Population-to-Breed Mapping

For each K value, ADMIXTURE assigns anonymous population labels (Pop 1, Pop 2, ...).
This script identifies the "dominant breed" for each population by:
1. Loading pruned.K.Q and the .fam file
2. Grouping reference samples (all except Bub) by breed code (FID)
3. Computing mean ancestry proportion per breed per population
4. Identifying the breed with highest mean proportion for each population
5. Printing Bub's proportions with mapped breed labels
6. Saving output to results/summary/population_breed_mapping.txt
"""

import numpy as np
import os
import re
import sys
from collections import defaultdict

# ── Paths ──────────────────────────────────────────────────────────────
BASE = "/home/jeff/gdrive/Bub_DNA"
ADMIX_DIR = os.path.join(BASE, "results", "admixture")
FAM_FILE = os.path.join(BASE, "data", "processed", "qc", "pruned.fam")
CV_FILE = os.path.join(ADMIX_DIR, "cv_errors.txt")
SUMMARY_DIR = os.path.join(BASE, "results", "summary")

os.makedirs(SUMMARY_DIR, exist_ok=True)

BUB_EMBARK_ID = "31220412002563"

# ── Step 1: Load .fam file ────────────────────────────────────────────
print("=" * 70)
print("Population-to-Breed Mapping")
print("=" * 70)

fam_fids = []   # FID (breed code) for each sample
fam_iids = []   # IID for each sample
bub_idx = None

with open(FAM_FILE) as f:
    for i, line in enumerate(f):
        fields = line.strip().split()
        fam_fids.append(fields[0])
        fam_iids.append(fields[1])
        if BUB_EMBARK_ID in fields[0] or BUB_EMBARK_ID in fields[1]:
            bub_idx = i

if bub_idx is None:
    print("ERROR: Could not find Bub in .fam file!")
    sys.exit(1)

n_samples = len(fam_fids)
print(f"Total samples: {n_samples}")
print(f"Bub index: {bub_idx} (FID: {fam_fids[bub_idx]})")

# Build breed-to-indices mapping (excluding Bub)
breed_indices = defaultdict(list)
for i, fid in enumerate(fam_fids):
    if i != bub_idx:
        breed_indices[fid].append(i)

n_breeds = len(breed_indices)
print(f"Reference breeds: {n_breeds}")

# ── Step 2: Parse CV errors to know which K values to process ─────────
cv_errors = {}
with open(CV_FILE) as f:
    for line in f:
        m = re.search(r'CV error \(K=(\d+)\):\s+([\d.]+)', line)
        if m:
            cv_errors[int(m.group(1))] = float(m.group(2))

k_values = sorted(cv_errors.keys())

# ── Step 3: For each K, map populations to breeds ─────────────────────
# Key breeds we're particularly interested in
KEY_BREEDS = ['GSD', 'AMST', 'STAF', 'CHOW', 'GOLD', 'LAB', 'ROTT',
              'BOX', 'DOBP', 'HUSK', 'BSJI', 'SHAR', 'AKIT', 'SHIB']

output_lines = []

def add_line(line=""):
    """Add a line to both console output and file output."""
    print(line)
    output_lines.append(line)


add_line("=" * 70)
add_line("Population-to-Breed Mapping Report")
add_line("=" * 70)
add_line("")

for k in k_values:
    qfile = os.path.join(ADMIX_DIR, f"pruned.{k}.Q")
    if not os.path.exists(qfile):
        add_line(f"WARNING: {qfile} not found, skipping K={k}")
        continue

    Q = np.loadtxt(qfile)
    assert Q.shape[0] == n_samples, f"Q file rows ({Q.shape[0]}) != fam rows ({n_samples})"
    assert Q.shape[1] == k, f"Q file columns ({Q.shape[1]}) != K ({k})"

    # Compute mean ancestry proportion per breed per population
    # breed_means[breed_code] = array of length K with mean proportions
    breed_means = {}
    for breed, indices in breed_indices.items():
        breed_q = Q[indices]  # shape: (n_breed_samples, K)
        breed_means[breed] = np.mean(breed_q, axis=0)

    # For each population (column), find the breed with highest mean proportion
    pop_labels = []
    pop_top3 = []
    for pop_j in range(k):
        # Get (breed, mean_proportion) sorted descending
        breed_props = [(breed, breed_means[breed][pop_j]) for breed in breed_means]
        breed_props.sort(key=lambda x: -x[1])
        top_breed = breed_props[0][0]
        top3 = breed_props[:3]
        pop_labels.append(top_breed)
        pop_top3.append(top3)

    # Header
    separator = "-" * 70
    add_line(separator)
    add_line(f"K = {k}  (CV error: {cv_errors[k]:.5f})")
    add_line(separator)

    # Print population mapping
    add_line(f"  {'Pop':>5}  {'Dominant Breed':>15}  {'Mean Prop':>9}    Top 3 breeds")
    add_line(f"  {'---':>5}  {'---------------':>15}  {'---------':>9}    {'------------------'}")

    for pop_j in range(k):
        top3_str = ", ".join([f"{b}({p*100:.0f}%)" for b, p in pop_top3[pop_j]])
        dom_breed = pop_labels[pop_j]
        dom_prop = pop_top3[pop_j][0][1]
        add_line(f"  Pop {pop_j+1:>2}  {dom_breed:>15}  {dom_prop*100:>8.1f}%    {top3_str}")

    # Show Bub's ancestry with breed labels
    bub_row = Q[bub_idx]
    add_line("")
    add_line(f"  Bub's ancestry at K={k}:")
    sorted_pops = np.argsort(-bub_row)
    for rank, pop_j in enumerate(sorted_pops):
        if bub_row[pop_j] > 0.005:
            label = pop_labels[pop_j]
            add_line(f"    {bub_row[pop_j]*100:5.1f}%  Pop {pop_j+1} -> {label}")

    # Also show which key breeds map to which populations
    add_line("")
    add_line(f"  Key breed assignments for K={k}:")
    for breed in KEY_BREEDS:
        if breed in breed_means:
            max_pop = np.argmax(breed_means[breed])
            max_val = breed_means[breed][max_pop]
            if max_val > 0.3:
                add_line(f"    {breed:>6} predominantly in Pop {max_pop+1} ({max_val*100:.0f}%)")

    add_line("")

# ── Summary section focusing on key K values ─────────────────────────
add_line("=" * 70)
add_line("SUMMARY: Bub's Breed Composition Across K Values")
add_line("=" * 70)
add_line("")
add_line("Embark calls: 53.3% GSD, 40.7% APBT, 6% Supermutt")
add_line("  (Trace breeds: Chow Chow, Golden Retriever)")
add_line("")
add_line("ADMIXTURE mapping (all K values):")
add_line("")

for k in k_values:
    if k not in cv_errors:
        continue
    qfile = os.path.join(ADMIX_DIR, f"pruned.{k}.Q")
    if not os.path.exists(qfile):
        continue
    Q = np.loadtxt(qfile)
    bub_row = Q[bub_idx]

    # Recompute breed means for labeling
    breed_means = {}
    for breed, indices in breed_indices.items():
        breed_q = Q[indices]
        breed_means[breed] = np.mean(breed_q, axis=0)

    pop_labels = []
    for pop_j in range(k):
        breed_props = [(breed, breed_means[breed][pop_j]) for breed in breed_means]
        breed_props.sort(key=lambda x: -x[1])
        pop_labels.append(breed_props[0][0])

    sorted_pops = np.argsort(-bub_row)
    components = []
    for pop_j in sorted_pops:
        if bub_row[pop_j] > 0.005:
            components.append(f"{pop_labels[pop_j]}({bub_row[pop_j]*100:.1f}%)")
    add_line(f"  K={k}: {', '.join(components)}")

add_line("")
add_line("Note: AMST = American Staffordshire Terrier (closest reference")
add_line("  breed to American Pit Bull Terrier). STAF = Staffordshire Bull")
add_line("  Terrier (a distinct but related breed).")
add_line("")

# ── Weighted breed loading summary at high K ─────────────────────────
# At K=15 and K=20, compute weighted breed loadings for key breeds
add_line("=" * 70)
add_line("WEIGHTED BREED LOADINGS (Higher K)")
add_line("=" * 70)
add_line("")
add_line("At higher K, populations better resolve individual breeds.")
add_line("Weighted breed loading = sum over populations of")
add_line("  (Bub's proportion in pop) * (breed's mean proportion in pop)")
add_line("")

FOCUS_BREEDS = ['GSD', 'AMST', 'STAF', 'CHOW', 'GOLD', 'BOX', 'ROTT',
                'COLL', 'AKIT', 'HUSK', 'LAB', 'DOBP', 'BSJI']

for k in [k_val for k_val in k_values if k_val >= 10]:
    qfile = os.path.join(ADMIX_DIR, f"pruned.{k}.Q")
    if not os.path.exists(qfile):
        continue
    Q = np.loadtxt(qfile)
    bub_row = Q[bub_idx]

    breed_means = {}
    for breed, indices in breed_indices.items():
        breed_q = Q[indices]
        breed_means[breed] = np.mean(breed_q, axis=0)

    # Weighted breed loading: sum_pop bub_prop[pop] * breed_mean[pop]
    breed_loadings = {}
    for breed in FOCUS_BREEDS:
        if breed in breed_means:
            loading = np.sum(bub_row * breed_means[breed])
            breed_loadings[breed] = loading

    sorted_breeds = sorted(breed_loadings.items(), key=lambda x: -x[1])
    add_line(f"  K={k}:")
    for breed, loading in sorted_breeds:
        if loading > 0.01:
            add_line(f"    {breed:>6}: {loading*100:.1f}%")
    add_line("")

add_line("=" * 70)

# ── Save output ───────────────────────────────────────────────────────
output_path = os.path.join(SUMMARY_DIR, "population_breed_mapping.txt")
with open(output_path, 'w') as f:
    f.write("\n".join(output_lines) + "\n")

print(f"\nSaved: {output_path}")
print("Done! Population-to-breed mapping complete.")
