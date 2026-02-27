# Canine Breed Reanalysis Implementation Plan

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task.

**Goal:** Independently verify Embark's breed calls for Gracchus Babeuf (53.3% GSD, 40.7% APBT, 6% Supermutt) and resolve the Supermutt component using PCA and ADMIXTURE against the NHGRI Parker 2017 reference panel.

**Architecture:** Download public reference genotypes (PLINK format), merge with Embark raw data, run QC, then PCA for clustering visualization and ADMIXTURE for ancestry proportions at multiple K values. All analysis uses PLINK 1.9 (`--dog` flag for canine 38 autosomes), ADMIXTURE 1.3.0, and Python for visualization.

**Tech Stack:** conda (bioconda channel), PLINK 1.9, ADMIXTURE 1.3.0, Python 3.12 (numpy, pandas, matplotlib, scipy, scikit-learn)

---

### Task 1: Create conda environment

**Files:**
- Create: `environment.yml`

**Step 1: Write environment spec**

Create `environment.yml` in project root:

```yaml
name: canine_analysis
channels:
  - bioconda
  - conda-forge
  - defaults
dependencies:
  - plink=1.90b7.7
  - admixture=1.3.0
  - python=3.12
  - numpy
  - pandas
  - matplotlib
  - scipy
  - scikit-learn
  - seaborn
  - openpyxl
```

**Step 2: Create the conda environment**

Run: `conda env create -f /home/jeff/gdrive/Bub_DNA/environment.yml`

**Step 3: Validate tools are installed**

Run:
```bash
conda run -n canine_analysis plink --version
conda run -n canine_analysis admixture --help 2>&1 | head -3
conda run -n canine_analysis python -c "import numpy, pandas, matplotlib, scipy, sklearn; print('All Python packages OK')"
```

Expected: PLINK v1.90b7.x, ADMIXTURE usage message, "All Python packages OK"

---

### Task 2: Create project directory structure

**Step 1: Create all directories**

Run:
```bash
mkdir -p /home/jeff/gdrive/Bub_DNA/data/reference/parker2017
mkdir -p /home/jeff/gdrive/Bub_DNA/data/processed/embark_binary
mkdir -p /home/jeff/gdrive/Bub_DNA/data/processed/merged
mkdir -p /home/jeff/gdrive/Bub_DNA/data/processed/qc
mkdir -p /home/jeff/gdrive/Bub_DNA/results/pca
mkdir -p /home/jeff/gdrive/Bub_DNA/results/admixture
mkdir -p /home/jeff/gdrive/Bub_DNA/results/summary
mkdir -p /home/jeff/gdrive/Bub_DNA/scripts
```

**Step 2: Verify structure**

Run: `find /home/jeff/gdrive/Bub_DNA -type d | sort`

Expected: All directories listed above exist.

---

### Task 3: Download NHGRI Parker 2017 reference dataset

**Files:**
- Download to: `data/reference/parker2017/All_Pure_150k.bed`, `.bim`, `.fam`
- Create: `data/reference/SOURCES.txt`

**Step 1: Download the three PLINK files**

Run:
```bash
cd /home/jeff/gdrive/Bub_DNA/data/reference/parker2017
wget https://research.nhgri.nih.gov/dog_genome/downloads/datasets/SNP/2017-parker-data/All_Pure_150k.bed
wget https://research.nhgri.nih.gov/dog_genome/downloads/datasets/SNP/2017-parker-data/All_Pure_150k.bim
wget https://research.nhgri.nih.gov/dog_genome/downloads/datasets/SNP/2017-parker-data/All_Pure_150k.fam
```

**Step 2: Log the download source**

Create `data/reference/SOURCES.txt`:
```
Parker et al. 2017 — NHGRI Dog Genome Project
Downloaded: 2026-02-23
URL: https://research.nhgri.nih.gov/dog_genome/downloads/datasets/SNP/2017-parker-data/
Files: All_Pure_150k.bed, All_Pure_150k.bim, All_Pure_150k.fam
Citation: Parker HG, Dreger DL, Rimbault M, et al. Cell Reports. 2017;19(4):697-708.
```

**Step 3: Validate the reference dataset with PLINK**

Run:
```bash
conda run -n canine_analysis plink --dog --bfile /home/jeff/gdrive/Bub_DNA/data/reference/parker2017/All_Pure_150k --make-just-fam --out /dev/null 2>&1 | grep -E "loaded|samples|variants"
```

Expected: ~1,356 samples (dogs), ~150,000 variants loaded.

**Step 4: Inspect breed encoding in .fam file**

Run:
```bash
head -20 /home/jeff/gdrive/Bub_DNA/data/reference/parker2017/All_Pure_150k.fam
awk '{print $1}' /home/jeff/gdrive/Bub_DNA/data/reference/parker2017/All_Pure_150k.fam | sort -u | wc -l
awk '{print $1}' /home/jeff/gdrive/Bub_DNA/data/reference/parker2017/All_Pure_150k.fam | sort -u | head -30
```

Expected: Family ID (column 1) encodes breed name or breed code. Count should be ~161 unique breeds. This determines how we extract breed labels for downstream analysis.

**Step 5: Create breed metadata extraction script**

After inspecting the .fam format, write `scripts/extract_breed_labels.py` to produce a clean mapping of sample_id → breed_name. The exact implementation depends on .fam format discovered in Step 4.

---

### Task 4: Convert Embark data to binary PLINK format

**Files:**
- Input: `Embark_Download/31220412002563.tped`, `.tfam`
- Output: `data/processed/embark_binary/embark.bed`, `.bim`, `.fam`

**Step 1: Convert TPED/TFAM to binary PLINK**

Run:
```bash
conda run -n canine_analysis plink --dog \
  --tfile /home/jeff/gdrive/Bub_DNA/Embark_Download/31220412002563 \
  --make-bed \
  --out /home/jeff/gdrive/Bub_DNA/data/processed/embark_binary/embark
```

**Step 2: Validate conversion**

Run:
```bash
conda run -n canine_analysis plink --dog \
  --bfile /home/jeff/gdrive/Bub_DNA/data/processed/embark_binary/embark \
  --freq --out /dev/null 2>&1 | grep -E "loaded|samples|variants"
```

Expected: 1 sample, ~229,988 variants loaded. All 38 autosomal chromosomes represented.

**Step 3: Quick sanity check — chromosome distribution**

Run:
```bash
awk '{print $1}' /home/jeff/gdrive/Bub_DNA/data/processed/embark_binary/embark.bim | sort | uniq -c | sort -rn
```

Expected: SNPs distributed across chromosomes 1–38 (canine autosomes), possibly some on X (39).

---

### Task 5: Identify overlapping SNPs and prepare for merge

**Files:**
- Create: `scripts/find_overlapping_snps.sh`
- Output: `data/processed/merged/common_snps.txt`, `ambiguous_snps.txt`

**Step 1: Extract SNP lists from both datasets**

Run:
```bash
awk '{print $2}' /home/jeff/gdrive/Bub_DNA/data/processed/embark_binary/embark.bim | sort > /tmp/embark_snps.txt
awk '{print $2}' /home/jeff/gdrive/Bub_DNA/data/reference/parker2017/All_Pure_150k.bim | sort > /tmp/ref_snps.txt
comm -12 /tmp/embark_snps.txt /tmp/ref_snps.txt > /home/jeff/gdrive/Bub_DNA/data/processed/merged/common_snps.txt
wc -l /tmp/embark_snps.txt /tmp/ref_snps.txt /home/jeff/gdrive/Bub_DNA/data/processed/merged/common_snps.txt
```

Expected: ~80,000–120,000 overlapping SNP IDs.

**Step 2: Identify ambiguous (A/T and C/G) SNPs to exclude**

These SNPs cannot be reliably strand-aligned between arrays:

Run:
```bash
# From the reference .bim, find A/T and C/G SNPs among the common set
awk '
NR==FNR {snps[$1]; next}
$2 in snps {
  a1=$5; a2=$6;
  if ((a1=="A" && a2=="T") || (a1=="T" && a2=="A") ||
      (a1=="C" && a2=="G") || (a1=="G" && a2=="C"))
    print $2
}' /home/jeff/gdrive/Bub_DNA/data/processed/merged/common_snps.txt \
   /home/jeff/gdrive/Bub_DNA/data/reference/parker2017/All_Pure_150k.bim \
   > /home/jeff/gdrive/Bub_DNA/data/processed/merged/ambiguous_snps.txt

wc -l /home/jeff/gdrive/Bub_DNA/data/processed/merged/ambiguous_snps.txt
```

Expected: Some thousands of ambiguous SNPs identified for exclusion.

**Step 3: Create filtered SNP list (common minus ambiguous)**

Run:
```bash
comm -23 \
  /home/jeff/gdrive/Bub_DNA/data/processed/merged/common_snps.txt \
  <(sort /home/jeff/gdrive/Bub_DNA/data/processed/merged/ambiguous_snps.txt) \
  > /home/jeff/gdrive/Bub_DNA/data/processed/merged/merge_snps.txt
wc -l /home/jeff/gdrive/Bub_DNA/data/processed/merged/merge_snps.txt
```

Expected: Slightly fewer than the common SNP count (ambiguous ones removed).

---

### Task 6: Merge Embark data with reference panel

**Files:**
- Output: `data/processed/merged/merged.bed`, `.bim`, `.fam`

**Step 1: Extract common non-ambiguous SNPs from both datasets**

Run:
```bash
# Extract from reference
conda run -n canine_analysis plink --dog \
  --bfile /home/jeff/gdrive/Bub_DNA/data/reference/parker2017/All_Pure_150k \
  --extract /home/jeff/gdrive/Bub_DNA/data/processed/merged/merge_snps.txt \
  --make-bed \
  --out /home/jeff/gdrive/Bub_DNA/data/processed/merged/ref_common

# Extract from Embark
conda run -n canine_analysis plink --dog \
  --bfile /home/jeff/gdrive/Bub_DNA/data/processed/embark_binary/embark \
  --extract /home/jeff/gdrive/Bub_DNA/data/processed/merged/merge_snps.txt \
  --make-bed \
  --out /home/jeff/gdrive/Bub_DNA/data/processed/merged/embark_common
```

**Step 2: Attempt merge**

Run:
```bash
conda run -n canine_analysis plink --dog \
  --bfile /home/jeff/gdrive/Bub_DNA/data/processed/merged/ref_common \
  --bmerge /home/jeff/gdrive/Bub_DNA/data/processed/merged/embark_common \
  --make-bed \
  --out /home/jeff/gdrive/Bub_DNA/data/processed/merged/merged
```

If PLINK reports strand-flip errors, it will create a `.missnp` file. In that case:

**Step 3 (conditional): Resolve strand flips**

Run:
```bash
# Flip strands on Embark data for mismatched SNPs
conda run -n canine_analysis plink --dog \
  --bfile /home/jeff/gdrive/Bub_DNA/data/processed/merged/embark_common \
  --flip /home/jeff/gdrive/Bub_DNA/data/processed/merged/merged-merge.missnp \
  --make-bed \
  --out /home/jeff/gdrive/Bub_DNA/data/processed/merged/embark_flipped

# Retry merge
conda run -n canine_analysis plink --dog \
  --bfile /home/jeff/gdrive/Bub_DNA/data/processed/merged/ref_common \
  --bmerge /home/jeff/gdrive/Bub_DNA/data/processed/merged/embark_flipped \
  --make-bed \
  --out /home/jeff/gdrive/Bub_DNA/data/processed/merged/merged
```

If there are still mismatches after flipping, exclude those SNPs:

```bash
# Exclude remaining problem SNPs
conda run -n canine_analysis plink --dog \
  --bfile /home/jeff/gdrive/Bub_DNA/data/processed/merged/ref_common \
  --exclude /home/jeff/gdrive/Bub_DNA/data/processed/merged/merged-merge.missnp \
  --make-bed \
  --out /home/jeff/gdrive/Bub_DNA/data/processed/merged/ref_clean

conda run -n canine_analysis plink --dog \
  --bfile /home/jeff/gdrive/Bub_DNA/data/processed/merged/embark_flipped \
  --exclude /home/jeff/gdrive/Bub_DNA/data/processed/merged/merged-merge.missnp \
  --make-bed \
  --out /home/jeff/gdrive/Bub_DNA/data/processed/merged/embark_clean

conda run -n canine_analysis plink --dog \
  --bfile /home/jeff/gdrive/Bub_DNA/data/processed/merged/ref_clean \
  --bmerge /home/jeff/gdrive/Bub_DNA/data/processed/merged/embark_clean \
  --make-bed \
  --out /home/jeff/gdrive/Bub_DNA/data/processed/merged/merged
```

**Step 4: Validate merge**

Run:
```bash
conda run -n canine_analysis plink --dog \
  --bfile /home/jeff/gdrive/Bub_DNA/data/processed/merged/merged \
  --missing --out /tmp/merge_check 2>&1 | grep -E "loaded|variants|samples"
```

Expected: ~1,357 samples (1,356 reference + 1 Embark), ~70,000–120,000 variants.

---

### Task 7: Quality control filtering

**Files:**
- Output: `data/processed/qc/qc_filtered.bed/.bim/.fam`, `data/processed/qc/pruned.bed/.bim/.fam`

**Step 1: Apply SNP-level QC filters**

Run:
```bash
conda run -n canine_analysis plink --dog \
  --bfile /home/jeff/gdrive/Bub_DNA/data/processed/merged/merged \
  --geno 0.05 \
  --maf 0.01 \
  --hwe 1e-6 \
  --make-bed \
  --out /home/jeff/gdrive/Bub_DNA/data/processed/qc/qc_filtered
```

Expected: Some SNPs removed for missingness, low MAF, or HWE deviation. Log shows counts of SNPs removed at each step.

**Step 2: LD pruning for PCA and ADMIXTURE**

Run:
```bash
# Identify SNPs in approximate linkage equilibrium
conda run -n canine_analysis plink --dog \
  --bfile /home/jeff/gdrive/Bub_DNA/data/processed/qc/qc_filtered \
  --indep-pairwise 50 5 0.2 \
  --out /home/jeff/gdrive/Bub_DNA/data/processed/qc/ld_prune

# Extract pruned SNPs
conda run -n canine_analysis plink --dog \
  --bfile /home/jeff/gdrive/Bub_DNA/data/processed/qc/qc_filtered \
  --extract /home/jeff/gdrive/Bub_DNA/data/processed/qc/ld_prune.prune.in \
  --make-bed \
  --out /home/jeff/gdrive/Bub_DNA/data/processed/qc/pruned
```

**Step 3: Validate QC output**

Run:
```bash
wc -l /home/jeff/gdrive/Bub_DNA/data/processed/qc/qc_filtered.bim
wc -l /home/jeff/gdrive/Bub_DNA/data/processed/qc/ld_prune.prune.in
wc -l /home/jeff/gdrive/Bub_DNA/data/processed/qc/pruned.bim
wc -l /home/jeff/gdrive/Bub_DNA/data/processed/qc/pruned.fam
```

Expected: QC-filtered ~60,000–100,000 SNPs; after LD pruning ~20,000–50,000 SNPs; sample count unchanged (~1,357).

---

### Task 8: PCA analysis

**Files:**
- Output: `results/pca/pca.eigenval`, `pca.eigenvec`
- Create: `scripts/plot_pca.py`
- Output: `results/pca/pca_pc1_pc2.png`, `pca_pc2_pc3.png`, `nearest_breeds.txt`

**Step 1: Run PCA in PLINK**

Run:
```bash
conda run -n canine_analysis plink --dog \
  --bfile /home/jeff/gdrive/Bub_DNA/data/processed/qc/pruned \
  --pca 20 \
  --out /home/jeff/gdrive/Bub_DNA/results/pca/pca
```

Expected: Creates `pca.eigenval` (20 eigenvalues) and `pca.eigenvec` (1,357 rows x 22 columns: FID, IID, PC1–PC20).

**Step 2: Validate PCA output**

Run:
```bash
wc -l /home/jeff/gdrive/Bub_DNA/results/pca/pca.eigenvec
head -3 /home/jeff/gdrive/Bub_DNA/results/pca/pca.eigenvec
cat /home/jeff/gdrive/Bub_DNA/results/pca/pca.eigenval
```

Expected: 1,357 rows in eigenvec, 20 eigenvalues in eigenval. Bub's sample should be identifiable by its FID/IID from the Embark .fam file.

**Step 3: Write PCA visualization and nearest-neighbor script**

Create `scripts/plot_pca.py`:

```python
#!/usr/bin/env python3
"""PCA visualization and nearest-breed-centroid analysis for Bub."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.spatial.distance import cdist
import sys
import os

PROJECT = "/home/jeff/gdrive/Bub_DNA"

# Load PCA results
eigenvec = pd.read_csv(
    f"{PROJECT}/results/pca/pca.eigenvec",
    sep=r"\s+", header=None,
    names=["FID", "IID"] + [f"PC{i}" for i in range(1, 21)]
)
eigenval = np.loadtxt(f"{PROJECT}/results/pca/pca.eigenval")

# Identify Bub (Embark sample)
bub_mask = eigenvec["FID"].str.contains("31220412002563") | eigenvec["IID"].str.contains("31220412002563")
if bub_mask.sum() == 0:
    # Try matching by unique FID not in reference
    print("WARNING: Could not find Bub by Embark ID, checking for unique sample...")
    # Fallback: Bub is the sample whose FID doesn't match any reference breed pattern
    # This will need adjustment based on actual .fam format
    sys.exit(1)

bub = eigenvec[bub_mask].iloc[0]
ref = eigenvec[~bub_mask].copy()

# Breed labels from FID (first column of .fam)
ref["breed"] = ref["FID"]

# Compute breed centroids
pc_cols = [f"PC{i}" for i in range(1, 11)]  # Use first 10 PCs
centroids = ref.groupby("breed")[pc_cols].mean()

# Distance from Bub to each breed centroid
bub_pcs = bub[pc_cols].values.astype(float).reshape(1, -1)
dists = cdist(bub_pcs, centroids[pc_cols].values, metric="euclidean")[0]
centroids["distance_to_bub"] = dists
nearest = centroids.sort_values("distance_to_bub").head(10)

print("\n=== Top 10 nearest breeds to Bub (PCA Euclidean distance) ===")
for breed, row in nearest.iterrows():
    print(f"  {breed}: {row['distance_to_bub']:.6f}")

nearest[["distance_to_bub"]].to_csv(f"{PROJECT}/results/pca/nearest_breeds.txt", sep="\t")

# Variance explained
var_explained = eigenval / eigenval.sum() * 100

# Plot PC1 vs PC2
fig, ax = plt.subplots(figsize=(14, 10))
# Color reference by breed (use grey for most, highlight key breeds)
key_breeds_patterns = {
    "German_Shepherd": "blue",
    "GermanShepherd": "blue",
    "GERMAN_SHEPHERD": "blue",
    "Pit_Bull": "red",
    "PitBull": "red",
    "APBT": "red",
    "AmericanPitBull": "red",
    "Chow": "orange",
    "Golden_Retriever": "green",
    "GoldenRetriever": "green",
}

# Default: plot all reference as grey
ax.scatter(ref["PC1"], ref["PC2"], c="lightgrey", s=8, alpha=0.5, label="Other breeds")

# Highlight key breeds
for pattern, color in key_breeds_patterns.items():
    mask = ref["breed"].str.contains(pattern, case=False, na=False)
    if mask.any():
        ax.scatter(ref.loc[mask, "PC1"], ref.loc[mask, "PC2"],
                   c=color, s=25, alpha=0.8, label=pattern.replace("_", " "))

# Plot Bub
ax.scatter(float(bub["PC1"]), float(bub["PC2"]),
           c="black", s=200, marker="*", zorder=10, label="Bub (Gracchus Babeuf)")

ax.set_xlabel(f"PC1 ({var_explained[0]:.1f}% variance)")
ax.set_ylabel(f"PC2 ({var_explained[1]:.1f}% variance)")
ax.set_title("PCA: Bub vs. 161 Reference Breeds")
ax.legend(loc="best", fontsize=8)
plt.tight_layout()
plt.savefig(f"{PROJECT}/results/pca/pca_pc1_pc2.png", dpi=150)
print(f"\nSaved: results/pca/pca_pc1_pc2.png")

# Plot PC2 vs PC3
fig, ax = plt.subplots(figsize=(14, 10))
ax.scatter(ref["PC2"], ref["PC3"], c="lightgrey", s=8, alpha=0.5, label="Other breeds")
for pattern, color in key_breeds_patterns.items():
    mask = ref["breed"].str.contains(pattern, case=False, na=False)
    if mask.any():
        ax.scatter(ref.loc[mask, "PC2"], ref.loc[mask, "PC3"],
                   c=color, s=25, alpha=0.8, label=pattern.replace("_", " "))
ax.scatter(float(bub["PC2"]), float(bub["PC3"]),
           c="black", s=200, marker="*", zorder=10, label="Bub")
ax.set_xlabel(f"PC2 ({var_explained[1]:.1f}% variance)")
ax.set_ylabel(f"PC3 ({var_explained[2]:.1f}% variance)")
ax.set_title("PCA: PC2 vs PC3")
ax.legend(loc="best", fontsize=8)
plt.tight_layout()
plt.savefig(f"{PROJECT}/results/pca/pca_pc2_pc3.png", dpi=150)
print(f"Saved: results/pca/pca_pc2_pc3.png")
```

**Note:** The breed name patterns in `key_breeds_patterns` will need to be adjusted after Task 3, Step 4 reveals the actual breed encoding in the .fam file. The script above shows the structure; exact breed name strings will be finalized during implementation.

**Step 4: Run the PCA script**

Run:
```bash
conda run -n canine_analysis python /home/jeff/gdrive/Bub_DNA/scripts/plot_pca.py
```

Expected: Two PNG plots saved, top 10 nearest breeds printed to console, `nearest_breeds.txt` written.

**Step 5: Validate — Bub should be near GSD and APBT clusters**

Check that German Shepherd Dog and American Pit Bull Terrier (or their .fam-encoded equivalents) appear in the top 5 nearest breeds.

---

### Task 9: ADMIXTURE analysis

**Files:**
- Output: `results/admixture/pruned.K.Q` and `.P` for K=2..10
- Create: `scripts/run_admixture.sh`
- Create: `scripts/plot_admixture.py`
- Output: `results/admixture/cv_errors.txt`, `results/admixture/bub_ancestry_*.png`

**Step 1: Write ADMIXTURE runner script**

Create `scripts/run_admixture.sh`:

```bash
#!/bin/bash
# Run ADMIXTURE for K=2 through K=10 with cross-validation
# ADMIXTURE requires being run from the directory containing the .bed file
# and uses numeric chromosomes (which canine data already has)

set -euo pipefail

PROJECT="/home/jeff/gdrive/Bub_DNA"
INPUT="$PROJECT/data/processed/qc/pruned"
OUTDIR="$PROJECT/results/admixture"

cd "$OUTDIR"

for K in $(seq 2 10); do
    echo "=== Running ADMIXTURE K=$K ==="
    admixture --cv "${INPUT}.bed" $K 2>&1 | tee admixture_K${K}.log
    echo ""
done

# Extract CV errors
echo "=== Cross-validation errors ==="
grep -h "CV error" admixture_K*.log | tee cv_errors.txt
```

**Step 2: Run ADMIXTURE**

Run:
```bash
conda run -n canine_analysis bash /home/jeff/gdrive/Bub_DNA/scripts/run_admixture.sh
```

Expected: For each K, produces `pruned.K.Q` (ancestry proportions matrix, N_samples x K columns) and `pruned.K.P` (allele frequency matrix). Cross-validation errors printed at end.

Note: ADMIXTURE may take 5-30 minutes per K value depending on dataset size. Total runtime ~30 min to several hours.

**Step 3: Validate ADMIXTURE output**

Run:
```bash
ls -la /home/jeff/gdrive/Bub_DNA/results/admixture/pruned.*.Q
wc -l /home/jeff/gdrive/Bub_DNA/results/admixture/pruned.*.Q
cat /home/jeff/gdrive/Bub_DNA/results/admixture/cv_errors.txt
```

Expected: 9 .Q files (K=2 through 10), each with ~1,357 rows. CV errors should decrease then increase, with a minimum indicating optimal K.

**Step 4: Write ADMIXTURE visualization script**

Create `scripts/plot_admixture.py`:

```python
#!/usr/bin/env python3
"""Visualize ADMIXTURE results and extract Bub's ancestry proportions."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import re
import os

PROJECT = "/home/jeff/gdrive/Bub_DNA"
RESULT_DIR = f"{PROJECT}/results/admixture"
SUMMARY_DIR = f"{PROJECT}/results/summary"

# Load sample order from .fam file
fam = pd.read_csv(
    f"{PROJECT}/data/processed/qc/pruned.fam",
    sep=r"\s+", header=None,
    names=["FID", "IID", "father", "mother", "sex", "pheno"]
)

# Find Bub's row index
bub_idx = fam.index[
    fam["FID"].str.contains("31220412002563") | fam["IID"].str.contains("31220412002563")
]
if len(bub_idx) == 0:
    raise ValueError("Could not find Bub in .fam file")
bub_row = bub_idx[0]
print(f"Bub is sample index {bub_row} (FID: {fam.loc[bub_row, 'FID']})")

# Parse CV errors
cv_errors = {}
with open(f"{RESULT_DIR}/cv_errors.txt") as f:
    for line in f:
        m = re.search(r"K=(\d+)\):\s+([\d.]+)", line)
        if m:
            cv_errors[int(m.group(1))] = float(m.group(2))

optimal_k = min(cv_errors, key=cv_errors.get)
print(f"\nOptimal K = {optimal_k} (CV error = {cv_errors[optimal_k]:.5f})")

# Plot CV error curve
fig, ax = plt.subplots(figsize=(8, 5))
ks = sorted(cv_errors.keys())
ax.plot(ks, [cv_errors[k] for k in ks], "o-", color="steelblue")
ax.axvline(optimal_k, color="red", linestyle="--", alpha=0.7, label=f"Optimal K={optimal_k}")
ax.set_xlabel("K (number of ancestral populations)")
ax.set_ylabel("Cross-validation error")
ax.set_title("ADMIXTURE Cross-Validation Error")
ax.legend()
ax.set_xticks(ks)
plt.tight_layout()
plt.savefig(f"{RESULT_DIR}/cv_error_plot.png", dpi=150)
print(f"Saved: results/admixture/cv_error_plot.png")

# Extract and display Bub's ancestry at each K
print("\n=== Bub's ancestry proportions at each K ===")
bub_ancestry = {}
for k in ks:
    q_file = f"{RESULT_DIR}/pruned.{k}.Q"
    if os.path.exists(q_file):
        Q = np.loadtxt(q_file)
        bub_q = Q[bub_row]
        bub_ancestry[k] = bub_q
        components = ", ".join([f"Pop{i+1}: {v:.3f}" for i, v in enumerate(bub_q) if v > 0.01])
        print(f"  K={k}: {components}")

# Plot Bub's ancestry as stacked bars across K values
fig, axes = plt.subplots(len(ks), 1, figsize=(10, 2 * len(ks)), sharex=False)
colors = plt.cm.Set3(np.linspace(0, 1, max(ks)))

for idx, k in enumerate(ks):
    ax = axes[idx] if len(ks) > 1 else axes
    q = bub_ancestry[k]
    left = 0
    for i, val in enumerate(q):
        ax.barh(0, val, left=left, color=colors[i], edgecolor="white", linewidth=0.5)
        if val > 0.05:
            ax.text(left + val / 2, 0, f"{val:.1%}", ha="center", va="center", fontsize=8)
        left += val
    ax.set_xlim(0, 1)
    ax.set_yticks([])
    ax.set_ylabel(f"K={k}", fontsize=10)
    if idx == 0:
        ax.set_title("Bub's Ancestry Proportions Across K Values")

axes[-1].set_xlabel("Proportion")
plt.tight_layout()
plt.savefig(f"{RESULT_DIR}/bub_ancestry_all_k.png", dpi=150)
print(f"Saved: results/admixture/bub_ancestry_all_k.png")

# Save Bub's ancestry summary
with open(f"{SUMMARY_DIR}/bub_admixture_summary.txt", "w") as f:
    f.write("K\tComponents (>1%)\n")
    for k in ks:
        q = bub_ancestry[k]
        components = ", ".join([f"Pop{i+1}:{v:.3f}" for i, v in enumerate(q) if v > 0.01])
        f.write(f"{k}\t{components}\n")
    f.write(f"\nOptimal K: {optimal_k}\n")
    f.write(f"CV error at optimal K: {cv_errors[optimal_k]:.5f}\n")

print(f"Saved: results/summary/bub_admixture_summary.txt")
```

**Step 5: Run the ADMIXTURE visualization script**

Run:
```bash
conda run -n canine_analysis python /home/jeff/gdrive/Bub_DNA/scripts/plot_admixture.py
```

Expected: CV error plot, ancestry bar plot, and summary text file generated.

---

### Task 10: Map ADMIXTURE populations to breed names

**Files:**
- Create: `scripts/map_populations_to_breeds.py`
- Output: `results/summary/population_breed_mapping.txt`

**Step 1: Write population-to-breed mapping script**

At each K, each ADMIXTURE "population" is anonymous (Pop1, Pop2, ...). To identify which breeds they correspond to, find which reference breed has the highest mean proportion for each population.

Create `scripts/map_populations_to_breeds.py`:

```python
#!/usr/bin/env python3
"""Map ADMIXTURE anonymous populations to breed names using reference samples."""

import numpy as np
import pandas as pd
import os

PROJECT = "/home/jeff/gdrive/Bub_DNA"

# Load sample info
fam = pd.read_csv(
    f"{PROJECT}/data/processed/qc/pruned.fam",
    sep=r"\s+", header=None,
    names=["FID", "IID", "father", "mother", "sex", "pheno"]
)

# Identify Bub vs reference
bub_mask = fam["FID"].str.contains("31220412002563") | fam["IID"].str.contains("31220412002563")
ref_mask = ~bub_mask
bub_row = fam.index[bub_mask][0]

# For each K, find the dominant breed in each population
for k in range(2, 11):
    q_file = f"{PROJECT}/results/admixture/pruned.{k}.Q"
    if not os.path.exists(q_file):
        continue

    Q = np.loadtxt(q_file)
    df = pd.DataFrame(Q, columns=[f"Pop{i+1}" for i in range(k)])
    df["breed"] = fam["FID"].values

    # For reference samples only, compute mean ancestry per breed per population
    ref_df = df[ref_mask.values]
    breed_means = ref_df.groupby("breed")[[f"Pop{i+1}" for i in range(k)]].mean()

    print(f"\n=== K={k} — Population-to-Breed Mapping ===")
    for pop_col in [f"Pop{i+1}" for i in range(k)]:
        top_breed = breed_means[pop_col].idxmax()
        top_val = breed_means[pop_col].max()
        # Also show top 3 breeds for this population
        top3 = breed_means[pop_col].nlargest(3)
        top3_str = ", ".join([f"{b}({v:.2f})" for b, v in top3.items()])
        print(f"  {pop_col}: dominant = {top_breed} ({top_val:.2f})  |  top3: {top3_str}")

    # Show Bub's proportions with breed labels
    bub_q = Q[bub_row]
    print(f"  Bub: {', '.join([f'Pop{i+1}={v:.3f}' for i, v in enumerate(bub_q) if v > 0.01])}")
```

**Step 2: Run the mapping script**

Run:
```bash
conda run -n canine_analysis python /home/jeff/gdrive/Bub_DNA/scripts/map_populations_to_breeds.py
```

Expected: At the optimal K, Bub's two largest components should map to breeds dominated by German Shepherd and APBT reference samples. Minor components may reveal the Supermutt identity.

---

### Task 11: Generate final synthesis report

**Files:**
- Create: `scripts/generate_report.py`
- Output: `results/summary/final_report.txt`

**Step 1: Write synthesis script**

Create `scripts/generate_report.py` that:
1. Loads Embark's breed calls from the Excel file
2. Loads PCA nearest-neighbor results
3. Loads ADMIXTURE ancestry proportions at optimal K with breed mappings
4. Compares and prints a structured summary
5. Specifically addresses the Supermutt question

**Step 2: Run synthesis**

Run:
```bash
conda run -n canine_analysis python /home/jeff/gdrive/Bub_DNA/scripts/generate_report.py
```

Expected output structure:
```
=== Breed Reanalysis Report: Gracchus Babeuf ===

EMBARK RESULTS:
  German Shepherd Dog: 53.3%
  American Pit Bull Terrier: 40.7%
  Supermutt: 6.0%
  Trace: Chow Chow, Golden Retriever

INDEPENDENT REANALYSIS:
  PCA nearest breeds: [top 5 with distances]
  ADMIXTURE (K=optimal):
    Component 1 (mapped to X breed): NN.N%
    Component 2 (mapped to Y breed): NN.N%
    [minor components]

COMPARISON:
  GSD: Embark 53.3% vs Reanalysis NN.N% — [concordant/discordant]
  APBT: Embark 40.7% vs Reanalysis NN.N% — [concordant/discordant]

SUPERMUTT INVESTIGATION:
  [Findings from higher-K ADMIXTURE analysis]
  [Whether trace Chow Chow / Golden Retriever signal is detected]
```

---

### Task 12: Final validation and cleanup

**Step 1: Verify all expected output files exist**

Run:
```bash
echo "=== Checking all expected outputs ==="
for f in \
  data/reference/parker2017/All_Pure_150k.bed \
  data/reference/SOURCES.txt \
  data/processed/embark_binary/embark.bed \
  data/processed/merged/merged.bed \
  data/processed/qc/pruned.bed \
  results/pca/pca.eigenvec \
  results/pca/pca_pc1_pc2.png \
  results/pca/pca_pc2_pc3.png \
  results/pca/nearest_breeds.txt \
  results/admixture/cv_errors.txt \
  results/admixture/cv_error_plot.png \
  results/admixture/bub_ancestry_all_k.png \
  results/summary/bub_admixture_summary.txt \
  results/summary/final_report.txt; do
  if [ -f "/home/jeff/gdrive/Bub_DNA/$f" ]; then
    echo "  OK: $f"
  else
    echo "  MISSING: $f"
  fi
done
```

**Step 2: Verify no raw data was modified**

Run:
```bash
md5sum /home/jeff/gdrive/Bub_DNA/Embark_Download/31220412002563.tped
md5sum /home/jeff/gdrive/Bub_DNA/Embark_Download/31220412002563.tfam
```

Record these checksums in `results/summary/data_integrity.txt` to confirm raw data was never modified.
