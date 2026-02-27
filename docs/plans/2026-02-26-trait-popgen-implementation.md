# Trait Genetics & Population Genetics Implementation Plan

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task.

**Goal:** Analyze Bub's coat color genetics, body size loci, health variants, genomic divergence from breed references, and wolf haplotype sharing.

**Architecture:** Five independent Python scripts, each parsing Embark data (Excel + TPED) and/or computing against the merged reference panel. Coat color/size/health analyses primarily interpret Embark's trait genotypes with independent TPED verification where possible. Selection scan and wolf sharing compute novel statistics from the QC-filtered genotype data.

**Tech Stack:** Python 3.12, pandas, numpy, matplotlib, openpyxl, scipy, PLINK 1.9. All run via `conda run -n canine_analysis`.

---

## Shared Constants & Conventions

All scripts must follow these project conventions (from existing `scripts/`):

```python
#!/usr/bin/env python3
"""Script docstring."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pathlib import Path

PROJECT = Path("/home/jeff/gdrive/Bub_DNA")
BUB_IDX = 1302
BUB_PATTERN = "31220412002563"
N_AUTOSOMES = 38

POP_COLORS = {
    "GSD": "#2166ac", "Bully": "#d6604d",
    "CHOW": "#9970ab", "GOLD": "#1b7837", "Other": "#cccccc",
}
```

- **Plots:** `dpi=150`, `bbox_inches="tight"`, `tight_layout()`, spines off top/right
- **Text output:** `#`-prefixed headers, fixed-width f-string columns
- **Output dirs:** `results/traits/` and `results/popgen/`, created with `mkdir(parents=True, exist_ok=True)`
- **PLINK:** Always `--dog` flag. Run via `conda run -n canine_analysis plink ...`
- **Embark Excel:** 3 columns `(category, name, value)`, 305 rows. Load with `pd.read_excel(...)`

---

## Task 1: Coat Color Genetics

**Files:**
- Create: `scripts/coat_color_analysis.py`
- Read: `Embark_Download/Embark-full-results-data-31220412002563.xlsx`
- Read: `Embark_Download/31220412002563.tped`
- Output: `results/traits/coat_color_summary.txt`, `results/traits/coat_color_pathway.png`

### Step 1: Write the script

The script must:
1. Load Embark Excel, extract all trait rows (category == "Trait")
2. Build a coat color locus table from the known Embark genotype calls:

| Embark Name | Locus | Genotype | Interpretation |
|------------|-------|----------|----------------|
| Dark or Light Fur | E (MC1R) | EmEm | Melanistic mask, homozygous |
| Facial Fur Pattern | E (MC1R) | EmEm | (Same locus, confirms mask) |
| Hidden Patterning | K (CBD103) | KyKy | Allows ASIP expression |
| Body Pattern | A (ASIP) | AyAt | Fawn/sable (Ay dominant over at) |
| Brown or Black Pigment | B (TYRP1) | BB | Black eumelanin (not brown) |
| Color Dilution | D (MLPH) | Dd | Carrier for dilution (not expressed) |
| White Spotting | S (MITF) | Ssp | Some white spotting (S partially dominant) |
| Merle | M (PMEL17) | mm | No merle |
| Harlequin | H | hh | No harlequin |
| Roan | R | rr | No roan |
| Furnishings | F (RSPO2) | II | No furnishings (smooth face) |
| Coat Length | L (FGF5) | ShSh | Short coat |
| Shedding | — | CT | Heterozygous (moderate shedding) |
| Coat Texture | — | CC | Straight coat |
| Saddle Tan | RALY | NN | No saddle tan modifier |
| Dark brown pigment | — | NN | No dark brown override |
| Red Pigment Intensity | — | Intermediate | Mid-range pheomelanin |

3. For each major locus, define the phenotype determination logic:

```python
COAT_LOCI = [
    {
        "locus": "E (MC1R)",
        "embark_name": "Dark or Light Fur",
        "genotype": None,  # filled from Excel
        "alleles": {"Em": "Melanistic mask", "E": "Normal extension",
                    "Eg": "Grizzle", "eh": "Sable (cocker)", "e": "Recessive red"},
        "dominance": "Em > Eg > E > eh > e",
        "chr": 5, "gene": "MC1R",
    },
    {
        "locus": "K (CBD103)",
        "embark_name": "Hidden Patterning",
        "genotype": None,
        "alleles": {"KB": "Dominant black", "kbr": "Brindle", "ky": "Allows ASIP"},
        "dominance": "KB > kbr > ky",
        "chr": 16, "gene": "CBD103",
    },
    {
        "locus": "A (ASIP)",
        "embark_name": "Body Pattern",
        "genotype": None,
        "alleles": {"Ay": "Fawn/sable", "aw": "Wild sable", "at": "Tan point",
                    "a": "Recessive black"},
        "dominance": "Ay > aw > at > a",
        "chr": 24, "gene": "ASIP",
    },
    {
        "locus": "B (TYRP1)",
        "embark_name": "Brown or Black Pigment",
        "genotype": None,
        "alleles": {"B": "Black eumelanin", "b": "Brown eumelanin"},
        "dominance": "B > b",
        "chr": 11, "gene": "TYRP1",
    },
    {
        "locus": "D (MLPH)",
        "embark_name": "Color Dilution",
        "genotype": None,
        "alleles": {"D": "Full color", "d": "Dilute"},
        "dominance": "D > d",
        "chr": 25, "gene": "MLPH",
    },
    {
        "locus": "S (MITF)",
        "embark_name": "White Spotting",
        "genotype": None,
        "alleles": {"S": "Solid", "sp": "Piebald"},
        "dominance": "S partially dominant over sp",
        "chr": 20, "gene": "MITF",
    },
    {
        "locus": "M (PMEL17)",
        "embark_name": "Merle",
        "genotype": None,
        "alleles": {"M": "Merle", "m": "Non-merle"},
        "dominance": "M > m",
        "chr": 10, "gene": "PMEL17",
    },
]
```

4. Walk through the epistasis pathway to predict phenotype:
   - E locus: Em/Em → mask present on any base color
   - K locus: ky/ky → ASIP expression allowed
   - A locus: Ay/at → fawn/sable (Ay dominant)
   - B locus: B/B → black eumelanin in mask and any dark areas
   - D locus: D/d → full color (D dominant), but carrier for dilution
   - Result: **Fawn/sable body with black mask, no dilution, short straight coat**

5. Generate `coat_color_pathway.png`:
   - A flowchart/decision tree showing the epistasis cascade:
     - Top: E locus → determines if mask/normal/recessive red
     - Next: K locus → determines if dominant black overrides ASIP
     - Next: A locus → determines base pattern (fawn, sable, tan point, etc.)
     - Modifiers: B, D, S, M
   - Highlight Bub's path through the tree in bold/color
   - Show final predicted phenotype vs actual appearance description
   - Use a clean multi-row layout with boxes and arrows (matplotlib patches/annotations)

6. Generate `coat_color_summary.txt`:
   ```
   # Bub (Gracchus Babeuf) — Coat Color Genetics
   # Generated: YYYY-MM-DD
   #
   # Predicted: Fawn/sable with black melanistic mask, full color, short straight coat
   # Actual: Light brown, lighter ventral, black face mask, short coat
   # Match: YES
   #
   # Locus          Gene     Chr  Genotype  Phenotype Effect              Breed Origin
   # E (MC1R)       MC1R     5    EmEm      Melanistic mask (homozygous)  GSD common
   # K (CBD103)     CBD103   16   KyKy      Allows ASIP expression        Both breeds
   # A (ASIP)       ASIP     24   AyAt      Fawn/sable (carrier tan pt)   GSD: Ay, APBT: at
   # ...
   ```
   Include a "Breed Origin" column noting which breed likely contributed each allele (based on allele frequencies in GSDs vs pit bulls from literature).

7. Validation: After writing the summary, print and verify that:
   - All 7 major loci have genotypes extracted
   - Predicted phenotype matches actual description
   - No missing data

### Step 2: Run the script

```bash
conda run -n canine_analysis python scripts/coat_color_analysis.py
```

Expected: Script completes, prints locus table and prediction. Creates 2 output files.

### Step 3: Verify output

Check that `results/traits/coat_color_summary.txt` exists and contains all loci.
Check that `results/traits/coat_color_pathway.png` renders correctly.

### Step 4: Commit

```bash
git add scripts/coat_color_analysis.py results/traits/
git commit -m "feat: add coat color genetics analysis"
```

---

## Task 2: Body Size Loci

**Files:**
- Create: `scripts/body_size_analysis.py`
- Read: `Embark_Download/Embark-full-results-data-31220412002563.xlsx`
- Output: `results/traits/body_size_summary.txt`, `results/traits/body_size_alleles.png`

### Step 1: Write the script

The script must:
1. Load Embark Excel, extract body size and genetic stats rows:
   - Predicted Adult Weight: `65.65 lbs`
   - Body Size 1-5: `NN`, `GG`, `TT`, `GG`, `CC`

2. Map the 5 Embark "Body Size" entries to known canine size genes. The standard mapping from Embark/published literature:

```python
SIZE_LOCI = [
    {
        "embark_name": "Body Size 1",
        "gene": "IGF1",
        "chr": 15,
        "position_mb": 41.2,
        "genotype": None,  # from Excel
        "large_allele": "N",  # reference/ancestral = large
        "small_allele": "variant",
        "effect": "Largest single size effect (~15 lbs)",
    },
    {
        "embark_name": "Body Size 2",
        "gene": "LCORL/NCAPG",
        "chr": 3,
        "position_mb": 91.0,
        "genotype": None,
        "large_allele": "G",
        "small_allele": "variant",
        "effect": "Height / leg length",
    },
    {
        "embark_name": "Body Size 3",
        "gene": "STC2",
        "chr": 4,
        "position_mb": 39.2,
        "genotype": None,
        "large_allele": "T",
        "small_allele": "variant",
        "effect": "Size modifier",
    },
    {
        "embark_name": "Body Size 4",
        "gene": "GHR",
        "chr": 4,
        "position_mb": 67.0,
        "genotype": None,
        "large_allele": "G",
        "small_allele": "variant",
        "effect": "Growth hormone receptor",
    },
    {
        "embark_name": "Body Size 5",
        "gene": "HMGA2",
        "chr": 10,
        "position_mb": 8.1,
        "genotype": None,
        "large_allele": "C",
        "small_allele": "variant",
        "effect": "Toy / small body size",
    },
]
```

3. For each locus, classify the genotype:
   - Homozygous large allele → "Large" (+)
   - Heterozygous → "Intermediate" (0)
   - Homozygous small allele → "Small" (-)

4. Compute a simple additive prediction:
   - Count large-allele copies across all 5 loci (max 10)
   - Map to approximate weight range using published breed size distributions
   - Compare with Embark's predicted weight (65.65 lbs) and actual (~70 lbs)

5. Create context by showing where Bub falls among his breeds:
   - GSD typical: 65-90 lbs (males)
   - APBT typical: 35-60 lbs (males)
   - Expected for ~50/50 mix: 50-75 lbs
   - Actual: ~70 lbs (toward GSD end)

6. Generate `body_size_alleles.png`:
   - Top panel: Horizontal bar for each locus showing genotype (colored: large=blue, intermediate=yellow, small=red)
   - Bottom panel: Weight distribution context — show GSD range, APBT range, expected mix range, Embark prediction (65.65), and actual weight (70) as markers on a number line
   - Clean styling matching project conventions

7. Generate `body_size_summary.txt`:
   ```
   # Bub — Body Size Loci Analysis
   # Embark Predicted Weight: 65.65 lbs
   # Actual Weight: ~70 lbs
   #
   # Locus     Gene        Chr  Genotype  Allele Effect    Size Class
   # Size 1    IGF1        15   NN        Large/Large       Large
   # Size 2    LCORL       3    GG        Large/Large       Large
   # ...
   #
   # All 5 loci: X/10 large alleles
   # Interpretation: ...
   ```

### Step 2: Run the script

```bash
conda run -n canine_analysis python scripts/body_size_analysis.py
```

### Step 3: Verify output

Check outputs exist and genotype-to-size mapping is consistent.

### Step 4: Commit

```bash
git add scripts/body_size_analysis.py results/traits/
git commit -m "feat: add body size loci analysis"
```

---

## Task 3: Health/Disease Risk Variants

**Files:**
- Create: `scripts/health_variants.py`
- Read: `Embark_Download/Embark-full-results-data-31220412002563.xlsx`
- Output: `results/traits/health_summary.txt`, `results/traits/health_risk_by_breed.png`

### Step 1: Write the script

The script must:
1. Load Embark Excel, extract all health rows (category == "Health")
2. Parse each row: `name` = test name (often includes gene in parentheses), `value` = result

3. Categorize results:
   - "clear" → no risk
   - "at risk" → elevated risk (only ALT/GPT for Bub)
   - "carrier" → one copy of risk variant
   - Other values → parse accordingly

4. Define breed-relevant variant groups:

```python
GSD_RELEVANT = [
    "MDR1 Drug Sensitivity",
    "Degenerative Myelopathy",
    "Hemophilia A",
    "Pituitary Dwarfism",
    "Pancreatic Acinar Atrophy",
    "Exocrine Pancreatic Insufficiency",
]

APBT_RELEVANT = [
    "Cerebellar Ataxia",
    "Congenital Hypothyroidism",
    "L-2-Hydroxyglutaricaciduria",
    "Progressive Retinal Atrophy",
    "Neuronal Ceroid Lipofuscinosis",
]

GENERAL_IMPORTANT = [
    "Alanine Aminotransferase Activity",  # Bub's one "at risk"
    "von Willebrand Disease",
    "Dilated Cardiomyopathy",
    "Hip Dysplasia",
    "Hyperuricosuria",
    "Exercise-Induced Collapse",
]
```

5. Create summary statistics:
   - Total tests: 258 (excluding inbreeding/immune)
   - Clear: N, At risk: N, Carrier: N
   - Breed-specific risk profile

6. Special attention to ALT/GPT result ("at risk, heterozygote codominant"):
   - This is the alanine aminotransferase activity variant
   - Common in many breeds, causes elevated ALT blood levels
   - Not a disease — just affects blood test interpretation
   - Explain clinical significance

7. Generate `health_risk_by_breed.png`:
   - Left panel: Summary pie or bar chart of clear/at-risk/carrier counts
   - Right panel: Table-style visualization showing GSD-relevant and APBT-relevant conditions, each with a green (clear) / yellow (carrier) / red (at risk) indicator
   - Highlight the one at-risk result (ALT/GPT)

8. Generate `health_summary.txt`:
   ```
   # Bub — Health & Disease Risk Variant Summary
   #
   # Overall: 257/258 clear, 1/258 at risk
   # At-risk variant: Alanine Aminotransferase Activity (GPT) — heterozygote codominant
   #   Clinical note: Causes elevated ALT in blood tests; NOT a disease.
   #
   # GSD-Relevant Conditions:
   #   MDR1 Drug Sensitivity (ABCB1):          CLEAR
   #   Degenerative Myelopathy, DM (SOD1):     CLEAR
   #   ...
   #
   # APBT-Relevant Conditions:
   #   ...
   ```

### Step 2: Run the script

```bash
conda run -n canine_analysis python scripts/health_variants.py
```

### Step 3: Verify output

Confirm total counts match (258 health rows). Verify ALT/GPT is correctly flagged.

### Step 4: Commit

```bash
git add scripts/health_variants.py results/traits/
git commit -m "feat: add health/disease variant analysis"
```

---

## Task 4: Selection Scan (Genomic Divergence)

**Files:**
- Create: `scripts/selection_scan.py`
- Read: `data/processed/qc/qc_filtered.bed/.bim/.fam`
- Read: `results/rfmix/bub_rfmix_segments.tsv`
- Output: `results/popgen/selection_scan_summary.txt`, `results/popgen/fst_manhattan.png`

### Step 1: Compute breed allele frequencies with PLINK

The script must first extract breed-specific allele frequencies using PLINK. Create temporary files listing GSD and Bully sample IDs, then compute per-SNP allele frequencies:

```python
import subprocess, tempfile

# Extract GSD and Bully sample lists from FAM
fam = pd.read_csv(QC_FAM, sep=r"\s+", header=None,
                  names=["FID","IID","f","m","s","p"])
gsd_samples = fam[fam["FID"] == "GSD"][["FID","IID"]]
bully_samples = fam[fam["FID"].isin(["AMST","STAF"])][["FID","IID"]]

# Write sample lists to temp files
gsd_file = OUT_DIR / "gsd_samples.txt"
bully_file = OUT_DIR / "bully_samples.txt"
gsd_samples.to_csv(gsd_file, sep="\t", header=False, index=False)
bully_samples.to_csv(bully_file, sep="\t", header=False, index=False)

# Compute allele frequencies per breed
for name, keep_file in [("gsd", gsd_file), ("bully", bully_file)]:
    subprocess.run([
        "conda", "run", "-n", "canine_analysis",
        "plink", "--bfile", str(QC_BED).replace(".bed",""),
        "--dog", "--keep", str(keep_file),
        "--freq", "--out", str(OUT_DIR / f"{name}_freq")
    ], check=True)
```

### Step 2: Compute per-SNP divergence

```python
# Load Bub's genotypes from BED file (row 1302)
# Use PLINK --recode A to get additive coding (0/1/2)
subprocess.run([
    "conda", "run", "-n", "canine_analysis",
    "plink", "--bfile", str(QC_BED).replace(".bed",""),
    "--dog", "--keep", str(bub_keep_file),
    "--recode", "A", "--out", str(OUT_DIR / "bub_geno")
], check=True)

# Load Bub's genotype (additive 0/1/2), convert to allele freq (0/0.5/1)
bub_raw = pd.read_csv(OUT_DIR / "bub_geno.raw", sep=r"\s+")
bub_geno = bub_raw.iloc[0, 6:].values / 2.0  # allele frequency for single individual

# Load GSD and Bully allele frequencies from PLINK .frq files
gsd_freq = pd.read_csv(OUT_DIR / "gsd_freq.frq", sep=r"\s+")
bully_freq = pd.read_csv(OUT_DIR / "bully_freq.frq", sep=r"\s+")

# Per-SNP squared allele frequency difference (simplified FST proxy)
# delta_p = (bub_p - ref_p)^2
delta_gsd = (bub_geno - gsd_freq["MAF"].values) ** 2
delta_bully = (bub_geno - bully_freq["MAF"].values) ** 2
```

### Step 3: Smooth with sliding windows

```python
# Load BIM for positions
bim = pd.read_csv(QC_BIM, sep="\t", header=None,
                  names=["chr","snp","cm","bp","a1","a2"])

# 500 KB sliding windows
WINDOW = 500_000
STEP = 100_000

results = []
for chrom in range(1, N_AUTOSOMES + 1):
    mask = bim["chr"] == chrom
    chr_bp = bim.loc[mask, "bp"].values
    chr_delta_gsd = delta_gsd[mask]
    chr_delta_bully = delta_bully[mask]

    for start in range(chr_bp.min(), chr_bp.max(), STEP):
        end = start + WINDOW
        win_mask = (chr_bp >= start) & (chr_bp < end)
        if win_mask.sum() < 5:
            continue
        results.append({
            "chr": chrom,
            "start": start,
            "end": end,
            "mid": (start + end) // 2,
            "n_snps": win_mask.sum(),
            "div_gsd": chr_delta_gsd[win_mask].mean(),
            "div_bully": chr_delta_bully[win_mask].mean(),
        })

windows = pd.DataFrame(results)
```

### Step 4: Identify outliers and annotate

```python
# Outliers: > 3 SD from genome-wide mean
for col in ["div_gsd", "div_bully"]:
    mean = windows[col].mean()
    std = windows[col].std()
    windows[f"{col}_z"] = (windows[col] - mean) / std

outliers_gsd = windows[windows["div_gsd_z"] > 3]
outliers_bully = windows[windows["div_bully_z"] > 3]
```

Load RFMix ancestry segments to overlay:
```python
seg = pd.read_csv(RFMIX_SEG, sep="\t")
# For each window, determine majority ancestry from RFMix
```

### Step 5: Generate Manhattan plot

```python
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(16, 10), sharex=True)

# Compute cumulative positions for Manhattan-style x-axis
# (standard approach: offset each chromosome)

# Top panel: Divergence from GSD
# Bottom panel: Divergence from Bully
# Color windows by RFMix ancestry call
# Mark outliers with red diamonds
# Add horizontal line at 3 SD threshold
```

### Step 6: Generate summary text

List top 20 most divergent windows for each breed, with chromosomal position and any known genes in the region (use a curated list of canine genes of interest at known positions).

### Step 7: Run the script

```bash
conda run -n canine_analysis python scripts/selection_scan.py
```

Expected: PLINK freq computations for GSD (~50 samples) and Bully (~30 samples), then Python windowed analysis. Should take <2 minutes.

### Step 8: Verify output

Check Manhattan plot renders, outlier counts are reasonable (expect 1-3% of windows).

### Step 9: Commit

```bash
git add scripts/selection_scan.py results/popgen/
git commit -m "feat: add genome-wide divergence scan vs GSD and Bully"
```

---

## Task 5: Wolf Haplotype Sharing

**Files:**
- Create: `scripts/wolf_haplotype_sharing.py`
- Read: `data/processed/qc/qc_filtered.bed/.bim/.fam`
- Output: `results/popgen/wolf_sharing_summary.txt`, `results/popgen/wolf_ibs_by_breed.png`

### Step 1: Compute IBS distance matrix with PLINK

```python
# Need IBS between all samples and the 7 wolves
# Use existing QC-filtered data
# PLINK --distance 1-ibs flat-missing --dog

subprocess.run([
    "conda", "run", "-n", "canine_analysis",
    "plink", "--bfile", str(QC_BED).replace(".bed",""),
    "--dog",
    "--distance", "1-ibs", "flat-missing",
    "--out", str(OUT_DIR / "ibs_matrix")
], check=True)
```

Note: This produces a full 1356x1356 IBS matrix. If this already exists from the IBS breed ranking analysis, reuse it:
```python
IBS_FILE = PROJECT / "results/summary" / "ibs_matrix.mibs"  # check if exists
```

### Step 2: Extract wolf-specific IBS values

```python
fam = pd.read_csv(QC_FAM, sep=r"\s+", header=None,
                  names=["FID","IID","f","m","s","p"])

# Identify wolf indices
wolf_mask = fam["FID"].str.startswith("WOLF")
wolf_indices = fam[wolf_mask].index.tolist()  # should be 7

# Identify breed groups
fam["breed"] = fam["FID"].apply(
    lambda x: "BUB" if BUB_PATTERN in x
    else ("WOLF" if x.startswith("WOLF") else x)
)

# Load IBS matrix (or just the relevant rows/columns)
# For each non-wolf sample, compute mean IBS to all 7 wolves
ibs = np.loadtxt(OUT_DIR / "ibs_matrix.mibs")
wolf_ibs = ibs[:, wolf_indices].mean(axis=1)  # mean IBS to wolves for each sample

fam["wolf_ibs"] = wolf_ibs
```

### Step 3: Compute per-breed wolf proximity

```python
# Group by breed, compute mean and std of wolf-IBS
breed_wolf = fam[~wolf_mask].groupby("breed")["wolf_ibs"].agg(["mean","std","count"])
breed_wolf = breed_wolf.sort_values("mean", ascending=False)

# Get Bub's value
bub_wolf_ibs = fam.loc[BUB_IDX, "wolf_ibs"]

# Compute Bub's percentile within GSD distribution
gsd_wolf = fam[fam["breed"] == "GSD"]["wolf_ibs"]
bub_gsd_pctl = (gsd_wolf < bub_wolf_ibs).mean() * 100
```

### Step 4: Generate visualization

```python
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 7))

# Left panel: Top 20 breeds by mean wolf-IBS (horizontal bar chart)
# Highlight GSD, Bully breeds, and Bub with distinct colors
# Include Bub as a special entry (single point, not a bar)
# Mark wolf-proximal breeds from literature (Basenji, Chow, Akita, Shiba)

# Right panel: Distribution of wolf-IBS within GSD breed
# Histogram of GSD samples' wolf-IBS values
# Vertical line for Bub's value with annotation
# Show percentile
```

### Step 5: Generate summary text

```
# Bub — Wolf Haplotype Sharing Analysis
#
# Mean IBS to 7 wolves:
#   Bub:          X.XXXX
#   GSD mean:     X.XXXX (± X.XXXX, n=N)
#   Bully mean:   X.XXXX (± X.XXXX, n=N)
#   CHOW mean:    X.XXXX (± X.XXXX, n=N)
#
# Bub's wolf-IBS percentile within GSD: XX.X%
# Interpretation: Bub is [more/less] wolf-proximal than the average GSD
#
# Top 10 most wolf-proximal breeds:
#   1. BREED     X.XXXX
#   ...
#
# Wolf samples: WOLF-China, WOLF-Croatia, WOLF-India, WOLF-Israel,
#               WOLF-Italy, WOLF-Portugal, WOLF-Yellowstone
```

### Step 6: Run the script

```bash
conda run -n canine_analysis python scripts/wolf_haplotype_sharing.py
```

Expected: PLINK IBS computation (~2-3 min for 1356 samples), then fast Python analysis.

### Step 7: Verify output

Check that 7 wolves found, Bub correctly identified, GSD percentile is reasonable.

### Step 8: Commit

```bash
git add scripts/wolf_haplotype_sharing.py results/popgen/
git commit -m "feat: add wolf haplotype sharing analysis"
```

---

## Task 6: Update CLAUDE.md and Memory

### Step 1: Update CLAUDE.md Analysis Status table

Add rows for the new analyses:
```
| Coat Color Genetics | Complete | `results/traits/coat_color_pathway.png` |
| Body Size Loci | Complete | `results/traits/body_size_alleles.png` |
| Health Variants | Complete | `results/traits/health_summary.txt` |
| Selection Scan | Complete | `results/popgen/fst_manhattan.png` |
| Wolf Haplotype Sharing | Complete | `results/popgen/wolf_ibs_by_breed.png` |
```

### Step 2: Update Project Structure

Add `results/traits/` and `results/popgen/` to the structure tree.

### Step 3: Update Memory

Add key results to MEMORY.md analysis-results section.

### Step 4: Commit

```bash
git add CLAUDE.md
git commit -m "docs: update analysis status with trait and popgen results"
```
