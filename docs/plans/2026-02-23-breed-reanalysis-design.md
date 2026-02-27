# Canine Breed Reanalysis Design

**Subject:** Gracchus Babeuf (Embark ID 31220412002563)
**Date:** 2026-02-23
**Goal:** Independently verify Embark's breed calls and resolve the "Supermutt" component

## Background

Embark reported: 53.3% German Shepherd Dog, 40.7% American Pit Bull Terrier, 6% Supermutt, with trace Chow Chow and Golden Retriever. We will reanalyze the raw genotype data (229,988 SNPs in TPED/TFAM format) against the NHGRI Parker 2017 reference panel using standard population genetics methods.

## Approach

Classical population genetics pipeline: PLINK for data management/QC, ADMIXTURE for ancestry estimation, Python for visualization and nearest-neighbor analysis. This is the gold-standard method for breed assignment and is directly comparable to Embark's internal approach.

## Reference Dataset

**NHGRI Parker 2017** (Parker HG et al., Cell Reports 2017)
- 1,356 dogs across 161 breeds + 9 wild canids
- ~150,000 SNPs (Illumina CanineHD array)
- PLINK binary format — directly compatible
- Expected ~80,000-120,000 SNP overlap with Embark array
- Fallback: Plassais 2019 WGS for imputation if Supermutt remains unresolved

## Project Structure

```
Bub_DNA/
├── Embark_Download/                    # Raw Embark data (read-only)
├── data/
│   ├── reference/                      # Downloaded reference datasets
│   │   ├── SOURCES.txt
│   │   └── parker2017/
│   └── processed/
│       ├── embark_binary/              # Embark converted to binary PLINK
│       ├── merged/                     # Merged Embark + reference
│       └── qc/                         # QC-filtered, LD-pruned
├── results/
│   ├── pca/
│   ├── admixture/
│   └── summary/
├── scripts/
└── environment.yml
```

## Pipeline

### Phase 1: Environment Setup
- Create conda env `canine_analysis` with plink, admixture, python, numpy, pandas, matplotlib, scipy, scikit-learn
- Verify all tools are functional

### Phase 2: Data Acquisition & Validation
- Download Parker 2017 PLINK files from NHGRI data release page
- Log download URL and date in SOURCES.txt
- Convert Embark TPED/TFAM to binary PLINK
- **Validation:** Reference has ~1,356 samples, ~150k SNPs; Embark has 1 sample, ~230k SNPs

### Phase 3: Merge & QC
- Identify overlapping SNPs between datasets
- Resolve strand flips (exclude ambiguous A/T, C/G SNPs)
- Merge into single dataset with `plink --dog --bmerge`
- QC: remove SNPs with >5% missingness, MAF <1%, HWE p<1e-6
- LD prune (window=50, step=5, r^2=0.2) for PCA/ADMIXTURE input
- **Validation:** ~80-120k SNPs pre-QC, ~50-80k post-pruning, 1,357+ samples

### Phase 4: PCA
- Run PCA on merged QC'd dataset
- Plot PC1 vs PC2, PC2 vs PC3 with breed color-coding and Bub highlighted
- Compute distances from Bub to each breed centroid; report top 10 nearest breeds
- **Validation:** Bub should cluster near GSD and APBT reference samples

### Phase 5: ADMIXTURE
- Run K=2 through K=10
- Record cross-validation error at each K to identify optimal K
- Extract Bub's ancestry proportions at each K
- Generate bar plots of ancestry proportions
- **Validation:** CV error curve should show a clear minimum; major components stable across nearby K values

### Phase 6: Synthesis
- Compare ADMIXTURE ancestry proportions with Embark's calls
- Summarize PCA nearest-neighbor results
- Investigate minor ADMIXTURE components at higher K to resolve Supermutt
- Generate final report with all visualizations

## Tools & Versions
- PLINK 1.9 (with `--dog` flag for 38 autosomal chromosomes)
- ADMIXTURE 1.3.0
- Python 3.12 with numpy, pandas, matplotlib, scipy, scikit-learn

## Success Criteria
1. Independent breed proportions within ~10% of Embark's calls for the major components
2. Supermutt component resolved into identifiable breed(s) or confirmed as genuinely ambiguous ancient admixture
3. All intermediate data preserved and reproducible
