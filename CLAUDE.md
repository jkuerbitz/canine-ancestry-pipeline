# Bub DNA — Canine Breed Ancestry Analysis

## Project Summary
Independent verification of Embark breed calls for Gracchus Babeuf ("Bub"), a mixed-breed dog. Uses classical population genetics tools (PLINK, ADMIXTURE, RFMix2) against the NHGRI Parker 2017 reference panel (1,355 dogs, 177 breeds, 150k SNPs).

**Embark's calls:** 53.3% GSD, 40.7% APBT, 6% Supermutt (Chow + Golden traces)

## Environment

- **Conda env:** `canine_analysis` — always run commands with `conda run -n canine_analysis <cmd>`
- **Tools:** plink 1.9, admixture 1.3.0, rfmix 2.03, beagle 5.5, python 3.12
- **Python libs:** numpy, pandas, matplotlib, scipy, scikit-learn, seaborn

## Critical Technical Rules

- **PLINK:** Always use `--dog` flag (canine = 38 autosomes, not 22)
- **ADMIXTURE:** Must `cd` to output directory before running (writes to CWD using input basename)
- **ADMIXTURE columns:** Column ordering is NOT alphabetical. Always verify via reference sample loadings before interpreting Q files
- **ADMIXTURE supervised:** REQUIRES `--supervised` flag. Without it, .pop file is silently ignored and runs unsupervised
- **HWE filter:** Never use on multi-breed pooled datasets (Wahlund effect destroys 98% of SNPs)
- **SNP matching:** Embark and Parker 2017 use different SNP ID conventions — match by chr+bp position, not SNP name
- **conda run:** `--no-banner` flag is not supported on this system's conda version

## Key Data Files

| File | Description |
|------|-------------|
| `data/processed/qc/qc_filtered.bed/.bim/.fam` | QC-filtered genotypes (143,122 SNPs, 1,356 samples) |
| `data/processed/qc/pruned.bed/.bim/.fam` | LD-pruned for PCA/ADMIXTURE (65,842 SNPs) |
| `data/reference/parker2017/All_Pure_150k.*` | Reference panel (read-only) |
| `Embark_Download/` | Raw Embark data (read-only) |

## Key Constants

- **Bub's row index:** 1302 (0-indexed in .fam and .Q files)
- **Bub's FID/IID:** `WG0394888-DNA_G05_31220412002563`
- **Canine recombination rate:** 1.3 cM/Mb (uniform, no breed-specific map available)

## Breed Code Reference

GSD=German Shepherd, AMST=Am Staffordshire Terrier, STAF=Staffordshire Bull Terrier, CHOW=Chow Chow, GOLD=Golden Retriever, BOX=Boxer, BULT=Bull Terrier, COLL=Collie, BLDH=Bloodhound, CKCS=Cav King Charles, GREE=Greyhound, BSJI=Basenji, WOLF-*=Wolves

**APBT note:** Parker 2017 has no APBT breed code. AMST + STAF are combined as "Bully" — genetically very close to APBT.

## Project Structure

```
Bub_DNA/
├── Embark_Download/              # Raw Embark data (read-only)
├── data/
│   ├── reference/parker2017/     # NHGRI reference panel (read-only)
│   └── processed/                # embark_binary/, merged/, qc/
├── results/
│   ├── pca/                      # PCA, UMAP, neighbor analysis (12 files)
│   ├── admixture/                # Unsupervised K=2-30 (48 files)
│   │   └── supervised/           # Supervised K=4,5,6 + comparison plots
│   ├── rfmix/                    # RFMix2: genetic_maps/, chr/, phased/, output/
│   ├── local_ancestry/           # Chromosome painting, per-chr ancestry
│   ├── traits/                   # Coat color, body size, health variants
│   ├── popgen/                   # Selection scan, wolf haplotype sharing
│   └── summary/                  # Final report, IBS ranking, breed mapping
├── scripts/                      # 22 Python scripts (~7,500 lines)
└── docs/plans/                   # Design and implementation plans
```

## Analysis Status

| Analysis | Status | Key Output |
|----------|--------|------------|
| PCA / UMAP | Complete | `results/pca/pca_pc1_pc2.png`, `umap_projection.png` |
| Unsupervised ADMIXTURE K=2-30 | Complete | `results/admixture/bub_ancestry_annotated.png` |
| Supervised ADMIXTURE K=4,5,6 | Complete | `results/admixture/supervised/supervised_comparison.png` |
| IBS Breed Ranking | Complete | `results/summary/ibs_breed_ranking.png` |
| Local Ancestry (chr painting) | Complete | `results/local_ancestry/chromosome_painting.png` |
| RFMix2 (haplotype LAI) | Complete | `results/rfmix/rfmix_karyogram.png`, `rfmix_summary.txt` |
| Pedigree Inference | Complete | `results/rfmix/inferred_pedigree.png`, `parent_comparison.png` |
| Consanguinity (ROH) | Complete | FROH=0.047, parents unrelated |
| Parsimonious Pedigree | Complete | `results/rfmix/parsimonious_pedigree.png` (11 purebred ancestors, 3.7pp error) |
| Final Report | Complete | `results/summary/final_report.txt` (all methods + pedigree + ROH + parsimonious) |
| Coat Color Genetics | Complete | `results/traits/coat_color_pathway.png`, `coat_color_summary.txt` |
| Body Size Loci | Complete | `results/traits/body_size_alleles.png`, `body_size_summary.txt` |
| Health Variants | Complete | `results/traits/health_risk_by_breed.png`, `health_summary.txt` |
| Selection Scan (FST) | Complete | `results/popgen/fst_manhattan.png`, `selection_scan_summary.txt` |
| Wolf Haplotype Sharing | Complete | `results/popgen/wolf_ibs_by_breed.png`, `wolf_sharing_summary.txt` |

## Known Pitfalls

- **RFMix2 query/reference split:** RFMix2 requires separate VCFs for query (-f) and reference (-r). Cannot use the same file for both.
- **VCF sample names:** PLINK `--recode vcf` creates sample names as `FID_IID` (e.g., `ACKR_ACKR_09007`), not just IID. Must account for this in bcftools subsetting and sample maps.
- **Loter:** Failed to install (C++ ABI incompatibility). Sliding-window approach used instead for local ancestry.
- **CV error:** Decreases monotonically K=2-30 because true K >> 30 (177 breeds). No single optimum K exists.
- **Unsupervised K=30:** Only 47% of Bub's ancestry maps to the 4 target breeds; 53% leaks to related clusters. This is expected for unsupervised analysis with a diverse panel.
- **Supervised ADMIXTURE GOLD overestimate:** With only 4-5 reference pops, the GOLD column absorbs all non-GSD/Bully/Chow ancestry (CKCS loads 99.9% on GOLD, ACKR 93.5%, etc.). RFMix2's haplotype matching is more specific.
