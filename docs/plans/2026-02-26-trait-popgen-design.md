# Trait Genetics & Population Genetics Analyses — Design Document

**Date:** 2026-02-26
**Subject:** Gracchus Babeuf ("Bub") — Coat Color, Body Size, Health Variants, Selection Scan, Wolf Haplotype Sharing

## Bub's Phenotype (Ground Truth)

- ~70 lbs, ~2–2.5 ft at shoulder
- Light brown coat, lighter ventral, black face mask
- Short coat
- Healthy, no known drug sensitivities or health issues

## Data Sources

| Source | Contents |
|--------|----------|
| `Embark_Download/31220412002563.tped` | 229,988 SNPs, raw genotypes (chr+bp positions) |
| `Embark_Download/Embark-full-results-data-*.xlsx` | 272 health tests, 31 trait genotypes, breed calls |
| `data/processed/qc/qc_filtered.bed/.bim/.fam` | 143,122 SNPs, 1,356 samples (Bub + 1,355 reference) |
| `results/rfmix/output/*.msp.tsv` | Per-chromosome ancestry calls (GSD/Bully/CHOW/GOLD) |
| Wolf samples in FAM | 7 wolves: China, Croatia, India, Israel, Italy, Portugal, Yellowstone |

---

## Analysis 1: Coat Color Genetics

### Goal
Determine which coat color alleles Bub carries and whether they explain his phenotype (brown/fawn, black mask, short coat).

### Loci

| Locus | Gene | Chromosome | Effect |
|-------|------|------------|--------|
| E | MC1R | chr5 | Em=mask, E=normal, e=recessive red |
| A | ASIP | chr24 | ay=fawn/sable, aw=wild, at=tan point, a=recessive black |
| K | CBD103 | chr16 | KB=dominant black, kbr=brindle, ky=allows A locus |
| B | TYRP1 | chr11 | Brown dilution |
| D | MLPH | chr25 | Blue dilution |
| S | MITF | chr20 | White spotting |
| M | PMEL17 | chr10 | Merle pattern |

### Approach
1. Parse Embark Excel trait genotypes (EmEm, ShSh, etc.)
2. Look up known variant positions in raw TPED for independent verification
3. Interpret genotype → phenotype pathway
4. Compare prediction with actual appearance

### Expected Result
Em/Em (mask), ky/ky (allows ASIP), ay/ay or ay/at (fawn/sable), no dilution, no merle.

### Output
- `results/traits/coat_color_summary.txt` — genotype table with interpretations
- `results/traits/coat_color_pathway.png` — color determination pathway diagram

---

## Analysis 2: Body Size Loci

### Goal
Check which size alleles Bub carries at the 5 major canine body size genes and compare predicted vs actual weight.

### Loci

| Gene | Chromosome | Effect |
|------|------------|--------|
| IGF1 | chr15 | Largest single effect on body size |
| LCORL/NCAPG | chr3 | Height/leg length |
| STC2 | chr4 | Size modifier |
| GHR | chr4 | Growth hormone receptor |
| HMGA2 | chr10 | Toy/small size |

### Approach
1. Parse Embark Excel "Body Size 1-5" entries + predicted weight (65.65 lbs)
2. Look up known variant positions in TPED
3. Score each locus: large/intermediate/small alleles
4. Compute additive size prediction, compare with actual ~70 lbs

### Output
- `results/traits/body_size_summary.txt` — per-locus genotype table
- `results/traits/body_size_alleles.png` — allelic effects visualization

---

## Analysis 3: Health/Disease Risk Variants

### Goal
Independently verify clinically important health variants, focusing on breed-relevant risks for GSD and APBT.

### Key Variants

| Variant | Gene | Relevance |
|---------|------|-----------|
| MDR1 | ABCB1 (chr14) | Drug sensitivity, 10-15% in GSD |
| DM | SOD1 (chr31) | Degenerative myelopathy, common in GSD |
| DCM loci | Various | Dilated cardiomyopathy |
| vWD | VWF | Von Willebrand disease |
| Hip dysplasia | Polygenic | GWAS hits |

### Approach
1. Parse all 272 Embark health entries, categorize by risk level
2. Independently verify top clinically important variants in raw TPED
3. Flag breed-specific elevated risks (GSD ancestry → MDR1, SOD1; APBT → various)
4. Summarize carrier status and clinical implications

### Output
- `results/traits/health_summary.txt` — risk table with breed context
- `results/traits/health_risk_by_breed.png` — visualization of breed-associated risks

---

## Analysis 4: Selection Scan (FST Outliers)

### Goal
Identify genomic regions where Bub diverges most from the GSD and Bully reference populations, potentially revealing functional selection in mixed-breed populations.

### Approach: Windowed Per-SNP Divergence
1. For each SNP in qc_filtered, compute allele frequency divergence between Bub's genotype (coded as 0/0.5/1) and the GSD reference allele frequency
2. Similarly compute vs Bully reference
3. Smooth with 500 KB sliding windows
4. Identify outlier windows (>3 SD from mean)
5. Overlay RFMix ancestry track to see if divergent regions coincide with ancestry boundaries
6. Annotate outlier regions with known canine genes

### Output
- `results/popgen/selection_scan_summary.txt` — outlier regions with gene annotations
- `results/popgen/fst_manhattan.png` — Manhattan-style divergence plot with ancestry overlay

---

## Analysis 5: Wolf Haplotype Sharing

### Goal
Quantify Bub's genomic similarity to wolves compared to the GSD average, given GSD's known wolf-proximity.

### Approach: IBS-Based Comparison
1. Compute pairwise IBS between Bub and each of 7 wolves (PLINK --distance)
2. Compute pairwise IBS between each GSD sample and each wolf
3. Compute mean wolf-IBS for other breeds (Chow, Basenji, etc.) as context
4. Compare Bub's wolf-proximity vs GSD distribution
5. Optionally: windowed IBS along genome to identify wolf-proximal segments

### Wolf Samples
WOLF-China, WOLF-Croatia, WOLF-India, WOLF-Israel, WOLF-Italy, WOLF-Portugal, WOLF-Yellowstone

### Output
- `results/popgen/wolf_sharing_summary.txt` — IBS statistics and comparisons
- `results/popgen/wolf_ibs_by_breed.png` — bar chart of wolf-IBS by breed, highlighting Bub and GSD

---

## Implementation Structure

| Script | Output Directory |
|--------|-----------------|
| `scripts/coat_color_analysis.py` | `results/traits/` |
| `scripts/body_size_analysis.py` | `results/traits/` |
| `scripts/health_variants.py` | `results/traits/` |
| `scripts/selection_scan.py` | `results/popgen/` |
| `scripts/wolf_haplotype_sharing.py` | `results/popgen/` |

All scripts use `conda run -n canine_analysis` for execution.
PLINK commands use `--dog` flag for canine autosomes.
