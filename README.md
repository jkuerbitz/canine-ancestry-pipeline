# Canine Breed Ancestry Pipeline

Independent verification of direct-to-consumer (DTC) canine breed calls using classical population genetics tools. Built to reanalyze Embark Veterinary genotype data against the NHGRI Parker et al. (2017) reference panel of 1,355 dogs across 177 breeds.

## What This Does

Takes raw Embark genotype exports and runs a full ancestry analysis pipeline:

- **PCA & UMAP** — Dimensionality reduction to visualize breed clustering and confirm mix positioning
- **ADMIXTURE** — Unsupervised (K=2-30) and supervised (K=4-6) model-based ancestry estimation
- **IBS Breed Ranking** — Identity-by-state similarity to rank all 177 reference breeds
- **Local Ancestry (RFMix2)** — Haplotype-based chromosome painting showing which segments came from which breed
- **Pedigree Inference** — Reconstruct parental breed contributions and infer a parsimonious pedigree
- **Consanguinity (ROH)** — Runs of homozygosity to assess inbreeding
- **Trait Genetics** — Coat color, body size, and health variant analysis from genotype data
- **Population Genetics** — FST-based selection scans and wolf haplotype sharing

## Requirements

### Software

Create the conda environment from the included file:

```bash
conda env create -f environment.yml
conda activate canine_analysis
```

This installs:
- PLINK 1.9
- ADMIXTURE 1.3.0
- Python 3.12 with numpy, pandas, matplotlib, scipy, scikit-learn, seaborn

Additional tools installed separately:
- [RFMix2](https://github.com/slowkoni/rfmix) (v2.03)
- [Beagle 5.5](https://faculty.washington.edu/browning/beagle/beagle.html) (for phasing)

### Data

See [`data/README.md`](data/README.md) for instructions on obtaining:
1. **Parker et al. (2017) reference panel** — 1,355 purebred dogs, 177 breeds, ~150k SNPs
2. **Your Embark genotype export** — Request your raw data from Embark in PLINK transposed format (.tped/.tfam)

## Usage

The pipeline runs as a series of Python scripts. Each script reads from `data/` and writes results to `results/`. All commands should be run with `conda run -n canine_analysis`.

### Data Preparation

Before running analysis scripts, you need to:
1. Convert Embark transposed PLINK files to binary format
2. Harmonize SNP IDs between Embark and Parker 2017 (match by chr+bp position, not SNP name)
3. Merge datasets
4. Run QC filters (missingness, but **not** HWE — see Known Pitfalls)
5. LD-prune for PCA/ADMIXTURE

### Analysis Scripts

| Script | Description |
|--------|-------------|
| `plot_pca.py` | PCA visualization (PC1 vs PC2, PC2 vs PC3) |
| `plot_pca_zoomed.py` | Zoomed PCA neighborhood around query sample |
| `plot_umap.py` | UMAP projection with breed clusters |
| `pca_diagnostics.py` | PCA statistics and Mahalanobis distances |
| `nearest_neighbors_analysis.py` | K-nearest breed neighbors in PCA space |
| `ibs_breed_ranking.py` | IBS-based breed ranking across all 177 breeds |
| `plot_admixture.py` | ADMIXTURE results visualization (all K values) |
| `plot_admixture_annotated.py` | Annotated ADMIXTURE plot with breed labels |
| `supervised_admixture.py` | Supervised ADMIXTURE with known reference populations |
| `map_populations_to_breeds.py` | Map ADMIXTURE population columns to breed identities |
| `run_rfmix.py` | RFMix2 local ancestry inference pipeline |
| `plot_rfmix_results.py` | RFMix2 karyogram and summary plots |
| `chromosome_painting.py` | Sliding-window local ancestry chromosome painting |
| `plot_chromosome_summary.py` | Per-chromosome ancestry summary |
| `parsimonious_pedigree.py` | Infer pedigree with minimum purebred ancestors |
| `plot_pedigree.py` | Pedigree visualization |
| `generate_report.py` | Comprehensive text report combining all methods |
| `generate_pdf_report.py` | Consumer-friendly PDF breed report |
| `coat_color_analysis.py` | Coat color loci (MC1R, ASIP, CBD103, etc.) |
| `body_size_analysis.py` | Body size loci (IGF1, LCORL, STC2, GHR, HMGA2) |
| `health_variants.py` | Health risk variants and disease screening |
| `selection_scan.py` | FST divergence scan between breed ancestries |
| `wolf_haplotype_sharing.py` | IBS sharing with wolf samples |

## Known Pitfalls

- **PLINK `--dog` flag**: Canines have 38 autosomes, not 22. Every PLINK command must include `--dog`.
- **HWE filtering**: Never apply Hardy-Weinberg equilibrium filters to multi-breed pooled datasets. The Wahlund effect (population structure) causes systematic HWE deviations that will discard ~98% of informative SNPs.
- **SNP ID matching**: Embark and Parker 2017 use different SNP ID conventions. Always match by chromosome + base pair position, not by SNP name.
- **ADMIXTURE column ordering**: ADMIXTURE's Q-matrix columns are **not** alphabetically ordered. Column-to-breed mapping must be inferred from reference sample loadings.
- **ADMIXTURE `--supervised`**: The `--supervised` flag is required for supervised mode. Without it, the `.pop` file is silently ignored and ADMIXTURE runs unsupervised.
- **ADMIXTURE CWD**: ADMIXTURE writes output files to the current working directory using the input file's basename. You must `cd` to the intended output directory before running.
- **CV error**: Cross-validation error decreases monotonically from K=2 to K=30 because the true number of populations (177 breeds) far exceeds K=30. There is no single optimal K.
- **APBT in Parker 2017**: The panel has no American Pit Bull Terrier breed code. American Staffordshire Terrier (AMST) and Staffordshire Bull Terrier (STAF) serve as proxies — they are genetically very close.

## Adapting for Your Own Dog

The scripts currently have a hardcoded sample identifier. To use with your own Embark data:

1. Replace the sample FID/IID constant in each script with your dog's identifier (found in your `.tfam` file)
2. Update the row index constant (line number in the `.fam` file, 0-indexed)
3. Adjust the target breed list if your dog's expected breeds differ

A future version may parameterize these via a config file.

## Reference Panel

Parker HG, Dreger DL, Rimbault M, et al. "Genomic Analyses Reveal the Influence of Geographic Origin, Migration, and Hybridization on Modern Dog Breed Development." *Cell Reports*. 2017;19(4):697-708. doi:[10.1016/j.celrep.2017.03.079](https://doi.org/10.1016/j.celrep.2017.03.079)

## Software Citations

- **PLINK 1.9**: Purcell S, et al. "PLINK: a tool set for whole-genome association and population-based linkage analyses." *Am J Hum Genet*. 2007;81(3):559-575.
- **ADMIXTURE 1.3.0**: Alexander DH, Novembre J, Lange K. "Fast model-based estimation of ancestry in unrelated individuals." *Genome Research*. 2009;19(9):1655-1664.
- **RFMix2**: Maples BK, et al. "RFMix: A Discriminative Modeling Approach for Rapid and Robust Local-Ancestry Inference." *Am J Hum Genet*. 2013;93(2):278-288.
- **Beagle 5.5**: Browning BL, Browning SR. "A unified approach to genotype imputation and haplotype-phase inference for large data sets of trios and unrelated individuals." *Am J Hum Genet*. 2009;84(2):210-223.

## License

MIT License. See [LICENSE](LICENSE).
