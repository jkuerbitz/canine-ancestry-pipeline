# Bub DNA — Consumer-Friendly PDF Report Design

**Date:** 2026-03-01
**Goal:** Generate a professional PDF report summarizing Bub's canine breed ancestry analysis, styled like a commercial DNA lab report (Embark/Wisdom Panel).

## Approach

Use `reportlab` for PDF generation — proper text flow, page layout, font control, and image embedding. Install via pip into `canine_analysis` conda env.

## Report Structure (~13 pages)

| Page | Section | Content |
|------|---------|---------|
| 1 | Cover | Title, dog name, date, lab-style branding |
| 2 | Breed Composition | Pie chart + headline summary |
| 3 | How It Works | Plain-language methods overview |
| 4 | Chromosome Painting | RFMix karyogram (all 38 chromosomes) |
| 5 | Multi-Method Comparison | All-methods stacked bar + concordance note |
| 6 | PCA & Genetic Neighbors | Zoomed PCA scatter + IBS breed ranking |
| 7 | ADMIXTURE Analysis | Annotated ADMIXTURE bar at key K values |
| 8 | Family Tree | Parsimonious pedigree + parent comparison |
| 9 | Ancestry Depth | Segment length distributions |
| 10 | Coat Color & Appearance | Coat color pathway + trait table |
| 11 | Body Size & Health | Body size alleles + health clearance table |
| 12 | Wolf Heritage | Wolf IBS comparison + context |
| 13 | Summary & Concordance | All-methods table vs Embark, key takeaways |

## Charts to Embed (from existing results/)

- `results/local_ancestry/breed_proportions_pie.png` — Breed composition pie
- `results/rfmix/rfmix_karyogram.png` — Chromosome painting
- `results/rfmix/all_methods_stacked.png` — Multi-method comparison
- `results/pca/pca_zoomed_neighborhood.png` — PCA zoomed view
- `results/summary/ibs_breed_ranking.png` — IBS ranking
- `results/admixture/bub_ancestry_annotated.png` — ADMIXTURE bar
- `results/rfmix/parsimonious_pedigree.png` — Pedigree tree
- `results/rfmix/parent_comparison.png` — Parent A vs B
- `results/rfmix/segment_length_distributions.png` — Segment lengths
- `results/traits/coat_color_pathway.png` — Coat color genetics
- `results/traits/body_size_alleles.png` — Body size loci
- `results/traits/health_risk_by_breed.png` — Health variants
- `results/popgen/wolf_ibs_by_breed.png` — Wolf sharing

## Text Content Sources

All commentary derived from existing summary .txt files:
- `results/summary/final_report.txt`
- `results/rfmix/rfmix_summary.txt`
- `results/traits/coat_color_summary.txt`
- `results/traits/body_size_summary.txt`
- `results/traits/health_summary.txt`
- `results/popgen/wolf_sharing_summary.txt`

## Style

- Dark navy (#1a2332) header bars with white text
- Body text: Helvetica 10pt, headers: Helvetica-Bold 16pt
- Consistent breed color palette: GSD=steelblue, Bully=coral, GOLD=goldenrod, CHOW=mediumpurple
- Charts ~60-70% of page area, text above/below
- Page numbers in footer

## Dependencies

- `reportlab` (pip install into canine_analysis)
- `Pillow` (already installed)

## Output

- Single Python script: `scripts/generate_pdf_report.py`
- Output file: `results/summary/bub_breed_ancestry_report.pdf`
