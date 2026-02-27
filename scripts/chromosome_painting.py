#!/usr/bin/env python3
"""
Chromosome Painting / Local Ancestry Inference for Bub (mixed-breed dog)
=========================================================================

Uses a sliding-window approach to assign local ancestry along each of the
38 canine autosomes. For every window of SNPs, Bub's genotype vector is
compared to the mean genotype profile of each reference population using
cosine similarity + Euclidean distance. The best-matching population is
assigned as the local ancestry for that window.

Reference populations (from the NHGRI Parker 2017 panel):
    GSD   = German Shepherd Dog
    Bully = American Staffordshire Terrier (AMST) + Staffordshire Bull Terrier (STAF)
    CHOW  = Chow Chow
    GOLD  = Golden Retriever

Author: Claude / Jeff
Date:   2026-02-24
"""

import os
import sys
import subprocess
import tempfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from scipy.spatial.distance import cosine, euclidean

# ===========================================================================
# Configuration
# ===========================================================================
PROJECT   = "/home/jeff/gdrive/Bub_DNA"
MERGED    = os.path.join(PROJECT, "data/processed/merged/merged")
OUT_DIR   = os.path.join(PROJECT, "results/local_ancestry")
PLINK_TMP = os.path.join(OUT_DIR, "plink_tmp")
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(PLINK_TMP, exist_ok=True)

BUB_IID   = "WG0394888-DNA_G05_31220412002563"
N_AUTOSOMES = 38

# Reference population definitions (FID codes in .fam)
POP_DEFS = {
    "GSD":   ["GSD"],
    "Bully": ["AMST", "STAF"],
    "CHOW":  ["CHOW"],
    "GOLD":  ["GOLD"],
}

# Colours for painting
POP_COLORS = {
    "GSD":   "#2171b5",   # blue
    "Bully": "#cb181d",   # red
    "CHOW":  "#7b2d8e",   # purple
    "GOLD":  "#238b45",   # green
    "Other": "#969696",   # grey
}

# Sliding window parameters
WIN_SIZE = 100   # SNPs per window
WIN_STEP = 25    # step between windows

# ===========================================================================
# Step 1: Build a sample-keep list for reference + Bub
# ===========================================================================
print("=" * 70)
print("CHROMOSOME PAINTING — LOCAL ANCESTRY INFERENCE")
print("=" * 70)

# Read .fam to identify samples
fam = pd.read_csv(MERGED + ".fam", sep=r"\s+", header=None,
                   names=["FID", "IID", "father", "mother", "sex", "pheno"])
print(f"\nTotal samples in dataset: {len(fam)}")

# Build keep list: all reference pops + Bub
keep_rows = []
pop_sample_map = {}  # IID -> pop label
for pop_label, fid_codes in POP_DEFS.items():
    mask = fam["FID"].isin(fid_codes)
    subset = fam.loc[mask, ["FID", "IID"]]
    print(f"  {pop_label:6s}: {len(subset)} samples  (FIDs: {fid_codes})")
    for _, row in subset.iterrows():
        keep_rows.append((row["FID"], row["IID"]))
        pop_sample_map[row["IID"]] = pop_label

# Bub
bub_row = fam[fam["IID"] == BUB_IID]
if len(bub_row) == 0:
    sys.exit(f"ERROR: Bub not found with IID={BUB_IID}")
bub_fid = bub_row.iloc[0]["FID"]
keep_rows.append((bub_fid, BUB_IID))
pop_sample_map[BUB_IID] = "BUB"
print(f"  Bub   : FID={bub_fid}  IID={BUB_IID}")
print(f"  Total samples to extract: {len(keep_rows)}")

# Write keep file
keep_file = os.path.join(PLINK_TMP, "keep_samples.txt")
with open(keep_file, "w") as f:
    for fid, iid in keep_rows:
        f.write(f"{fid}\t{iid}\n")

# ===========================================================================
# Step 2: Export per-chromosome .raw files (additive 0/1/2 coding)
# ===========================================================================
print("\n--- Exporting per-chromosome genotypes via PLINK ---")

# Read .bim to know which chromosomes are present
bim = pd.read_csv(MERGED + ".bim", sep="\t", header=None,
                   names=["chr", "snp", "cm", "bp", "a1", "a2"])
chroms_present = sorted(bim["chr"].unique())
autosomes = [c for c in chroms_present if 1 <= c <= N_AUTOSOMES]
print(f"Autosomes found in .bim: {autosomes}")

# Export all autosomes in one plink call using --recode A, then split later
# Actually, per-chromosome is cleaner for the sliding window
raw_files = {}
for chrom in autosomes:
    raw_prefix = os.path.join(PLINK_TMP, f"chr{chrom}")
    raw_file = raw_prefix + ".raw"
    if os.path.exists(raw_file):
        print(f"  chr{chrom:2d}: .raw already exists, skipping")
        raw_files[chrom] = raw_file
        continue
    cmd = [
        "plink", "--dog",
        "--bfile", MERGED,
        "--chr", str(chrom),
        "--keep", keep_file,
        "--recode", "A",
        "--out", raw_prefix,
        "--allow-no-sex",
        "--silent",
    ]
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"  chr{chrom}: PLINK ERROR:\n{result.stderr}")
        continue
    if os.path.exists(raw_file):
        raw_files[chrom] = raw_file
        n_snps = bim[bim["chr"] == chrom].shape[0]
        print(f"  chr{chrom:2d}: exported ({n_snps} SNPs)")
    else:
        print(f"  chr{chrom}: WARNING — .raw file not created")

print(f"\nSuccessfully exported {len(raw_files)} chromosomes")

# ===========================================================================
# Step 3: Sliding-window local ancestry inference
# ===========================================================================
print("\n--- Running sliding-window local ancestry inference ---")


def load_raw_file(path):
    """Load PLINK .raw file (additive encoding).
    Returns: genotype DataFrame (samples x SNPs), sample IIDs, SNP names.
    Missing genotypes (NA) are imputed to 0 (homozygous reference).
    """
    df = pd.read_csv(path, sep=r"\s+")
    iids = df["IID"].values
    # SNP columns start after FID, IID, PAT, MAT, SEX, PHENOTYPE (6 cols)
    geno_cols = df.columns[6:]
    geno = df[geno_cols].values.astype(np.float64)
    # Impute missing to column mean (population frequency * 2)
    col_means = np.nanmean(geno, axis=0)
    col_means = np.nan_to_num(col_means, nan=0.0)
    nan_mask = np.isnan(geno)
    geno[nan_mask] = np.take(col_means, np.where(nan_mask)[1]) if nan_mask.any() else geno[nan_mask]
    return geno, iids, geno_cols


def window_ancestry(bub_geno, ref_pop_genos, pop_labels, win_size=100, win_step=25):
    """
    Sliding-window local ancestry assignment.

    Parameters
    ----------
    bub_geno     : 1D array (n_snps,) — Bub's genotypes (0/1/2)
    ref_pop_genos: dict {pop_label: 2D array (n_samples, n_snps)} — reference genotypes
    pop_labels   : list of population labels (order for output)
    win_size     : window size in SNPs
    win_step     : step size in SNPs

    Returns
    -------
    assignments : list of (start_idx, end_idx, pop_label, scores_dict)
    """
    n_snps = len(bub_geno)
    assignments = []

    # Pre-compute population allele frequency profiles
    pop_profiles = {}
    for pl in pop_labels:
        pop_profiles[pl] = np.mean(ref_pop_genos[pl], axis=0)  # mean genotype per SNP

    starts = list(range(0, max(1, n_snps - win_size + 1), win_step))
    # Ensure we cover the tail
    if starts and starts[-1] + win_size < n_snps:
        starts.append(n_snps - win_size)

    for s in starts:
        e = min(s + win_size, n_snps)
        bub_win = bub_geno[s:e]

        # Skip windows where Bub is all-zero (monomorphic / missing region)
        if np.std(bub_win) < 1e-10 and np.mean(bub_win) < 1e-10:
            # Still assign based on population that is closest to all-zero
            pass

        best_pop = None
        best_score = -np.inf
        scores = {}
        for pl in pop_labels:
            ref_win = pop_profiles[pl][s:e]

            # Combined similarity metric:
            # 1) Pearson correlation (captures pattern matching)
            # 2) Negative Euclidean distance (captures magnitude closeness)
            # Weight correlation more heavily

            # Pearson correlation
            std_b = np.std(bub_win)
            std_r = np.std(ref_win)
            if std_b > 1e-10 and std_r > 1e-10:
                corr = np.corrcoef(bub_win, ref_win)[0, 1]
                if np.isnan(corr):
                    corr = 0.0
            else:
                corr = 0.0

            # Euclidean distance (normalised by window size)
            euc = euclidean(bub_win, ref_win) / np.sqrt(e - s)

            # Cosine similarity
            norm_b = np.linalg.norm(bub_win)
            norm_r = np.linalg.norm(ref_win)
            if norm_b > 1e-10 and norm_r > 1e-10:
                cos_sim = np.dot(bub_win, ref_win) / (norm_b * norm_r)
            else:
                cos_sim = 0.0

            # Combined score: weighted sum
            score = 0.40 * corr + 0.35 * cos_sim - 0.25 * euc
            scores[pl] = score

            if score > best_score:
                best_score = score
                best_pop = pl

        assignments.append((s, e, best_pop, scores))

    return assignments


def resolve_overlapping_windows(assignments, n_snps):
    """
    Convert overlapping window assignments to per-SNP ancestry calls
    using a voting scheme.
    """
    # Collect all unique pop labels
    all_pops = set()
    for _, _, pop, _ in assignments:
        all_pops.add(pop)
    pop_list = sorted(all_pops)
    pop_to_idx = {p: i for i, p in enumerate(pop_list)}

    # Accumulate votes per SNP
    votes = np.zeros((n_snps, len(pop_list)), dtype=np.float64)
    for s, e, pop, scores in assignments:
        # Weight by the margin of victory (how much better than second best)
        sorted_scores = sorted(scores.values(), reverse=True)
        if len(sorted_scores) > 1:
            margin = sorted_scores[0] - sorted_scores[1]
        else:
            margin = 1.0
        weight = max(margin, 0.01)  # minimum weight
        votes[s:e, pop_to_idx[pop]] += weight

    # Per-SNP: pick the pop with the most weighted votes
    snp_ancestry = np.array([pop_list[i] for i in np.argmax(votes, axis=1)])
    return snp_ancestry


# ===========================================================================
# Main analysis loop: chromosome by chromosome
# ===========================================================================
all_results = []  # list of dicts per chromosome

for chrom in autosomes:
    if chrom not in raw_files:
        print(f"  chr{chrom:2d}: SKIPPED (no .raw file)")
        continue

    # Load genotypes
    geno, iids, snp_names = load_raw_file(raw_files[chrom])

    # Identify Bub and reference indices
    iid_list = list(iids)
    if BUB_IID not in iid_list:
        print(f"  chr{chrom:2d}: WARNING — Bub not found, skipping")
        continue
    bub_idx = iid_list.index(BUB_IID)
    bub_geno = geno[bub_idx]

    # Build reference population geno arrays
    ref_genos = {}
    pop_labels = list(POP_DEFS.keys())
    for pl in pop_labels:
        idxs = [i for i, iid in enumerate(iids) if pop_sample_map.get(iid) == pl]
        if len(idxs) == 0:
            print(f"  chr{chrom:2d}: WARNING — no samples for {pl}")
        ref_genos[pl] = geno[idxs]

    # Get SNP positions (bp) from .bim for this chromosome
    bim_chr = bim[bim["chr"] == chrom].copy()
    # The .raw column names have _ALLELE appended; map back to .bim order
    # .raw columns are in the same order as the .bim entries for this chr
    snp_positions = bim_chr["bp"].values
    n_snps = len(bub_geno)

    if n_snps != len(snp_positions):
        # May differ slightly if plink dropped monomorphic SNPs; realign
        print(f"  chr{chrom:2d}: WARNING — SNP count mismatch "
              f"(raw={n_snps}, bim={len(snp_positions)}), truncating to min")
        min_n = min(n_snps, len(snp_positions))
        snp_positions = snp_positions[:min_n]
        bub_geno = bub_geno[:min_n]
        for pl in pop_labels:
            ref_genos[pl] = ref_genos[pl][:, :min_n]
        n_snps = min_n

    # Run sliding window
    assignments = window_ancestry(bub_geno, ref_genos, pop_labels,
                                  win_size=WIN_SIZE, win_step=WIN_STEP)

    # Resolve overlapping windows to per-SNP calls
    snp_ancestry = resolve_overlapping_windows(assignments, n_snps)

    # Store results
    chrom_result = {
        "chrom": chrom,
        "positions": snp_positions,
        "ancestry": snp_ancestry,
        "n_snps": n_snps,
    }
    all_results.append(chrom_result)

    # Summary for this chromosome
    unique, counts = np.unique(snp_ancestry, return_counts=True)
    summary = ", ".join(f"{u}={c}" for u, c in zip(unique, counts))
    print(f"  chr{chrom:2d}: {n_snps:5d} SNPs — {summary}")

print(f"\nLocal ancestry inference complete for {len(all_results)} chromosomes.")

# ===========================================================================
# Step 4: Save raw ancestry calls to TSV
# ===========================================================================
tsv_path = os.path.join(OUT_DIR, "bub_local_ancestry_calls.tsv")
print(f"\nSaving per-SNP ancestry calls to {tsv_path}")

rows = []
for cr in all_results:
    for pos, anc in zip(cr["positions"], cr["ancestry"]):
        rows.append({"chr": cr["chrom"], "bp": pos, "ancestry": anc})
calls_df = pd.DataFrame(rows)
calls_df.to_csv(tsv_path, sep="\t", index=False)
print(f"  Wrote {len(calls_df)} SNP ancestry calls.")

# Genome-wide summary
print("\n--- Genome-wide ancestry summary ---")
if len(calls_df) > 0:
    genome_counts = calls_df["ancestry"].value_counts()
    genome_total  = len(calls_df)
    for pop, cnt in genome_counts.items():
        pct = 100.0 * cnt / genome_total
        print(f"  {pop:8s}: {cnt:6d} SNPs  ({pct:5.1f}%)")
else:
    print("  WARNING: No ancestry calls produced.")

# ===========================================================================
# Step 5: Chromosome painting visualization
# ===========================================================================
print("\n--- Creating chromosome painting figure ---")

fig, ax = plt.subplots(figsize=(18, 22))

y_positions = []
y_labels = []

bar_height = 0.7
y_spacing = 1.0

for i, cr in enumerate(all_results):
    chrom = cr["chrom"]
    positions_bp = cr["positions"]
    ancestry = cr["ancestry"]
    n = cr["n_snps"]

    y = (len(all_results) - 1 - i) * y_spacing  # top-to-bottom
    y_positions.append(y)
    y_labels.append(f"Chr {chrom}")

    # Build segments: consecutive runs of the same ancestry
    if n == 0:
        continue

    # Convert positions to Mb
    positions_mb = positions_bp / 1e6

    # Find run-length encoding of ancestry
    segments = []
    seg_start = 0
    for j in range(1, n):
        if ancestry[j] != ancestry[seg_start]:
            # Segment from seg_start to j-1
            x_start = positions_mb[seg_start]
            x_end   = positions_mb[j - 1]
            # Extend slightly so there are no gaps
            if j < n:
                x_end = positions_mb[j]
            segments.append((x_start, x_end - x_start, ancestry[seg_start]))
            seg_start = j
    # Last segment
    x_start = positions_mb[seg_start]
    x_end   = positions_mb[-1]
    # Add a small extension so the last segment is visible
    if n > 1:
        avg_spacing = (positions_mb[-1] - positions_mb[0]) / (n - 1)
        x_end += avg_spacing
    segments.append((x_start, max(x_end - x_start, 0.01), ancestry[seg_start]))

    # Draw segments as broken bar
    for x_start_seg, width_seg, pop_seg in segments:
        color = POP_COLORS.get(pop_seg, POP_COLORS["Other"])
        ax.barh(y, width_seg, left=x_start_seg, height=bar_height,
                color=color, edgecolor="none", linewidth=0)

# Axis formatting
ax.set_yticks(y_positions)
ax.set_yticklabels(y_labels, fontsize=9)
ax.set_xlabel("Position (Mb)", fontsize=12)
ax.set_title("Bub — Chromosome Painting (Local Ancestry Inference)\n"
             "Sliding-window genotype similarity to reference breeds",
             fontsize=14, fontweight="bold")

# Legend
legend_patches = [
    mpatches.Patch(color=POP_COLORS["GSD"],   label="German Shepherd Dog (GSD)"),
    mpatches.Patch(color=POP_COLORS["Bully"], label="Bully (AMST + STAF)"),
    mpatches.Patch(color=POP_COLORS["CHOW"],  label="Chow Chow"),
    mpatches.Patch(color=POP_COLORS["GOLD"],  label="Golden Retriever"),
]
ax.legend(handles=legend_patches, loc="upper right", fontsize=10,
          framealpha=0.9, title="Ancestry", title_fontsize=11)

ax.set_xlim(left=0)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

plt.tight_layout()
fig_path = os.path.join(OUT_DIR, "chromosome_painting.png")
fig.savefig(fig_path, dpi=200, bbox_inches="tight")
plt.close(fig)
print(f"  Saved chromosome painting to {fig_path}")

# ===========================================================================
# Step 6: Per-chromosome summary bar chart
# ===========================================================================
print("\n--- Creating per-chromosome ancestry proportions chart ---")

fig2, ax2 = plt.subplots(figsize=(14, 10))

chrom_labels = []
pop_labels_ordered = ["GSD", "Bully", "CHOW", "GOLD"]
bottom_vals = np.zeros(len(all_results))
bar_data = {pl: [] for pl in pop_labels_ordered}

for cr in all_results:
    chrom_labels.append(f"Chr{cr['chrom']}")
    total = cr["n_snps"]
    for pl in pop_labels_ordered:
        cnt = np.sum(cr["ancestry"] == pl)
        bar_data[pl].append(cnt / total * 100 if total > 0 else 0)

x = np.arange(len(chrom_labels))
for pl in pop_labels_ordered:
    vals = np.array(bar_data[pl])
    ax2.bar(x, vals, bottom=bottom_vals, color=POP_COLORS[pl], label=pl,
            edgecolor="white", linewidth=0.3)
    bottom_vals += vals

ax2.set_xticks(x)
ax2.set_xticklabels(chrom_labels, rotation=90, fontsize=8)
ax2.set_ylabel("Ancestry Proportion (%)", fontsize=12)
ax2.set_title("Bub — Per-Chromosome Ancestry Proportions", fontsize=14,
              fontweight="bold")
ax2.legend(loc="upper right", fontsize=10)
ax2.set_ylim(0, 100)
ax2.spines["top"].set_visible(False)
ax2.spines["right"].set_visible(False)

plt.tight_layout()
fig2_path = os.path.join(OUT_DIR, "per_chromosome_ancestry.png")
fig2.savefig(fig2_path, dpi=200, bbox_inches="tight")
plt.close(fig2)
print(f"  Saved per-chromosome chart to {fig2_path}")

# ===========================================================================
# Done
# ===========================================================================
print("\n" + "=" * 70)
print("ALL DONE")
print("=" * 70)
print(f"\nOutput files:")
print(f"  1. {fig_path}")
print(f"  2. {fig2_path}")
print(f"  3. {tsv_path}")
