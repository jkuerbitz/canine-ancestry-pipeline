#!/usr/bin/env python3
"""
RFMix2 Local Ancestry Pipeline for Bub (mixed-breed dog)
==========================================================

Pipeline steps:
  1. Generate uniform-rate genetic maps (1.3 cM/Mb) per chromosome
  2. Convert PLINK data to per-chromosome VCFs
  3. Phase with Beagle (all samples together for best quality)
  4. Create sample map (reference breed assignments)
  5. Run RFMix2 per chromosome
  6. Aggregate results (genome-wide and per-chromosome ancestry)

Reference populations:
  GSD   = German Shepherd Dog (10 samples)
  Bully = AMST (6) + STAF (10) combined
  CHOW  = Chow Chow (10)
  GOLD  = Golden Retriever (10)

Input:  data/processed/qc/qc_filtered.bed/.bim/.fam (143,122 SNPs, 1,356 samples)
Output: results/rfmix/
"""

import os
import sys
import subprocess
import glob
import numpy as np
import pandas as pd

# ===========================================================================
# Configuration
# ===========================================================================
PROJECT = "/home/jeff/gdrive/Bub_DNA"
QC_PREFIX = os.path.join(PROJECT, "data/processed/qc/qc_filtered")
OUT_DIR = os.path.join(PROJECT, "results/rfmix")
BUB_IID = "WG0394888-DNA_G05_31220412002563"
N_AUTOSOMES = 38
CANINE_CM_PER_MB = 1.3  # average canine recombination rate

# Reference population definitions (FID codes -> pop label)
POP_DEFS = {
    "GSD":   ["GSD"],
    "Bully": ["AMST", "STAF"],
    "CHOW":  ["CHOW"],
    "GOLD":  ["GOLD"],
}

# Create output subdirectories
for subdir in ["genetic_maps", "chr", "phased", "query", "reference", "output"]:
    os.makedirs(os.path.join(OUT_DIR, subdir), exist_ok=True)

def run_cmd(cmd, desc="", timeout=3600):
    """Run a shell command, return (success, stdout, stderr)."""
    if desc:
        print(f"  [{desc}]")
    proc = subprocess.run(
        cmd, shell=True, capture_output=True, text=True, timeout=timeout
    )
    if proc.returncode != 0:
        print(f"  FAILED (exit {proc.returncode})")
        stderr_tail = proc.stderr[-300:] if len(proc.stderr) > 300 else proc.stderr
        print(f"  stderr: {stderr_tail}")
        return False, proc.stdout, proc.stderr
    return True, proc.stdout, proc.stderr

# ===========================================================================
# Load .fam and .bim
# ===========================================================================
print("=" * 70)
print("RFMIX2 LOCAL ANCESTRY PIPELINE")
print("=" * 70)

fam = pd.read_csv(QC_PREFIX + ".fam", sep=r"\s+", header=None,
                   names=["FID", "IID", "father", "mother", "sex", "pheno"])
bim = pd.read_csv(QC_PREFIX + ".bim", sep="\t", header=None,
                   names=["chr", "snp", "cm", "bp", "a1", "a2"])

n_samples = len(fam)
print(f"Samples: {n_samples}")
print(f"Total SNPs: {len(bim)}")

# Find Bub
bub_row = fam[fam["IID"] == BUB_IID]
if len(bub_row) == 0:
    sys.exit(f"ERROR: Bub not found with IID={BUB_IID}")
bub_fid = bub_row.iloc[0]["FID"]
print(f"Bub: FID={bub_fid} IID={BUB_IID}")

# Get autosome list
autosomes = sorted([c for c in bim["chr"].unique() if 1 <= c <= N_AUTOSOMES])
print(f"Autosomes: {autosomes[0]}-{autosomes[-1]} ({len(autosomes)} chromosomes)")

# Build reference sample map
ref_samples = {}  # IID -> pop_label
ref_counts = {}
for pop_label, fid_codes in POP_DEFS.items():
    mask = fam["FID"].isin(fid_codes)
    for _, row in fam[mask].iterrows():
        ref_samples[row["IID"]] = pop_label
    ref_counts[pop_label] = mask.sum()
print(f"Reference samples: {ref_counts} (total: {sum(ref_counts.values())})")

# ===========================================================================
# Step 1: Generate uniform-rate genetic maps
# ===========================================================================
print("\n--- Step 1: Generating genetic maps ---")

for chrom in autosomes:
    map_file = os.path.join(OUT_DIR, "genetic_maps", f"chr{chrom}.map")
    if os.path.exists(map_file):
        continue

    chr_snps = bim[bim["chr"] == chrom].sort_values("bp")
    with open(map_file, "w") as f:
        for _, snp in chr_snps.iterrows():
            pos_bp = snp["bp"]
            pos_cm = pos_bp * CANINE_CM_PER_MB / 1e6
            f.write(f"{chrom}\t{pos_bp}\t{pos_cm:.6f}\n")

print(f"  Generated {len(autosomes)} genetic map files")

# ===========================================================================
# Step 2: Convert to per-chromosome VCFs
# ===========================================================================
print("\n--- Step 2: Converting to per-chromosome VCFs ---")

for chrom in autosomes:
    vcf_file = os.path.join(OUT_DIR, "chr", f"chr{chrom}.vcf")
    if os.path.exists(vcf_file) or os.path.exists(vcf_file + ".gz"):
        continue

    cmd = (f"conda run -n canine_analysis plink --dog "
           f"--bfile {QC_PREFIX} --chr {chrom} "
           f"--recode vcf --out {os.path.join(OUT_DIR, 'chr', f'chr{chrom}')} "
           f"--allow-no-sex --silent")
    ok, _, _ = run_cmd(cmd, f"chr{chrom}")
    if not ok:
        print(f"  WARNING: Failed to convert chr{chrom}")

print("  VCF conversion complete")

# ===========================================================================
# Step 3: Phase with Beagle (per chromosome)
# ===========================================================================
print("\n--- Step 3: Phasing with Beagle ---")

for chrom in autosomes:
    phased_file = os.path.join(OUT_DIR, "phased", f"chr{chrom}.vcf.gz")
    if os.path.exists(phased_file):
        print(f"  chr{chrom}: already phased, skipping")
        continue

    vcf_file = os.path.join(OUT_DIR, "chr", f"chr{chrom}.vcf")
    if not os.path.exists(vcf_file):
        print(f"  chr{chrom}: no VCF, skipping")
        continue

    out_prefix = os.path.join(OUT_DIR, "phased", f"chr{chrom}")
    cmd = (f"conda run -n canine_analysis beagle "
           f"gt={vcf_file} "
           f"out={out_prefix} "
           f"nthreads=4")
    print(f"  Phasing chr{chrom}...")
    ok, stdout, stderr = run_cmd(cmd, timeout=1800)
    if not ok:
        print(f"  WARNING: Beagle failed on chr{chrom}")
    else:
        print(f"  chr{chrom}: phased successfully")

print("  Phasing complete")

# ===========================================================================
# Step 4: Create sample map and sample lists for VCF splitting
# ===========================================================================
print("\n--- Step 4: Creating sample map and splitting VCFs ---")

# PLINK --recode vcf uses FID_IID as VCF sample names
# Build a mapping from IID to VCF sample name
def vcf_sample_name(fid, iid):
    return f"{fid}_{iid}"

# Sample map for RFMix (reference samples only, using VCF sample names)
sample_map_file = os.path.join(OUT_DIR, "sample_map.txt")
with open(sample_map_file, "w") as f:
    for _, row in fam.iterrows():
        iid = row["IID"]
        if iid in ref_samples:
            vcf_name = vcf_sample_name(row["FID"], iid)
            f.write(f"{vcf_name}\t{ref_samples[iid]}\n")

n_ref = sum(1 for _ in open(sample_map_file))
print(f"  Sample map: {n_ref} reference samples -> {sample_map_file}")

# Create sample list files for bcftools subsetting (using VCF sample names)
ref_list_file = os.path.join(OUT_DIR, "ref_samples.txt")
query_list_file = os.path.join(OUT_DIR, "query_samples.txt")

with open(ref_list_file, "w") as f:
    for _, row in fam.iterrows():
        if row["IID"] in ref_samples:
            f.write(f"{vcf_sample_name(row['FID'], row['IID'])}\n")

with open(query_list_file, "w") as f:
    for _, row in fam.iterrows():
        if row["IID"] not in ref_samples:
            f.write(f"{vcf_sample_name(row['FID'], row['IID'])}\n")

print(f"  Reference sample list: {n_ref} samples")
print(f"  Query sample list: {len(fam) - n_ref} samples")

# Split phased VCFs into query and reference using bcftools
print("\n--- Step 4b: Splitting phased VCFs into query/reference ---")

for chrom in autosomes:
    phased_file = os.path.join(OUT_DIR, "phased", f"chr{chrom}.vcf.gz")
    query_vcf = os.path.join(OUT_DIR, "query", f"chr{chrom}.vcf.gz")
    ref_vcf = os.path.join(OUT_DIR, "reference", f"chr{chrom}.vcf.gz")

    if not os.path.exists(phased_file):
        print(f"  chr{chrom}: no phased VCF, skipping")
        continue

    # Index phased VCF if needed
    if not os.path.exists(phased_file + ".tbi") and not os.path.exists(phased_file + ".csi"):
        run_cmd(f"conda run -n canine_analysis bcftools index {phased_file}",
                f"index chr{chrom}")

    if not os.path.exists(query_vcf):
        ok, _, _ = run_cmd(
            f"conda run -n canine_analysis bcftools view "
            f"-S {query_list_file} -Oz -o {query_vcf} {phased_file}",
            f"query chr{chrom}")
        if ok:
            run_cmd(f"conda run -n canine_analysis bcftools index {query_vcf}")

    if not os.path.exists(ref_vcf):
        ok, _, _ = run_cmd(
            f"conda run -n canine_analysis bcftools view "
            f"-S {ref_list_file} -Oz -o {ref_vcf} {phased_file}",
            f"ref chr{chrom}")
        if ok:
            run_cmd(f"conda run -n canine_analysis bcftools index {ref_vcf}")

print("  VCF splitting complete")

# ===========================================================================
# Step 5: Run RFMix2 (per chromosome)
# ===========================================================================
print("\n--- Step 5: Running RFMix2 ---")

for chrom in autosomes:
    output_prefix = os.path.join(OUT_DIR, "output", f"chr{chrom}")
    msp_file = output_prefix + ".msp.tsv"
    if os.path.exists(msp_file):
        print(f"  chr{chrom}: output already exists, skipping")
        continue

    query_vcf = os.path.join(OUT_DIR, "query", f"chr{chrom}.vcf.gz")
    ref_vcf = os.path.join(OUT_DIR, "reference", f"chr{chrom}.vcf.gz")
    map_file = os.path.join(OUT_DIR, "genetic_maps", f"chr{chrom}.map")

    if not os.path.exists(query_vcf) or not os.path.exists(ref_vcf):
        print(f"  chr{chrom}: missing query or reference VCF, skipping")
        continue

    cmd = (f"conda run -n canine_analysis rfmix "
           f"-f {query_vcf} "
           f"-r {ref_vcf} "
           f"-m {sample_map_file} "
           f"-g {map_file} "
           f"-o {output_prefix} "
           f"--chromosome={chrom} "
           f"--n-threads=4")
    print(f"  Running RFMix on chr{chrom}...")
    ok, stdout, stderr = run_cmd(cmd, timeout=1800)
    if not ok:
        print(f"  WARNING: RFMix failed on chr{chrom}")
    else:
        print(f"  chr{chrom}: RFMix complete")

print("  RFMix2 analysis complete")

# ===========================================================================
# Step 6: Aggregate results
# ===========================================================================
print("\n--- Step 6: Aggregating results ---")

# Parse .msp.tsv files (most-likely ancestry per segment)
# MSP format: 6-column header, then per-segment rows
# #chm  spos  epos  sgpos  egpos  n_snps  sample1.0  sample1.1  sample2.0 ...
# Population codes are in the first line of the file as a comment

all_segments = []
pop_order = None  # will be read from header

for chrom in autosomes:
    msp_file = os.path.join(OUT_DIR, "output", f"chr{chrom}.msp.tsv")
    if not os.path.exists(msp_file):
        continue

    with open(msp_file) as f:
        # First line: #Subpopulation order/codes: GSD=0\tBully=1\tCHOW=2\tGOLD=3
        header1 = f.readline().strip()
        if pop_order is None and "Subpopulation" in header1:
            # Parse population order
            parts = header1.split(":")[-1].strip().split("\t")
            pop_order = {}
            for p in parts:
                if "=" in p:
                    name, idx = p.split("=")
                    pop_order[int(idx)] = name.strip()

        # Second line: column headers
        header2 = f.readline().strip()
        cols = header2.lstrip("#").split("\t")

        # Data lines
        for line in f:
            fields = line.strip().split("\t")
            if len(fields) < 6:
                continue
            chm = fields[0]
            spos = int(fields[1])
            epos = int(fields[2])
            sgpos = float(fields[3])
            egpos = float(fields[4])
            n_snps = int(fields[5])

            # Remaining fields: haplotype ancestry calls for each sample
            # Format: sample1.0, sample1.1, sample2.0, sample2.1, ...
            # We need to find Bub's columns
            hap_calls = [int(x) for x in fields[6:]]

            all_segments.append({
                "chrom": int(chm) if chm.isdigit() else chm,
                "spos": spos,
                "epos": epos,
                "length_bp": epos - spos,
                "n_snps": n_snps,
                "hap_calls": hap_calls,
            })

if not all_segments:
    print("  WARNING: No RFMix output segments found!")
    print("  Check if RFMix ran successfully.")
    sys.exit(1)

print(f"  Total segments across all chromosomes: {len(all_segments)}")
if pop_order:
    print(f"  Population order: {pop_order}")

# Find Bub's column indices in the MSP file
# MSP column order matches the QUERY VCF sample order (not the full phased VCF)
# Read the query VCF header to find Bub's index
bub_col_idx = None
bub_vcf_name = vcf_sample_name(bub_fid, BUB_IID)
print(f"  Looking for Bub as: {bub_vcf_name}")
sample_vcf = os.path.join(OUT_DIR, "query", f"chr{autosomes[0]}.vcf.gz")
if os.path.exists(sample_vcf):
    import gzip
    with gzip.open(sample_vcf, "rt") as f:
        for line in f:
            if line.startswith("#CHROM"):
                vcf_samples = line.strip().split("\t")[9:]
                print(f"  Query VCF has {len(vcf_samples)} samples")
                if bub_vcf_name in vcf_samples:
                    bub_sample_idx = vcf_samples.index(bub_vcf_name)
                    # Each sample has 2 haplotypes: idx*2 and idx*2+1
                    bub_col_idx = (bub_sample_idx * 2, bub_sample_idx * 2 + 1)
                    print(f"  Bub is sample #{bub_sample_idx} in query VCF, "
                          f"haplotype columns: {bub_col_idx}")
                break

if bub_col_idx is None:
    print("  WARNING: Could not find Bub in VCF samples!")
    sys.exit(1)

# Extract Bub's local ancestry
bub_segments = []
for seg in all_segments:
    haps = seg["hap_calls"]
    if len(haps) > max(bub_col_idx):
        hap0 = haps[bub_col_idx[0]]
        hap1 = haps[bub_col_idx[1]]
        bub_segments.append({
            "chrom": seg["chrom"],
            "spos": seg["spos"],
            "epos": seg["epos"],
            "length_bp": seg["length_bp"],
            "hap0": pop_order.get(hap0, f"pop{hap0}") if pop_order else hap0,
            "hap1": pop_order.get(hap1, f"pop{hap1}") if pop_order else hap1,
        })

print(f"  Bub's segments: {len(bub_segments)}")

# Save Bub's segment-level results
seg_df = pd.DataFrame(bub_segments)
seg_file = os.path.join(OUT_DIR, "bub_rfmix_segments.tsv")
seg_df.to_csv(seg_file, sep="\t", index=False)
print(f"  Saved segment data: {seg_file}")

# Calculate genome-wide proportions (weighted by segment length)
# Each segment has 2 haplotypes, so weight each haplotype by half the segment length
genome_total_bp = 0
pop_bp = {}  # pop -> total bp assigned

for _, seg in seg_df.iterrows():
    length = seg["length_bp"]
    genome_total_bp += length  # count once (not doubled, since we handle 2 haps)

    for hap_pop in [seg["hap0"], seg["hap1"]]:
        pop_bp[hap_pop] = pop_bp.get(hap_pop, 0) + length / 2  # half per haplotype

print("\n--- Genome-wide ancestry proportions ---")
for pop in sorted(pop_bp, key=lambda x: -pop_bp[x]):
    pct = 100 * pop_bp[pop] / (genome_total_bp / 2) if genome_total_bp > 0 else 0
    # Normalize: genome_total_bp/2 since we split each segment into 2 haplotypes
    # Actually: total diploid length = genome_total_bp
    # Each hap gets length/2, so total per hap = genome_total_bp/2
    # Proportion = pop_bp[pop] / (genome_total_bp/2) ... but we already divided by 2 above
    # So: pop_bp sums to genome_total_bp (half from hap0, half from hap1)
    # pct = pop_bp[pop] / genome_total_bp * 100
    pct = 100 * pop_bp[pop] / genome_total_bp if genome_total_bp > 0 else 0
    print(f"  {pop:8s}: {pct:6.2f}%")

# Per-chromosome proportions
print("\n--- Per-chromosome ancestry ---")
chr_ancestry = {}
for chrom in autosomes:
    chr_segs = seg_df[seg_df["chrom"] == chrom]
    if len(chr_segs) == 0:
        continue
    chr_total = chr_segs["length_bp"].sum()
    chr_pops = {}
    for _, seg in chr_segs.iterrows():
        length = seg["length_bp"]
        for hap_pop in [seg["hap0"], seg["hap1"]]:
            chr_pops[hap_pop] = chr_pops.get(hap_pop, 0) + length / 2
    chr_ancestry[chrom] = {p: v / chr_total * 100 if chr_total > 0 else 0
                           for p, v in chr_pops.items()}

for chrom in autosomes:
    if chrom in chr_ancestry:
        parts = [f"{p}={v:.0f}%" for p, v in
                 sorted(chr_ancestry[chrom].items(), key=lambda x: -x[1])]
        print(f"  chr{chrom:2d}: {', '.join(parts)}")

# Save summary
summary_file = os.path.join(OUT_DIR, "rfmix_summary.txt")
with open(summary_file, "w") as f:
    f.write("RFMix2 Local Ancestry Analysis — Summary\n")
    f.write("=" * 60 + "\n\n")

    f.write("Genome-wide ancestry proportions:\n")
    for pop in sorted(pop_bp, key=lambda x: -pop_bp[x]):
        pct = 100 * pop_bp[pop] / genome_total_bp if genome_total_bp > 0 else 0
        f.write(f"  {pop:8s}: {pct:6.2f}%\n")

    f.write(f"\nTotal genome length analyzed: {genome_total_bp/1e6:.1f} Mb\n")
    f.write(f"Total segments: {len(bub_segments)}\n")

    f.write("\nPer-chromosome ancestry:\n")
    for chrom in autosomes:
        if chrom in chr_ancestry:
            parts = [f"{p}={v:.0f}%" for p, v in
                     sorted(chr_ancestry[chrom].items(), key=lambda x: -x[1])]
            f.write(f"  chr{chrom:2d}: {', '.join(parts)}\n")

print(f"\n  Saved summary: {summary_file}")

# ===========================================================================
# Done
# ===========================================================================
print("\n" + "=" * 70)
print("RFMIX2 PIPELINE COMPLETE")
print("=" * 70)
print(f"\nOutput files:")
print(f"  1. {seg_file}")
print(f"  2. {summary_file}")
print(f"  3. Per-chromosome MSP files in: {os.path.join(OUT_DIR, 'output')}/")
