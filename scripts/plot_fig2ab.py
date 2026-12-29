#!/usr/bin/env python3
"""Fig 2a, 2b — Ribo-Seq browser tracks at YEF3 and PGK1 loci.

Track = 5'-end read counts per genomic position, normalised to RPM.
"""
import os, subprocess
import numpy as np
import pysam
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = "/scratch/grp/msc_appbio/RiboYeast_G12"
ALN  = BASE + "/intermediate/Aligning"
OUT  = BASE + "/intermediate/plots"
os.makedirs(OUT, exist_ok=True)

# putting the gene from the Ensembl, see paper method
GENES = {
    "YEF3": {"gene_id": "YLR249W", "chr": "XII",
              "start": 636780, "end": 639914,
              "pad": 400, "ymax": 80, "strand": "+"},
    "PGK1": {"gene_id": "YCR012W", "chr": "III",
              "start": 137746, "end": 138996,
              "pad": 400, "ymax": 250, "strand": "+"},
}

# Ribo-Seq rep1 see metadata_map.tsv
COND_TO_ERR = {"0 mM": "ERR2660262", "0.5 mM": "ERR2660266"}

#read-length filter where 0 = no filter, see your note
LEN_MIN, LEN_MAX = 0, 999

def total_primary_mapped(bam_path):
    """Denominator for RPM = total primary mapped reads in BAM."""
    out = subprocess.check_output(
        ["samtools", "view", "-c", "-F", "0x904", bam_path], text=True)
    return int(out.strip())

def end5_counts(bam_path, chrom, start, end, strand):
    """5'-end count per position on the strand."""
    counts = np.zeros(end - start, dtype=np.int64)
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for read in bam.fetch(chrom, start, end):
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            if not (LEN_MIN <= read.query_length <= LEN_MAX):
                continue
            if strand == "+":
                if read.is_reverse:
                    continue
                pos = read.reference_start
            else:
                if not read.is_reverse:
                    continue
                pos = read.reference_end - 1
            if start <= pos < end:
                counts[pos - start] += 1
    return counts

print("5'-end RPM tracks")
# plotting the figure2 a and b 
fig, axes = plt.subplots(4, 1, figsize=(10, 9))

for i, (gene, g) in enumerate(GENES.items()):
    s = g["start"] - g["pad"]
    e = g["end"] + g["pad"]
    positions = np.arange(s, e)
    for j, cond in enumerate(["0 mM", "0.5 mM"]):
        err = COND_TO_ERR[cond]
        bam_path = f"{ALN}/{err}.bam"
        total = total_primary_mapped(bam_path)
        counts = end5_counts(bam_path, g["chr"], s, e, g["strand"])
        rpm = counts * 1e6 / total
        color = "grey" if j == 0 else "tab:red"
        ax = axes[2*i + j]
        ax.bar(positions, rpm, width=1.0, color=color, linewidth=0)
        ax.set_xlim(s, e)
        ax.set_ylim(0, g["ymax"])
        ax.set_ylabel("Ribo-Seq reads, RPM")
        ax.axvline(g["start"], color="green", linestyle="--", linewidth=0.8)
        ax.axvline(g["end"],   color="green", linestyle="--", linewidth=0.8)
        ax.set_title(f"{gene} ({g['gene_id']}) — {cond} [{err}, total={total:,}]",
                     fontsize=9, loc="left")
        print(f"  {gene:4s} {cond:7s}: peak = {rpm.max():7.1f} RPM  "
              f"(paper y-axis {g['ymax']})")
    axes[2*i + 1].set_xlabel(f"{g['chr']} position (bp)")

plt.tight_layout()
plt.savefig(OUT + "/fig2ab_tracks.png", dpi=200)
plt.savefig(OUT + "/fig2ab_tracks.pdf")
print("saved", OUT + "/fig2ab_tracks.png")
