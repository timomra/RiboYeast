#!/usr/bin/env python3
"""Fig 2c, 2d — replicate reproducibility scatter plots (RPKM).
RPKM formula: Kasari et al. 2019, Figure 2 caption.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

BASE   = "/scratch/grp/msc_appbio/RiboYeast_G12"
COUNTS = f"{BASE}/intermediate/all_counts.txt"
MAP    = f"{BASE}/intermediate/metadata_map.tsv"
OUTDIR = f"{BASE}/intermediate/plots"
os.makedirs(OUTDIR, exist_ok=True)

meta = pd.read_csv(MAP, sep="\t")
print("=== metadata ===\n" + meta.to_string(index=False))

def err(assay, cond, rep):
    hit = meta[(meta.assay == assay) & (meta.condition == cond) & (meta.rep == rep)]
    assert len(hit) == 1, f"no unique sample for {assay}/{cond}/{rep}"
    return hit.err.iloc[0]

cnt = pd.read_csv(COUNTS, sep="\t", comment="#")
for c in list(cnt.columns[6:]):
    cnt.rename(columns={c: c.split("/")[-1].replace(".bam", "")}, inplace=True)
err_cols = [c for c in cnt.columns if c.startswith("ERR")]
print("\n=== counts columns ===\n", err_cols, sep="")

rpkm = cnt[["Geneid", "Length"]].copy()
for e in err_cols:
    tot = cnt[e].sum()
    rpkm[e] = cnt[e] / (cnt["Length"] / 1000 * tot / 1e6)
    print(f"{e}: total reads = {tot:,}")

def scatter(ax, e1, e2, title, paper_r2, min_rpkm=0.01):
    d = pd.DataFrame({"x": rpkm[e1], "y": rpkm[e2]}).dropna()
    d = d[(d.x > 0) & (d.y > 0)]
    if min_rpkm:
        d = d[(d.x >= min_rpkm) & (d.y >= min_rpkm)]
    lr = stats.linregress(np.log10(d.x), np.log10(d.y))
    r2 = lr.rvalue**2
    ax.scatter(d.x, d.y, s=2, alpha=0.3, color="black")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("1st replicate, RPKM")
    ax.set_ylabel("2nd replicate, RPKM")
    ax.set_title(f"{title}\nR² = {r2:.3f}  (paper: {paper_r2})", fontsize=10)
    return r2, len(d)

panels = [
    ("Ribo", "depleted", "Ribo-Seq 0.5 mM", 0.977),
    ("Ribo", "normal",   "Ribo-Seq 0 mM",   0.993),
    ("RNA",  "depleted", "RNA-Seq 0.5 mM",  0.971),
    ("RNA",  "normal",   "RNA-Seq 0 mM",    0.988),
]

fig, axes = plt.subplots(2, 2, figsize=(11, 11))
print("\n=== R² summary ===")
for ax, (a, c, title, paper_r2) in zip(axes.flat, panels):
    e1 = err(a, c, "rep1")
    e2 = err(a, c, "rep2")
    r2, n = scatter(ax, e1, e2, f"{title}: {e1} vs {e2}", paper_r2)
    print(f"{title:18s} {e1} vs {e2}: R² = {r2:.3f}  (paper {paper_r2})  n = {n}")

plt.tight_layout()
plt.savefig(f"{OUTDIR}/fig2cd_reproducibility.png", dpi=200)
plt.savefig(f"{OUTDIR}/fig2cd_reproducibility.pdf")
print(f"\nsaved: {OUTDIR}/fig2cd_reproducibility.png")
