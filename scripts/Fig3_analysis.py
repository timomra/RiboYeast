# %%
import os
os.chdir("/scratch/grp/msc_appbio/RiboYeast_G12/intermediate")

# %%
# load needed packages
import sys
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from scipy.stats import zscore

# %%
#connect the ERR numbers with sample names 
sample_names = {
    "ERR2660262": "Ribo_0mM_rep1", "ERR2660263": "Ribo_0mM_rep2",
    "ERR2660266": "Ribo_0.5mM_rep1", "ERR2660267": "Ribo_0.5mM_rep2",
    "ERR2660264": "RNA_0mM_rep1", "ERR2660265": "RNA_0mM_rep2",
    "ERR2660269": "RNA_0.5mM_rep1", "ERR2660271": "RNA_0.5mM_rep2",
}

#read FPKM files produced by cufflinks, make gene IDs row labels and select FPKM to keep expression value column
columns = {}
for run, name in sample_names.items():
    path = Path("Cufflinks_final") / run / "genes.fpkm_tracking"
    t = pd.read_csv(path, sep="\t")
    columns[name] = t.set_index("gene_id")["FPKM"]

# combine into 1 table where rows are genes and columns are samples
fpkm = pd.DataFrame(columns)

#assess df
print(fpkm.shape)
fpkm.head()

# %%
#check each gene ID appears once
print(fpkm.index.is_unique)

# %%
#gtf file read, lines beginning with # ignored, no header, assign names to fields
gtf = pd.read_csv(
    "../data/ScerR64-1-1.85.gtf", sep="\t", comment="#", header=None,
    names=["seqname", "source", "feature", "start", "end", "score", "strand", "frame", "attributes"]
)

#select rows where feature type is CDS (coding), takes gene ID from attributes and keeps unique IDs
#filter FPKM table to genes whose IDs occur in CDS
cds_genes = gtf.loc[gtf["feature"] == "CDS", "attributes"]
cds_genes = cds_genes.str.extract(r'gene_id "([^"]+)"')[0].unique()

#unique IDs, ORF is filtered expression table
orf = fpkm.loc[fpkm.index.isin(cds_genes)]
print(len(cds_genes), orf.shape)

# %%
#pick one sample
sample1RNA0 = orf["RNA_0mM_rep1"]

#filter out genes with 0 as can' get log value, log 10 values calculated
#plot histogram with red line at log10=0
plt.hist(np.log10(sample1RNA0[sample1RNA0 >0]), bins=100)
plt.axvline(0, color="red")
plt.xlabel("log10(FPKM), RNA-Seq, 0 mM, replicate 1")
plt.ylabel("number of genes")
plt.show()

#log10=0 is where FPKM is 1. Paper doesn't explain how they filter but this figure shows values close to 0 would give extreme rations in later calulation

# %%
#filter out anything with FPKM lower than 1 as these small values skew the data and 0 values produce NaN
filtered = orf[(orf >1).all(axis=1)]
print(len(filtered))

# %%
#calculate for each gene how much it changed when eEF3 depleted

#create table for output
changes = pd.DataFrame(index=filtered.index)

#code runs twice, once for rep 1 and once for rep 2 so replicates stay matched
#calculate fold change
#log2 for fold change so +1 = doubled and -1 = halved , paper uses log2
# output put into changes table
for c in ["rep1", "rep2"]:
    changes[f"ribo_{c}"] = np.log2(filtered[f"Ribo_0.5mM_{c}"] / filtered[f"Ribo_0mM_{c}"])
    changes[f"rna_{c}"] = np.log2(filtered[f"RNA_0.5mM_{c}"] / filtered[f"RNA_0mM_{c}"])
    changes[f"load_{c}"] = changes[f"ribo_{c}"] - changes[f"rna_{c}"]

print(changes.shape)
changes.head()

# %%
# calculate z score using SciPy as stated by paper
z = pd.DataFrame(zscore(changes, axis=0), index=changes.index, columns=changes.columns)

# checks as z scores should average at 0 and sd of 1
print(z.mean().round(3))
print(z.std().round(3))

# %%
#create 2 empty dircetories
up, down = {}, {}

#filter genes with z-score >2 or <-2 as according with paper
for p in ["ribo", "rna", "load"]:
    up[p] = (z[f"{p}_rep1"] >2)  & (z[f"{p}_rep2"] >2)
    down[p] = (z[f"{p}_rep1"] <-2) & (z[f"{p}_rep2"] <-2)
    print(p, "up:", up[p].sum(), "down:", down[p].sum())

# %%
#check YEF3 as this codes eEF3 so know it should go down in both
print("YEF3 down in Ribo-Seq:", down["ribo"]["YLR249W"])
print("YEF3 down in RNA-Seq:", down["rna"]["YLR249W"])

# %%
#log2 of the filtered FPKM values, used for the scatter plots and the 4.5 sensitivity check
logs = np.log2(filtered)
print(logs.shape)

# %%
#make plot for ribo-seq data
#testing to get format like paper

# average values for rep 1 and 2
x = logs[["Ribo_0mM_rep1", "Ribo_0mM_rep2"]].mean(axis=1)
y = logs[["Ribo_0.5mM_rep1", "Ribo_0.5mM_rep2"]].mean(axis=1)

#create plot using ribo list - filtered z scores
plt.figure(figsize=(5, 5))
plt.scatter(x, y, s=10, c="grey")
plt.scatter(x[down["ribo"]], y[down["ribo"]], s=10, c="blue")
plt.scatter(x[up["ribo"]], y[up["ribo"]], s=10, c="red")
plt.title("Ribo-Seq")
plt.xlabel("log2(FPKM), 0 mM Met")
plt.ylabel("log2(FPKM), 0.5 mM Met")
plt.text(0.05, 0.95, f"up: {up['ribo'].sum()}", color="red", transform=plt.gca().transAxes, va="top")
plt.text(0.95, 0.05, f"down: {down['ribo'].sum()}", color="blue", transform=plt.gca().transAxes, ha="right")
plt.show()

# %%
#create plot with all 3 panels as in fig 3 of paper
plots = {
    "Ribo-Seq": (logs[["Ribo_0mM_rep1", "Ribo_0mM_rep2"]].mean(axis=1),
                 logs[["Ribo_0.5mM_rep1", "Ribo_0.5mM_rep2"]].mean(axis=1), "ribo"),
    "RNA-Seq": (logs[["RNA_0mM_rep1", "RNA_0mM_rep2"]].mean(axis=1),
                logs[["RNA_0.5mM_rep1", "RNA_0.5mM_rep2"]].mean(axis=1), "rna"),
    "Ribosomal load": ((logs["Ribo_0mM_rep1"] - logs["RNA_0mM_rep1"] +
                        logs["Ribo_0mM_rep2"] - logs["RNA_0mM_rep2"]) / 2,
                       (logs["Ribo_0.5mM_rep1"] - logs["RNA_0.5mM_rep1"] +
                        logs["Ribo_0.5mM_rep2"] - logs["RNA_0.5mM_rep2"]) / 2, "load"),
}

fig, axes = plt.subplots(1, 3, figsize=(15, 5))
for ax, (title, (x, y, w)) in zip(axes, plots.items()):
    ax.scatter(x, y, s=10, c="grey")
    ax.scatter(x[down[w]], y[down[w]], s=10, c="blue")
    ax.scatter(x[up[w]], y[up[w]], s=10, c="red")
    ax.set_xlabel("log2, 0 mM Met")
    ax.set_ylabel("log2, 0.5 mM Met")
    ax.text(0.05, 0.95, f"up: {up[w].sum()}", color="red", transform=ax.transAxes, va="top")
    ax.text(0.95, 0.05, f"down: {down[w].sum()}", color="blue", transform=ax.transAxes, ha="right")
    ax.set_title(title)
    
plt.tight_layout()
plt.savefig("../results/figure3.png", dpi=300, bbox_inches="tight")
plt.show()

# %%
#make directory called go-lists
go = Path("../results/go_lists")
go.mkdir(exist_ok=True)

#keep only genes that are up regulated, save names in list
#repeat for down regulated genes
for r in ["ribo", "rna", "load"]:
    up[r][up[r]].index.to_series().to_csv(go / f"{r}_up.txt", index=False, header=False)
    down[r][down[r]].index.to_series().to_csv(go / f"{r}_down.txt", index=False, header=False)

#save every gene name that passed the filtering to use as background comparison
logs.index.to_series().to_csv(go / "go_background.txt", index=False, header=False)

# %%
#paper plots appear to start from around 4.5 and no value in their supplementary data set goes below 4.5 so cut off and see how affects output
cutoff = 4.5

# mean log2 FPKM of replicates in each condition
FPKMmeans = pd.DataFrame({
    "ribo_0": logs[["Ribo_0mM_rep1", "Ribo_0mM_rep2"]].mean(axis=1),
    "ribo_0.5": logs[["Ribo_0.5mM_rep1", "Ribo_0.5mM_rep2"]].mean(axis=1),
    "rna_0": logs[["RNA_0mM_rep1", "RNA_0mM_rep2"]].mean(axis=1),
    "rna_0.5": logs[["RNA_0.5mM_rep1", "RNA_0.5mM_rep2"]].mean(axis=1),
})

# keep a gene if all means are =>4.5
keep_filtered = (FPKMmeans >= cutoff).all(axis=1)
logs_filtered = logs[keep_filtered]
print(len(logs_filtered))

# same steps as the main analysis, on the smaller gene set
filtereddf = pd.DataFrame(index=logs_filtered.index)
for n in ["rep1", "rep2"]:
    filtereddf[f"ribo_{n}"] = logs_filtered[f"Ribo_0.5mM_{n}"] - logs_filtered[f"Ribo_0mM_{n}"]
    filtereddf[f"rna_{n}"] = logs_filtered[f"RNA_0.5mM_{n}"] - logs_filtered[f"RNA_0mM_{n}"]
    filtereddf[f"load_{n}"] = filtereddf[f"ribo_{n}"] - filtereddf[f"rna_{n}"]

z_filtered = pd.DataFrame(zscore(filtereddf, axis=0), index=filtereddf.index, columns=filtereddf.columns)

up_filtered, down_filtered = {}, {}
for n in ["ribo", "rna", "load"]:
    up_filtered[n] = (z_filtered[f"{n}_rep1"] >2) & (z_filtered[f"{n}_rep2"] >2)
    down_filtered[n] = (z_filtered[f"{n}_rep1"] <-2) & (z_filtered[f"{n}_rep2"] <-2)
    print(n, "up:", up_filtered[n].sum(), "down:", down_filtered[n].sum())

# %%
#Means of genes kept 
keep_filtered_means = FPKMmeans[keep_filtered]
ribo0 = keep_filtered_means["ribo_0"]
ribo5 = keep_filtered_means["ribo_0.5"]
rna0 = keep_filtered_means["rna_0"]
rna5 = keep_filtered_means["rna_0.5"]

#make dictionary for panel names, x axis, y axis and a key.
panels_filtered = {
    "Ribo-Seq": (ribo0, ribo5, "ribo"),
    "RNA-Seq": (rna0, rna5, "rna"),
    "Ribosomal load": (ribo0 - rna0, ribo5 - rna5, "load"),
}

#plot as before
fig, axes = plt.subplots(1, 3, figsize=(15, 5))
for ax, (title, (p, q, r)) in zip(axes, panels_filtered.items()):
    ax.scatter(p, q, s=10, c="grey")
    ax.scatter(p[down_filtered[r]], q[down_filtered[r]], s=10, c="blue")
    ax.scatter(p[up_filtered[r]],   q[up_filtered[r]],   s=10, c="red")
    ax.set_xlabel("log2, 0 mM Met")
    ax.set_ylabel("log2, 0.5 mM Met")
    ax.text(0.05, 0.95, f"up: {up_filtered[r].sum()}", color="red", transform=ax.transAxes, va="top")
    ax.text(0.95, 0.05, f"down: {down_filtered[r].sum()}", color="blue", transform=ax.transAxes, ha="right")
    ax.set_title(title)
    
plt.tight_layout()
plt.show()

# %%
#new folder for filtred lists
out_filtered = Path("../results/go_lists_cutoff4.5")
out_filtered.mkdir(exist_ok=True)

#save lists as before
for f in ["ribo", "rna", "load"]:
    up_filtered[f][up_filtered[f]].index.to_series().to_csv(out_filtered / f"{f}_up.txt", index=False, header=False)
    down_filtered[f][down_filtered[f]].index.to_series().to_csv(out_filtered / f"{f}_down.txt", index=False, header=False)

# background = 2,978 genes that passed 4.5 filter
logs_filtered.index.to_series().to_csv(out_filtered / "go_background.txt", index=False, header=False)

# %%
#checking package versions
print("Python", sys.version.split()[0])
print("pandas", pd.__version__)
print("numpy", np.__version__)
import matplotlib
import scipy
print("matplotlib", matplotlib.__version__)
print("scipy", scipy.__version__)

# %%
#Comparing output to paper

# %%
# Heat/stress genes from paper
heat = ["YBR072W", "YDR074W", "YER103W", "YFL014W", "YLL026W", "YOL052C-A", "YML100W"]

heat_table = changes.reindex(heat).round(2)
heat_table["ribo_up"] = up["ribo"].reindex(heat)
heat_table["rna_up"] = up["rna"].reindex(heat)
heat_table

# %%
heat_z = z.reindex(heat).round(2)
heat_z["ribo_up"] = up["ribo"].reindex(heat)
heat_z["rna_up"] = up["rna"].reindex(heat)
heat_z


