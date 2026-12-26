#!/usr/bin/env python3
"""Map ERR accession -> (assay, condition, replicate) from the E-MTAB-6938 SDRF."""
import pandas as pd

BASE = "/scratch/grp/msc_appbio/RiboYeast_G12"
SDRF = f"{BASE}/E-MTAB-6938.sdrf.txt"
OUT  = f"{BASE}/intermediate/metadata_map.tsv"

df = pd.read_csv(SDRF, sep="\t")

need = ["Source Name", "Comment[ENA_RUN]",
        "Characteristics[protocol]", "Characteristics[fraction]"]
missing = [c for c in need if c not in df.columns]
if missing:
    raise SystemExit(f"missing columns: {missing}")

m = df[need].copy()
m.columns = ["source", "err", "assay_raw", "fraction"]

m["condition"]    = m["source"].str.extract(r"(normal|depleted)")
m["condition_mM"] = m["condition"].map({"normal": "0 mM", "depleted": "0.5 mM"})
m["rep"]          = m["source"].str.extract(r"(rep[0-9])")
m["assay"]        = m["assay_raw"].map({"Ribo-Seq": "Ribo", "RNA-Seq": "RNA"})

#checking
assert len(m) == 8,               f"expected 8 samples, got {len(m)}"
assert m["err"].str.startswith("ERR").all(), "non-ERR accession present"
assert m["assay"].notna().all(),  "unknown assay label"
assert m["condition"].notna().all(), "unknown condition"
assert m["rep"].notna().all(),    "unknown replicate"

m = (m[["err", "source", "assay", "condition", "condition_mM", "rep", "fraction"]]
       .sort_values(["assay", "condition", "rep"])
       .reset_index(drop=True))

m.to_csv(OUT, sep="\t", index=False)
print(f"wrote {OUT} ({len(m)} rows)\n")
print(m.to_string(index=False))
