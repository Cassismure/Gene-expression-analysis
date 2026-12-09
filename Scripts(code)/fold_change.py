import numpy as np
import pandas as pd
from loading_data import load_data

counts, meta = load_data()

#Normalize using CPM
lib_size = counts.sum(axis=0)      # total reads in each sample
cpm = counts / lib_size * 1e6  #the normalization

#Filter (keep  the genes with CPM > 1 in at least 50 samples)
keep = (cpm > 1).sum(axis=1) >= 50
cpm = cpm[keep]
print(f"Keeping {keep.sum()} of {len(keep)} genes")

#Log transform
log_cpm = np.log2(cpm + 1)  # +1 avoids log2(0)

#Actual fold change AD vs control
ad  = meta.index[meta["Condition"] == "AD"]
con = meta.index[meta["Condition"] == "CON"]

results = pd.DataFrame({
    "mean_AD":  log_cpm[ad].mean(axis=1),
    "mean_CON": log_cpm[con].mean(axis=1),
})
results["log2FC"] = results["mean_AD"] - results["mean_CON"]

print(results["log2FC"].describe())
print(results.sort_values("log2FC").head())  # genes that are most down in AD
print(results.sort_values("log2FC").tail())  # most up in AD