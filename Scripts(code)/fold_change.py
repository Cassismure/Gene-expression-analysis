import numpy as np
import pandas as pd
from loading_data import load_data
from scipy import stats
from statsmodels.stats.multitest import multipletests
import matplotlib.pyplot as plt
import os

counts, meta = load_data()

#Normalize using CPM
lib_size = counts.sum(axis=0)      # total reads in each sample
cpm = counts / lib_size * 1e6  #the normalization

#Filter (keep  the genes with CPM > 1 in at least 50 samples)
keep = (cpm > 1).sum(axis=1) >= 50
cpm = cpm[keep]
print(f"Keeping {keep.sum()} of {len(keep)} genes")

#Log transform part
log_cpm = np.log2(cpm + 1)  # +1 avoids log2(0)

#Actual fold change AD vs control
ad  = meta.index[meta["Condition"] == "AD"]
con = meta.index[meta["Condition"] == "CON"]

results = pd.DataFrame({
    "mean_AD":  log_cpm[ad].mean(axis=1),
    "mean_CON": log_cpm[con].mean(axis=1),
})
results["log2FC"] = results["mean_AD"] - results["mean_CON"]

annot = pd.read_csv("data/Human.GRCh38.p13.annot.tsv.gz", sep="\t", index_col=0)

# for male female comparision
def differential(log_cpm, group_a, group_b):
    t, p = stats.ttest_ind(log_cpm[group_a].values, log_cpm[group_b].values,
                           axis=1, equal_var=False)
    res = pd.DataFrame({
        "mean_A": log_cpm[group_a].mean(axis=1),
        "mean_B": log_cpm[group_b].mean(axis=1),
    })
    res["log2FC"] = res["mean_A"] - res["mean_B"]
    res["p_value"] = p
    res["adj_p"] = multipletests(p, method="fdr_bh")[1]
    res.insert(0, "Symbol", annot["Symbol"].reindex(res.index))
    return res

if "Symbol" not in annot.columns:    #adding gene name/ symbol
    print("No 'Symbol' column. Columns are:", annot.columns.tolist())
    raise SystemExit

results.insert(0, "Symbol", annot["Symbol"].reindex(results.index))
print("Genes with no name:", results["Symbol"].isna().sum())

print(results["log2FC"].describe())
print(results.sort_values("log2FC").head())  # genes that are most down in AD
print(results.sort_values("log2FC").tail())  # most up in AD


#t test
t, p = stats.ttest_ind(log_cpm[ad].values, log_cpm[con].values, axis=1, equal_var=False)
results["p_value"] = p
results["adj_p"] = multipletests(p, method="fdr_bh")[1]

print("Genes with raw p < 0.05:", (results["p_value"] < 0.05).sum())
print("Genes with adjusted p < 0.05:", (results["adj_p"] < 0.05).sum())
print(results.sort_values("adj_p").head(10))

# male, femalee
male   = meta.index[meta["characteristics_ch1.4"] == "Sex: M"]
female = meta.index[meta["characteristics_ch1.4"] == "Sex: F"]

sex_res = differential(log_cpm, male, female) # positive log2FC = higher in males
print(len(male), len(female))
print((sex_res["adj_p"] < 0.05).sum())
print(sex_res.sort_values("adj_p").head(10))

#extra, for healty checks btwn male and female
# sex difference among healthy controls only
male_con   = meta.index[(meta["characteristics_ch1.4"] == "Sex: M") & (meta["Condition"] == "CON")]
female_con = meta.index[(meta["characteristics_ch1.4"] == "Sex: F") & (meta["Condition"] == "CON")]

print(pd.crosstab(meta["Condition"], meta["characteristics_ch1.4"]))


# volcano plot
def volcano(res, title, filename, fc_cut=0.5, p_cut=0.05):
    os.makedirs("charts", exist_ok=True)
    y = -np.log10(res["adj_p"])
    sig = (res["adj_p"] < p_cut) & (res["log2FC"].abs() > fc_cut)

    plt.figure(figsize=(8, 6))
    plt.scatter(res["log2FC"], y, s=5, color="lightgrey")
    plt.scatter(res.loc[sig, "log2FC"], y[sig], s=8, color="crimson")
    plt.axvline(fc_cut, linestyle="--", color="black", linewidth=0.5)
    plt.axvline(-fc_cut, linestyle="--", color="black", linewidth=0.5)
    plt.axhline(-np.log10(p_cut), linestyle="--", color="black", linewidth=0.5)
    plt.xlabel("log2 fold change")
    plt.ylabel("-log10 adjusted p-value")
    plt.title(title)
    plt.tight_layout()
    plt.savefig(f"charts/{filename}", dpi=150)
    plt.close()

    print(f"{title}: {sig.sum()} significant (up {(sig & (res['log2FC'] > 0)).sum()}, "
          f"down {(sig & (res['log2FC'] < 0)).sum()})")

volcano(results, "AD vs control", "volcano_AD_vs_CON.png")
volcano(sex_res, "Male vs female", "volcano_male_vs_female.png")

os.makedirs("results", exist_ok=True)
results.sort_values("adj_p").to_csv("results/d_results.csv")