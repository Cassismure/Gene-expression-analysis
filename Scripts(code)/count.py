import pandas as pd

counts = pd.read_csv("data/GSE125583_raw_counts_GRCh38.p13_NCBI.tsv.gz", sep="\t", index_col=0)
meta = pd.read_csv("data/meta.csv", index_col=False)

#print(counts.shape)   # (genes, samples)
#print(counts.head())
#print(meta.head())

#-----------
#print(meta.shape)
#print(repr(counts.columns[0]), repr(meta["geo_accession"].iloc[0]))
#print("matching IDs:", len(set(counts.columns) & set(meta["geo_accession"])))

meta = meta.set_index("geo_accession")
meta = meta.loc[counts.columns]
#print((meta.index == counts.columns).all())

meta["Condition"] = meta["title"].str.split().str[0]
#print(meta["Condition"].value_counts())
#print(meta["characteristics_ch1.4"].value_counts())

#print(counts.isna().sum().sum())          # missing values in counts
#print(counts.index.duplicated().sum())       # duplicate gene IDs
#print(meta.index.duplicated().sum())       # duplicate samples
#print((counts.sum(axis=0)).describe())    # total reads per sample

print(pd.crosstab(meta["Condition"], meta["characteristics_ch1.4"])) #checking condition against gender

