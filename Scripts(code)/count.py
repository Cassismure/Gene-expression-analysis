import pandas as pd

counts = pd.read_csv("data/GSE125583_raw_counts_GRCh38.p13_NCBI.tsv.gz", sep="\t", index_col=0)
meta = pd.read_csv("data/meta.csv")

print(counts.shape)   # (genes, samples)
print(counts.head())
print(meta.head())