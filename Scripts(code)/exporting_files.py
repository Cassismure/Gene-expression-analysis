import pandas as pd
from loading_data import load_data

counts, meta = load_data()

annot = pd.read_csv("data/Human.GRCh38.p13.annot.tsv.gz", sep="\t", index_col=0)

if "Symbol" not in annot.columns:
    print("No 'Symbol' column. Columns are:", annot.columns.tolist())
    raise SystemExit

# attach gene names, matching on gene ID
counts_named = counts.join(annot[["Symbol"]])

cols = ["Symbol"] + [c for c in counts_named.columns if c != "Symbol"]
counts_named = counts_named[cols]

print("Genes with no name:", counts_named["Symbol"].isna().sum())
print(counts_named.iloc[:5, :4])

counts_named.to_csv("data/raw_counts_named.csv")
meta[["title", "Condition", "characteristics_ch1.4"]].to_csv("data/sample_info.csv")
print("Saved raw_counts_named.csv and sample_info.csv")