import warnings
import pandas as pd

warnings.filterwarnings("ignore", category=pd.errors.ParserWarning)

def load_data():
    counts = pd.read_csv("data/GSE125583_raw_counts_GRCh38.p13_NCBI.tsv.gz", sep="\t", index_col=0)
    meta = pd.read_csv("data/meta.csv", index_col=False)

    meta = meta.set_index("geo_accession")
    meta = meta.loc[counts.columns]
    assert (meta.index == counts.columns).all()

    meta["Condition"] = meta["title"].str.split().str[0]
    return counts, meta