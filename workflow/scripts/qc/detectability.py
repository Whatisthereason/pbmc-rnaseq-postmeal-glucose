# Can we measure our genes? Median raw count and share of zeros of each purity and biology gene.
# robust: median >= robust_median; low: median >= 1 and at most half the people have zero; otherwise sparse.
import numpy as np
import pandas as pd

from lib.rule import load
from lib.hpp import read_csv

rule = load()
genes = rule.params.purity_genes + rule.params.biology_genes
counts = read_csv(rule.input.panel_counts)
missing_genes = [g for g in genes if g not in counts.columns]
raw = counts.reindex(columns=genes).fillna(0).astype(float)   # genes not in the data = 0

det = pd.DataFrame({"median_count": raw[genes].median(),
                    "pct_zero": (raw[genes] == 0).mean() * 100}).rename_axis("gene").reset_index()
det["category"] = np.select(
    [det["median_count"] >= rule.params.robust_median,
     (det["median_count"] >= 1) & (det["pct_zero"] <= 50)],
    ["robust", "low"], "sparse")
det.loc[det["gene"].isin(missing_genes), "category"] = "not in data"
print(det.to_string(index=False))
det.to_csv(rule.output.detectability, index=False)
