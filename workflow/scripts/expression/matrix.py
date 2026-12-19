# Gene count matrix of the analysable people.
# Drops genes that are almost never expressed: a gene is kept if at least min_fraction of people
# have >= min_count counts.
import numpy as np
import pandas as pd

from lib.rule import load

rule = load()
p = rule.params
raw = pd.read_csv(rule.input.raw_counts, index_col="gene", dtype={"gene": str})   # genes x people
people = pd.read_csv(rule.input.analysable, dtype={"participant_id": str})
assert list(raw.columns) == people["participant_id"].tolist(), "people out of order"
assert all(raw.dtypes.map(pd.api.types.is_integer_dtype)), "raw counts are not integers"
genes = raw.index.rename(None)
X = raw.to_numpy(dtype=float).T                 # people x genes
del raw
print("people x genes:", X.shape)

keep = (X >= p.min_count).mean(axis=0) >= p.min_fraction
print(f"genes kept: {keep.sum()} of {len(keep)} "
      f"(>= {p.min_count} counts in >= {p.min_fraction:.0%} of people)")
for g in vars(p.marker_genes).values():
    print(f"  marker {g}: {'kept' if g in set(genes[keep]) else 'NOT kept / not found'}")

matrix = pd.DataFrame(X[:, keep].astype(np.int32), index=people["participant_id"], columns=genes[keep])
matrix.to_csv(rule.output.counts)
print("saved counts", matrix.shape)
