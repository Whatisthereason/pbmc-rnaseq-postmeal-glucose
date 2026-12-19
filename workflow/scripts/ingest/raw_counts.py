# Raw counts of the analysable people: pick their rows, drop spike-ins, missing = 0. Genes x people.
# Runs in env pheno (needs pheno_utils). The gene filter runs later (module expression).
import numpy as np
import pandas as pd
from pheno_utils import PhenoLoader

from lib.rule import load
from lib.hpp import as_text, read_csv

rule = load()
KEY = rule.params.key
people = read_csv(rule.input.analysable)
assert set(KEY) <= set(people.columns), "analysable table lacks key columns"
print("analysable people:", len(people))

pl = PhenoLoader("rna_seq")
counts = pl.load_bulk_data("full_counts_raw_parquet", pivot="gene")
if "participant_id" in counts.columns:
    counts = counts.set_index(KEY)
print("full matrix:", counts.shape)

# 1. Find our people's rows (key columns as text on both sides: the CSV holds text, HPP may hold numbers)
ids = as_text(counts.index.to_frame(index=False), KEY)
ids["row"] = np.arange(len(ids))
rows = as_text(people[KEY].copy(), KEY).merge(ids, on=KEY, how="left")["row"]
assert rows.notna().all(), "some analysable samples have no counts row"

# 2. Real genes only (no spike-ins); missing values mean zero counts
is_spike = counts.columns.astype(str).str.match(rule.params.spikein_regex)
genes = counts.columns[~is_spike].astype(str)
X = counts.iloc[rows.astype(int).to_numpy(), ~is_spike].to_numpy(dtype=float, na_value=0.0)
del counts
assert (X == np.round(X)).all() and X.max() < 2 ** 31, "counts are not integers that fit int32"
print("people x genes:", X.shape, "| spike-ins removed:", int(is_spike.sum()))

raw = pd.DataFrame(X.T.astype(np.int32), index=pd.Index(genes, name="gene"),
                   columns=people["participant_id"].astype(str))
raw.to_csv(rule.output.raw_counts)
