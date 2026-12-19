# Per xCell cell type: share of zero scores, median, Cohen's d TDE1 minus Nextera, Spearman rho with the CIBERSORT counterpart.
# Inputs: corrected xCell scores of the model cohort, analysable samples (batch), CIBERSORT (IOBR) fractions.
# Output: one row per xCell cell type; no participant id appears in it (checked before writing).
import numpy as np
import pandas as pd
from scipy import stats

from lib.iobr_lm22 import read_cibersort
from lib.rule import load

rule = load()
inp, p = rule.input, rule.params

X = pd.read_csv(inp.xcell, dtype={"participant_id": str}).set_index("participant_id")
assert len(X) == p.n_people and X.index.is_unique and X.shape[1] == 64, f"xCell table: {X.shape}, unique ids {X.index.is_unique}"
an = pd.read_csv(inp.analysable, dtype={"participant_id": str, "batch": str}).set_index("participant_id")
tde = (an.loc[X.index, "batch"].astype(str) >= p.tde1_first_batch).to_numpy()   # batch names are dates, text order = time
cb = read_cibersort(inp.cibersort, inp.lm22_signature)
ids = set(X.index) | set(an.index) | set(cb.index)
cb = cb.loc[X.index]
ref = {"Monocytes": cb["Monocytes"], "CD8+ T-cells": cb["T cells CD8"], "NK cells": cb["NK cells resting"] + cb["NK cells activated"]}


def d(a, b):
    """Cohen's d of b minus a, pooled SD."""
    return (b.mean() - a.mean()) / np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))


t = pd.DataFrame({"xcell_type": X.columns, "n": len(X), "n_nextera": int((~tde).sum()), "n_tde1": int(tde.sum()),
    "zero_pct": [100 * (X[c] == 0).mean() for c in X], "median": [X[c].median() for c in X],
    "d_tde1_minus_nextera": [d(X[c].to_numpy()[~tde], X[c].to_numpy()[tde]) for c in X],
    "cibersort_counterpart": [{"Monocytes": "Monocytes", "CD8+ T-cells": "T cells CD8", "NK cells": "NK resting + NK activated"}.get(c, "") for c in X],
    "spearman_with_cibersort": [stats.spearmanr(X[c], ref[c])[0] if c in ref else np.nan for c in X]})

# Ids equal to a header or a number of the table, or contained in a text cell
text = [str(c) for c in t.columns] + [str(v) for c in t.select_dtypes(exclude="number") for v in t[c]]
hits = ids & {str(v) for v in t.select_dtypes("number").to_numpy().ravel()}
hits |= {i for i in ids for s in text if i in s}
assert not hits, f"{len(hits)} participant id(s) in the output, nothing written"
t.to_csv(rule.output.table, index=False, float_format="%.6g")
print(len(t), "rows | Nextera", int((~tde).sum()), "TDE1", int(tde.sum()))
