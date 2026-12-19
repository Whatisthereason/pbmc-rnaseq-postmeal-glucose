"""Monocyte / lymphocyte table from the CIBERSORT fractions: one row per person, all CIBERSORT
columns plus monocytes_frac, lymphocytes_sum (the 12 lymphocyte columns), ratio_mono_lymph and its log."""
import re

import numpy as np
import pandas as pd

from lib.rule import load


def mono_lymph(c, monocytes_name, lymph_regex, n_lymph):
    cs = [x for x in c.columns if x.endswith("_CIBERSORT")]
    nm = lambda x: re.sub(r"[^a-z0-9]+", "", x[:-len("_CIBERSORT")].lower())
    mo = [x for x in cs if nm(x) == monocytes_name]
    ly = [x for x in cs if re.match(lymph_regex, nm(x))]
    assert len(mo) == 1 and len(ly) == n_lymph
    o = c.copy()
    o["monocytes_frac"] = o[mo[0]].astype(float)
    o["lymphocytes_sum"] = o[ly].astype(float).sum(axis=1)
    o["ratio_mono_lymph"] = o["monocytes_frac"] / o["lymphocytes_sum"]
    o["log_ratio_mono_lymph"] = np.log(o["ratio_mono_lymph"])
    return o, cs, mo, ly


if __name__ == "__main__":
    rule = load()
    p = rule.params
    c = pd.read_csv(rule.input.cibersort, dtype={"participant_id": str}, float_precision="round_trip")
    o, cs, mo, ly = mono_lymph(c, p.monocytes_name, p.lymph_name_regex, p.n_lymph_columns)
    o.to_csv(rule.output.table, index=False)
    k = pd.read_csv(rule.output.table, dtype={"participant_id": str}, float_precision="round_trip")
    print(k.shape, "ids", k.participant_id.nunique())
    print("last cols:", list(k.columns[-5:]))
    print("ratio q0,5,50,95,100%:", k.ratio_mono_lymph.quantile([0, .05, .5, .95, 1]).round(4).tolist(), "mean %.4f" % k.ratio_mono_lymph.mean())
    print("max|ratio-exp(log)|: %.2e" % (k.ratio_mono_lymph - np.exp(k.log_ratio_mono_lymph)).abs().max(),
          "| max|ratio-recomputed|: %.2e" % (k.ratio_mono_lymph - c[mo[0]].astype(float).values / c[ly].astype(float).sum(axis=1).values).abs().max())
    print("22 fractions row-sum min/max:", round(float(k[cs[:22]].sum(axis=1).min()), 6), round(float(k[cs[:22]].sum(axis=1).max()), 6),
          "| NaN:", int(k.isna().sum().sum()), "| ids equal to input:", bool((k.participant_id.values == c.participant_id.values).all()))
