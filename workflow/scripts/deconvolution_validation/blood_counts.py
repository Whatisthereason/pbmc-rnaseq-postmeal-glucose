# Measured blood counts near the RNA blood draw; do they differ between the two library-preparation
# periods (Nextera before 2023-05, TDE1 after)?
# For each kept person: the uploaded test nearest to the RNA blood draw that has both lymphocyte % and
# monocyte %, within cbc_window_days. PBMC contain lymphocytes and monocytes but no neutrophils, so the
# comparable quantity is the monocyte share of mononuclear cells:
#   mono_share = monocytes % / (monocytes % + lymphocytes %)
# 1. If mono_share does not differ between periods while RNA PC1 does, the PC1 step is technical.
# 2. Within each period, RNA marker scores should correlate with the measured counts.
# Output: blood_counts (per kept person with a test in the window). Prints summaries.
import numpy as np
import pandas as pd
from scipy import stats

from lib.composition_stats import read_table
from lib.rule import load

rule = load()
inp, par = rule.input, rule.params
LYM, MONO, NEU = par.lymphocytes_pct, par.monocytes_pct, par.neutrophils_pct

people = read_table(inp.analysable, ["participant_id", "collection_timestamp", "batch"])
keep = read_table(inp.keep, ["participant_id", "keep"])["keep"]
kept = keep.index[keep]
stamp = people.loc[kept, "collection_timestamp"]
# in CSV an aware timestamp keeps its UTC offset, which differs in summer and winter: parse through UTC
aware = stamp.astype(str).str.contains(r"(?:[+-]\d\d:?\d\d|Z)$").any()
ts = pd.to_datetime(stamp, utc=aware)
if ts.dt.tz is not None:
    ts = ts.dt.tz_convert(par.timezone).dt.tz_localize(None)
draw = ts.dt.normalize().rename("draw_date")
period = np.where(people.loc[kept, "batch"].astype(str) >= par.tde1_first_batch, "TDE1", "Nextera")
period = pd.Series(period, index=kept, name="period")

# 1. Nearest test with a white-cell differential, within the window
bt = read_table(inp.blood_tests, ["participant_id", "collection_date", LYM, MONO, NEU], index=None,
                parse_dates=["collection_date"])
bt = bt[bt["participant_id"].isin(kept) & bt[LYM].notna() & bt[MONO].notna()].copy()
bt = bt.join(draw, on="participant_id")
bt["days"] = (bt["collection_date"] - bt["draw_date"]).dt.days
bt["abs_days"] = bt["days"].abs()
print("kept people:", len(kept), "| with any differential:", bt["participant_id"].nunique())
near = bt.sort_values("abs_days").drop_duplicates("participant_id").set_index("participant_id")
print("nearest test, |days| from RNA draw: median", int(near["abs_days"].median()),
      "| within", par.cbc_window_days, "d:", int((near["abs_days"] <= par.cbc_window_days).sum()),
      "| within", par.cbc_wide_days, "d:", int((near["abs_days"] <= par.cbc_wide_days).sum()))
cbc = near[near["abs_days"] <= par.cbc_window_days].copy()
cbc["mono_share"] = cbc[MONO] / (cbc[MONO] + cbc[LYM])
cbc = cbc.join(period)
print("tests before / after the draw:", int((cbc["days"] < 0).sum()), "/", int((cbc["days"] >= 0).sum()))

# 2. Measured counts by period
cols = {LYM: "lymphocytes %", MONO: "monocytes %", NEU: "neutrophils %", "mono_share": "monocyte share of PBMC"}
print("\nmedians by period (Mann-Whitney p):")
for c, name in cols.items():
    a, b = cbc.loc[cbc["period"] == "Nextera", c].dropna(), cbc.loc[cbc["period"] == "TDE1", c].dropna()
    p = stats.mannwhitneyu(a, b).pvalue if len(a) and len(b) else np.nan
    print(f"  {name:<24} Nextera {a.median():6.2f} (n={len(a)})  TDE1 {b.median():6.2f} (n={len(b)})  p {p:.2g}")
pcs = read_table(inp.pcs_kept, ["participant_id", "PC1"])
pc1 = pcs["PC1"].reindex(kept)
print(f"  {'RNA PC1 (all kept)':<24} Nextera {pc1[period == 'Nextera'].median():6.2f}  TDE1 {pc1[period == 'TDE1'].median():6.2f}")

# 3. RNA marker scores (mean z-score of log2 normalised counts; same formula as the batch check)
counts = read_table(inp.counts, ["participant_id"])
counts = counts.loc[counts.index.isin(kept)]
sf = read_table(inp.size_factors_kept, ["participant_id", "size_factor"])["size_factor"]
scores = pd.DataFrame(index=counts.index)
for cell, genes in vars(par.cell_score_genes).items():
    have = [g for g in genes if g in counts.columns]
    if have:
        x = np.log2(counts[have].div(sf.loc[counts.index], axis=0) + 1)
        scores[cell] = ((x - x.mean()) / x.std()).mean(axis=1)
d = cbc.join(scores, how="inner")
pairs = [("mono_share", "monocytes"), (MONO, "monocytes"), (LYM, "T cells"), (LYM, "NK cells"),
         (LYM, "B cells"), (NEU, "monocytes")]
print("\nSpearman rho, measured count vs RNA score, within each period (n):")
for m, r in pairs:
    if r not in d:
        continue
    out = []
    for per in ["Nextera", "TDE1"]:
        s = d[d["period"] == per][[m, r]].dropna()
        rho = stats.spearmanr(s[m], s[r])[0] if len(s) > par.min_n_spearman else np.nan
        out.append(f"{per} {rho:+.2f} (n={len(s)})")
    print(f"  {cols.get(m, m):<24} vs {r:<10} " + "   ".join(out))

out = cbc[["days", LYM, MONO, NEU, "mono_share", "period"]].reset_index()
out.to_csv(rule.output.blood_counts, index=False)
print(f"saved {rule.output.blood_counts}  {out.shape}")
