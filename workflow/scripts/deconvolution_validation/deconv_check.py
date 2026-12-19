# Checks of the two deconvolutions, ABIS and CIBERSORT (IOBR; LM22 signature).
# Cell types are summed into groups (cell_groups) so CIBERSORT (IOBR) and ABIS can be compared.
# 1. Do the estimates differ between library-preparation periods? (The measured blood counts do
#    not, stage blood_counts, so a difference here is a technical effect leaking into the estimates.)
# 2. Do ABIS and CIBERSORT (IOBR) agree, person by person, within each period?
# 3. Do they agree with the measured monocyte share of mononuclear cells?
# 4. In the SAME people with a measured count: period difference as a standardised effect
#    (Cohen's d, TDE1 minus Nextera, bootstrap 95 % CI), measured vs ABIS vs CIBERSORT (IOBR). Spearman rho with a Fisher-z 95 % CI.
# Output: deconv_check (every printed statistic, full precision).
import re

import numpy as np
import pandas as pd
from scipy import stats

from lib.composition_stats import d_ci, read_table, spearman_ci, write_stats
from lib.iobr_lm22 import read_cibersort
from lib.rule import load

rule = load()
inp, par = rule.input, rule.params
groups = vars(par.cell_groups)
rows = []


def rho_text(x, y, check, method, quantity, subset):
    r, lo, hi, n = spearman_ci(x, y)
    rows.append(dict(check=check, method=method, quantity=quantity, subset=subset, statistic="spearman_rho",
                     value=r, ci_lo=lo, ci_hi=hi, n=n))
    return f"{r:+.2f} [{lo:+.2f}, {hi:+.2f}] (n={n})"


def grouped(df):
    out = pd.DataFrame(index=df.index)
    for group, pattern in groups.items():
        cols = [c for c in df.columns if re.search(pattern, c)]
        out[group] = df[cols].sum(axis=1) if cols else np.nan
    pbmc = out[["monocytes", "NK", "B", "T"]].sum(axis=1)
    out["mono_share"] = out["monocytes"] / pbmc
    return out


keep = read_table(inp.keep, ["participant_id", "keep"])["keep"]
kept = keep.index[keep]
people = read_table(inp.analysable, ["participant_id", "batch"])
period = pd.Series(np.where(people.loc[kept, "batch"].astype(str) >= par.tde1_first_batch, "TDE1", "Nextera"),
                   index=kept, name="period")
est = {}
for name, df in [("abis", read_table(inp.abis, ["participant_id"])), ("cibersort", read_cibersort(inp.cibersort, inp.lm22_signature))]:
    est[name] = grouped(df.drop(columns=[c for c in ["fit_r", "fit_rmse"] if c in df]))
    print(f"{name}: cell types per group:",
          {g: sum(bool(re.search(p, c)) for c in df.columns) for g, p in groups.items()})

print("\n1. medians by period (Mann-Whitney p)")
for name, g in est.items():
    g = g.join(period)
    for col in ["monocytes", "T", "NK", "B", "neutrophils", "mono_share"]:
        a, b = g.loc[g["period"] == "Nextera", col].dropna(), g.loc[g["period"] == "TDE1", col].dropna()
        if len(a) and len(b):
            p = stats.mannwhitneyu(a, b).pvalue
            print(f"  {name:<9} {col:<12} Nextera {a.median():8.3f}  TDE1 {b.median():8.3f}  p {p:.2g}")
            rows += [dict(check=1, method=name, quantity=col, subset="Nextera", statistic="median", value=a.median(), n=len(a)),
                     dict(check=1, method=name, quantity=col, subset="TDE1", statistic="median", value=b.median(), n=len(b)),
                     dict(check=1, method=name, quantity=col, subset="Nextera vs TDE1", statistic="mannwhitney_p",
                          value=p, n=len(a), n2=len(b))]

print("\n2. ABIS vs CIBERSORT (IOBR), Spearman rho within period")
both = est["abis"].join(est["cibersort"], lsuffix="_abis", rsuffix="_cibersort", how="inner").join(period)
for col in ["monocytes", "T", "NK", "B", "mono_share"]:
    out = []
    for per in ["Nextera", "TDE1"]:
        s = both[both["period"] == per][[col + "_abis", col + "_cibersort"]].dropna()
        out.append(f"{per} {rho_text(s.iloc[:, 0], s.iloc[:, 1], 2, 'abis vs cibersort', col, per)}")
    print(f"  {col:<12} " + "   ".join(out))

print("\n3. measured monocyte share vs estimated, Spearman rho within period")
cbc = read_table(inp.blood_counts, ["participant_id", "mono_share", "period"])
for name, g in est.items():
    d = cbc[["mono_share", "period"]].join(g["mono_share"].rename("est"), how="inner")
    out = []
    for per in ["Nextera", "TDE1"]:
        s = d[d["period"] == per].dropna()
        out.append(f"{per} {rho_text(s['mono_share'], s['est'], 3, name + ' vs measured', 'mono_share', per)}")
    print(f"  {name:<9} " + "   ".join(out))

print(f"\n4. same people (measured count within {par.cbc_window_days} d): period effect, Cohen's d TDE1 - Nextera [95 % CI]")
same = cbc[["mono_share", "period"]].rename(columns={"mono_share": "measured"})
for name, g in est.items():
    same = same.join(g["mono_share"].rename(name), how="inner")
same = same.dropna()
for col in ["measured", "abis", "cibersort"]:
    a, b = same.loc[same["period"] == "Nextera", col], same.loc[same["period"] == "TDE1", col]
    d, lo, hi = d_ci(a, b, par.n_boot, par.seed, as_series=True)
    print(f"  {col:<9} monocyte share  d = {d:+.2f} [{lo:+.2f}, {hi:+.2f}]   (n = {len(a)} / {len(b)})")
    rows.append(dict(check=4, method=col, quantity="mono_share", subset="TDE1 - Nextera", statistic="cohen_d",
                     value=d, ci_lo=lo, ci_hi=hi, n=len(a), n2=len(b)))
write_stats(rows, rule.output.stats)
