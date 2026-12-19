# Checks of the IOBR deconvolution, all kept people.
# The four checks and the choice rule were fixed on 2026-11-19, before the IOBR run:
#   1. (removed 2026-12-17: IOBR's CIBERSORT against our own nu-SVR, which is no longer part of the pipeline)
#   2. Each method against the MEASURED monocyte share of mononuclear cells (blood test within the window),
#      within each cDNA-library chemistry. Earlier methods reached rho 0.24-0.30; the limit is the reference measurement.
#   3. Known immunology, tests of stage cells_age_sex: CD8 T down with age, naive CD4 T down with age and higher in
#      women, NK up with age and lower in women. A method is scored on the tests it has cell types for.
#      PASS: at most max_not_expected scored test not on the expected side (95 % CI), none on the opposite side,
#      and the signs agree in both chemistries.
#   4. Chemistry leak: Cohen's d, TDE1 minus Nextera, of the monocyte quantity in the people with a measured count.
#   Choice rule: composition covariates come from the method that passes 3, has a plausible PBMC scale
#   and the smallest leak; ties go to CIBERSORT.
# Methods give fractions or scores (config iobr_methods). For fractions the monocyte quantity is
# monocytes / (monocytes + T + B + NK), as measured; for scores it is the monocyte score itself.
# timer, estimate, ips and xCell were dropped from the pipeline (2026-12-17).
# Outputs: columns (all column names of the five tables, text), stats (every printed statistic).
import re

import numpy as np
import pandas as pd

from lib.composition_stats import d_ci, read_table, rin_ols, spearman_ci, write_stats
from lib.rule import load

rule = load()
inp, par = rule.input, rule.params
METHODS = {m: (v.kind, vars(v.groups)) for m, v in vars(par.iobr_methods).items()}
rows = []


def rho_text(x, y, check, method, quantity, subset):
    r, lo, hi, n = spearman_ci(x, y)
    rows.append(dict(check=check, method=method, quantity=quantity, subset=subset, statistic="spearman_rho",
                     value=r, ci_lo=lo, ci_hi=hi, n=n))
    return f"{r:+.2f} [{lo:+.2f},{hi:+.2f}]"


def d_text(a, b, method):
    d, lo, hi = d_ci(a, b, par.n_boot, par.seed)
    rows.append(dict(check=4, method=method, quantity="monocyte quantity", subset="TDE1 - Nextera", statistic="cohen_d",
                     value=d, ci_lo=lo, ci_hi=hi, n=len(a), n2=len(b)))
    return f"{d:+.2f} [{lo:+.2f},{hi:+.2f}]"


def brief(cols):
    """Column names for printing: all of them when few, otherwise the count with the first and the last."""
    return str(cols) if len(cols) <= 3 else f"{len(cols)} columns ({cols[0]} ... {cols[-1]})"


def fit(d, y):
    """Model of stage cells_age_sex: rank-inverse-normal(y) ~ age/10 + female + BMI/5 + batch."""
    return rin_ols(d, y, "age10 + female + bmi5 + C(batch)", ["age10", "female"])[0]


# ---- people and covariates, as in stage cells_age_sex ----
keep = read_table(inp.keep, ["participant_id", "keep"])["keep"]
P = read_table(inp.analysable, ["participant_id", "age", "recorded_sex", "batch"]).loc[keep.index[keep], ["age", "recorded_sex", "batch"]].copy()
P = P.join(read_table(inp.anthro, ["participant_id", par.bmi_field])[par.bmi_field].rename("bmi"))
P["batch"] = P["batch"].astype(str)
P["chemistry"] = np.where(P["batch"] >= par.tde1_first_batch, "TDE1", "Nextera")
P["female"] = (P["recorded_sex"] == "Female").astype(float)
P["age10"], P["bmi5"] = P["age"] / 10, P["bmi"] / 5
cbc = read_table(inp.blood_counts, ["participant_id", "mono_share"])["mono_share"].rename("measured")
print("people:", len(P), P["chemistry"].value_counts().to_dict(), "| with a measured monocyte share:", int(cbc.index.isin(P.index).sum()))

# ---- the five tables ----
tables, names = {}, []
for m in par.iobr_tables:
    t = read_table(getattr(inp, m), ["participant_id"])
    suffix = "_" + t.columns[0].rsplit("_", 1)[1]                           # e.g. "_CIBERSORT"
    assert all(c.endswith(suffix) for c in t.columns), f"{m}: columns do not share the suffix {suffix}"
    t.columns = [c[:len(c) - len(suffix)] for c in t.columns]
    tables[m] = t.reindex(P.index)
    names.append(f"{m} ({t.shape[1]} columns, suffix {suffix}): " + ", ".join(t.columns))
    print(f"{m:<14} {t.shape[0]} people x {t.shape[1]} columns | missing values {int(t.isna().sum().sum())} | people of ours not in it {int(tables[m].isna().all(axis=1).sum())}")

# ---- the cell groups of each method ----
groups, used_all = {}, {}
print(f"\ncolumns used per method and group (full lists in {rule.output.columns}):")
for m, (kind, patterns) in METHODS.items():
    g = pd.DataFrame(index=P.index)
    used = {}
    for group, pattern in patterns.items():
        cols = [c for c in tables[m].columns if re.search(pattern, c)]
        used[group] = cols
        g[group] = tables[m][cols].sum(axis=1, min_count=1) if cols else np.nan
    if kind == "fraction":
        g["monocyte quantity"] = g["monocytes"] / g[["monocytes", "T", "B", "NK"]].sum(axis=1)
        scale = f"medians: monocytes {g['monocytes'].median():.3f}, T {g['T'].median():.3f}, B {g['B'].median():.3f}, NK {g['NK'].median():.3f}; monocyte share {g['monocyte quantity'].median():.3f}"
        rows += [dict(check="scale", method=m, quantity=c, subset="all kept", statistic="median", value=g[c].median())
                 for c in ["monocytes", "T", "B", "NK", "monocyte quantity"]]
    else:
        g["monocyte quantity"] = g["monocytes"]
        scale = "scores, no common scale"
    groups[m], used_all[m] = g, used
    print(f"   {m} ({kind}): " + "; ".join(f"{k}: {brief(v)}" for k, v in used.items()))
    print(f"      {scale}")
print(f"   measured monocyte share, median by chemistry: {cbc.to_frame().join(P['chemistry'], how='inner').groupby('chemistry')['measured'].median().round(3).to_dict()}")
# the columns file is written once, here: the studies/ network disk does not support appending (Errno 95, 2026-12-17)
with open(rule.output.columns, "w") as f:
    f.write("\n".join(names) + "\n")
    f.write("\n".join(f"{m} uses {k}: {', '.join(v)}" for m, u in used_all.items() for k, v in u.items()) + "\n")

# ---- 2 and 4: against the measured monocyte share, in the people who have one ----
print("\n2. Spearman with the measured monocyte share, within chemistry [95 % CI]   |   4. chemistry leak, Cohen's d TDE1 - Nextera [95 % CI]")
M = P[["chemistry"]].join(cbc, how="inner").dropna()
a, b = M.loc[M["chemistry"] == "Nextera", "measured"], M.loc[M["chemistry"] == "TDE1", "measured"]
print(f"   {'measured':<14} n = {len(a)} Nextera, {len(b)} TDE1{'':<32} |   d = {d_text(a, b, 'measured')}")
for m, g in groups.items():
    D = M.join(g["monocyte quantity"].rename("est"), how="inner").dropna()
    parts = [f"{ch} {rho_text(d['measured'], d['est'], 2, m, 'monocyte quantity', ch)}" for ch, d in D.groupby("chemistry")]
    a, b = D.loc[D["chemistry"] == "Nextera", "est"], D.loc[D["chemistry"] == "TDE1", "est"]
    print(f"   {m:<14} " + "  ".join(parts) + f"   |   d = {d_text(a, b, m)}")

# ---- 3. known immunology ----
print("\n3. age and sex tests: effect in SD (per 10 y of age; women minus men), pooled over both chemistries.")
print("   Expected: CD8 age -, CD4 naive age -, CD4 naive sex +, NK age +, NK sex -. pass / ns / OPPOSITE by the 95 % CI; ! = sign differs between chemistries")
for m, g in groups.items():
    D = P.join(g, how="inner")
    cells_out, score = [], []
    for cell, term, expect in par.immunology_tests:
        if cell not in g.columns or g[cell].isna().all():
            continue
        b, lo, hi = fit(D, cell)[term]
        per = [fit(d, cell)[term][0] for _, d in D.groupby("chemistry")]
        ok = (hi < 0) if expect == "-" else (lo > 0)
        opposite = (lo > 0) if expect == "-" else (hi < 0)
        same_sign = all(np.sign(x) == (1 if expect == "+" else -1) for x in per)
        score.append((ok, opposite, same_sign))
        cells_out.append(f"{cell} {'age' if term == 'age10' else 'sex'} {b:+.2f} {'pass' if ok else 'OPPOSITE' if opposite else 'ns'}{'' if same_sign else '!'}")
        rows.append(dict(check=3, method=m, quantity=cell, subset="pooled", statistic="coef_" + term, value=b, ci_lo=lo, ci_hi=hi))
        rows += [dict(check=3, method=m, quantity=cell, subset=ch, statistic="coef_" + term, value=x)
                 for ch, x in zip(sorted(D["chemistry"].unique()), per)]
    k, bad = sum(x[0] for x in score), sum(x[1] for x in score)
    verdict = len(score) - k <= par.max_not_expected and bad == 0 and all(x[2] for x in score)
    print(f"   {m:<14}" + " | ".join(cells_out) + f"  -> {'PASS' if verdict else 'FAIL'} ({k} of {len(score)} expected, {bad} opposite)")
    rows += [dict(check=3, method=m, quantity="PASS", statistic="pass", value=float(verdict)),
             dict(check=3, method=m, quantity="PASS", statistic="n_expected_side", value=k, n=len(score)),
             dict(check=3, method=m, quantity="PASS", statistic="n_opposite", value=bad, n=len(score))]
write_stats(rows, rule.output.stats)
print("DONE")
