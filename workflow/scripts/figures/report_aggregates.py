# Aggregate tables behind the report figures: box-plot statistics, decile means, agreement matrix, PCA histograms, mean curve.
# Inputs: kept people, analysable samples, CIBERSORT (IOBR) and ABIS fractions, blood counts, PCs, model table.
# Outputs: one CSV per table; no participant id appears in any of them (checked before writing).
import re

import numpy as np
import pandas as pd
from scipy import stats

from lib.iobr_lm22 import read_cibersort
from lib.rule import load

rule = load()
inp, out, F = rule.input, rule.output, rule.params
CHEMS = ["Nextera", "TDE1"]
AG = F.age_group_cut
ids = set()   # every participant id read, for the check before writing


def rd(path):
    t = pd.read_csv(path, dtype={"participant_id": str, "batch": str}).set_index("participant_id")
    ids.update(t.index)
    return t


k = rd(inp.keep)["keep"]
P = rd(inp.analysable).loc[k.index[k == True], ["age", "recorded_sex", "batch"]]
P["chem"] = np.where(P["batch"] >= F.tde1_first_batch, "TDE1", "Nextera")   # batch names are dates, text order = time
P["sex"] = np.where(P["recorded_sex"] == "Female", "F", "M")                  # missing recorded sex counts as M
P["agegrp"] = np.where(P["age"] < AG, f"<{AG}", f">={AG}")
NOT = re.compile(F.not_cell, re.I)


def cells(E):
    """Cell-type columns only (no fit statistics), people of P only."""
    E = E[[c for c in E.columns if not NOT.search(str(c))]].select_dtypes("number")
    return E.loc[E.index.intersection(P.index)]


def grp(E, pat):
    """Sum of the cell types matching pat, without the excluded ones."""
    return E[[c for c in E.columns if re.search(pat, c) and not re.search(F.group_exclude, c, re.I)]].sum(axis=1)


def bx(v):
    """Box-plot statistics: quartiles and Tukey whiskers (furthest values within 1.5 IQR)."""
    q1, q2, q3 = v.quantile([.25, .5, .75]); i = q3 - q1
    return dict(n=len(v), whisker_lo=v[v >= q1 - 1.5 * i].min(), q25=q1, median=q2, q75=q3, whisker_hi=v[v <= q3 + 1.5 * i].max())


def ix(E, m):
    return P.index[m].intersection(E.index)


L = read_cibersort(inp.cibersort, inp.lm22_signature)
ids.update(L.index)
L, A = cells(L), cells(rd(inp.abis))
R = {}

# Cell types by cDNA library, ordered by median over everyone
for nm, E in [("box_cibersort_by_chem", L), ("box_abis_by_chem", A)]:
    R[nm] = pd.DataFrame([dict(cell=c, chem=ch, **bx(E.loc[ix(E, P["chem"] == ch), c]))
                          for c in E.median().sort_values(ascending=False).index for ch in CHEMS])
groups = vars(F.sex_age_groups)
R["box_cibersort_sex_age"] = pd.DataFrame([dict(group=g, sex=s, age=a, **bx(grp(L, pat).loc[ix(L, (P["sex"] == s) & (P["agegrp"] == a))]))
                                           for g, pat in groups.items() for s in ["F", "M"] for a in [f"<{AG}", f">={AG}"]])

# Estimated vs measured monocyte share, by quantile bin of the measured value
Bc = rd(inp.blood_counts)["mono_share"]
rows = []
for m, E in [("LM22", L), ("ABIS", A)]:
    pt = getattr(F.monocyte_share, m)
    mo, ly = grp(E, pt.monocytes).clip(lower=0), grp(E, pt.lymphocytes).clip(lower=0)   # ABIS scores can be negative
    Dd = P[["chem"]].join(Bc, how="inner").join((mo / (mo + ly)).rename("est"), how="inner").dropna()
    for ch in CHEMS:
        d = Dd[Dd["chem"] == ch].copy()
        d["bin"] = pd.qcut(d["mono_share"], F.n_deciles, labels=False, duplicates="drop")
        g = d.groupby("bin").agg(measured_mean=("mono_share", "mean"), est_mean=("est", "mean"),
                                 est_se=("est", "sem"), n=("est", "size")).reset_index()
        rows.append(g.assign(method=m, chem=ch, rho=stats.spearmanr(d["mono_share"], d["est"])[0], n_chem=len(d)))
R["deciles_mono_share"] = pd.concat(rows)[["method", "chem", "bin", "n", "measured_mean", "est_mean", "est_se", "rho", "n_chem"]]

# Spearman rho of matched CIBERSORT and ABIS groups, mean over the two cDNA libraries
GL, GA = vars(F.agreement_groups.LM22), vars(F.agreement_groups.ABIS)
ii = L.index.intersection(A.index)
M = np.zeros((len(GL), len(GA)))
for ch in CHEMS:
    i = ii.intersection(P.index[P["chem"] == ch])
    for r, pl in enumerate(GL.values()):
        for c, pa in enumerate(GA.values()):
            M[r, c] += stats.spearmanr(grp(L, pl).loc[i], grp(A, pa).loc[i])[0] / 2
R["agreement_rho"] = pd.DataFrame(M, index=[f"CIBERSORT {g}" for g in GL], columns=[f"ABIS {g}" for g in GA]).reset_index()

# PC1 x PC2 histogram on a 12 x 12 grid per library; cells with 1-4 people are shown as -1 (small counts withheld)
pc = rd(inp.pcs)[["PC1", "PC2"]].join(P["chem"], how="inner")
ex = np.linspace(np.floor(pc.PC1.min()), np.ceil(pc.PC1.max()), 13)
ey = np.linspace(np.floor(pc.PC2.min()), np.ceil(pc.PC2.max()), 13)
for ch in CHEMS:
    h = np.histogram2d(pc.loc[pc.chem == ch, "PC1"], pc.loc[pc.chem == ch, "PC2"], [ex, ey])[0].astype(int)
    h[(h > 0) & (h < 5)] = -1
    R[f"pca_hist_{ch}"] = pd.DataFrame(h.T[::-1], index=[f"{a:.1f}..{b:.1f}" for a, b in zip(ey[:-1], ey[1:])][::-1],
                                       columns=[f"{a:.0f}" for a in ex[:-1]]).reset_index()   # rows: PC2 from top, columns: PC1 left edge
R["pca_moments"] = pd.DataFrame([dict(chem=ch, n=len(d), mean_PC1=d.PC1.mean(), mean_PC2=d.PC2.mean(), sd_PC1=d.PC1.std(),
                                      sd_PC2=d.PC2.std(), r=d.PC1.corr(d.PC2)) for ch, d in pc.groupby("chem")])

# Glucose rise over the pre-dinner baseline: mean of person means, 95 % CI over people
mt = pd.read_csv(inp.model_table, dtype={"participant_id": str})
ids.update(mt["participant_id"])
cc = [f"meal_{t // 60:02d}{t % 60:02d}" for t in range(0, 181, 15)]
y = mt[cc].sub(mt["baseline"], axis=0).assign(pid=mt["participant_id"]).groupby("pid").mean()
cr = pd.DataFrame(dict(minute=range(0, 181, 15), mean=y.mean().values, sd=y.std().values, n_people=len(y), n_dinners=len(mt)))
cr["ci_lo"] = cr["mean"] - 1.96 * cr["sd"] / np.sqrt(len(y))
cr["ci_hi"] = 2 * cr["mean"] - cr["ci_lo"]
R["curve_rise"] = cr


def id_hits(t):
    """Ids equal to a header or a number of the table, or contained in a text cell."""
    text = [str(c) for c in t.columns] + [str(v) for c in t.select_dtypes(exclude="number") for v in t[c]]
    hits = ids & {str(v) for v in t.select_dtypes("number").to_numpy().ravel()}
    return hits | {i for i in ids for s in text if i in s}


leaks = {nm: len(id_hits(t)) for nm, t in R.items()}
assert not any(leaks.values()), f"participant ids in outputs, nothing written: {leaks}"
for nm, t in R.items():
    t.to_csv(getattr(out, nm), index=False)
print({nm: t.shape for nm, t in R.items()})
