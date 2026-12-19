# Checks of the corrected xCell (rule xcell_fixed_cohort) on the people of the M0/M1/M2 runs.
# Same four checks as rule dv_iobr_check; rules fixed BEFORE the run (2026-12-16):
#   C1 IOBR CIBERSORT agreement: Spearman of xCell monocytes with CIBERSORT monocytes >= min_rho_monocytes -> PASS
#      (rule of the xCell test); CD8 T and NK reported.
#   C2 measured monocyte share (blood test within 90 d, rule dv_blood_counts) vs xCell monocytes, Spearman within chemistry
#      [95 % CI]; descriptive (earlier methods: 0.20-0.34).
#   C3 known immunology, tests of rule dv_iobr_check: CD8 age -, CD4 naive age -, CD4 naive sex +, NK age +, NK sex -.
#      Model rank-normal(y) ~ age/10 + female + BMI/5 + C(batch). PASS: at most one test not on the expected side
#      (95 % CI), none opposite, same sign in both chemistries.
#   C4 chemistry: Cohen's d TDE1 - Nextera of xCell monocytes in people with a measured share, next to the measured d;
#      descriptive. Plus the five xCell columns with the largest |d| over all people.
# Output: the printed report lines (aggregates only).
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

from lib.rule import load

rule = load()
p = rule.params
CELLS = vars(p.cells)
TESTS = [tuple(t) for t in p.tests]
lines = []


def say(text):
    print(text)
    lines.append(text)


def table(path):
    t = pd.read_csv(path, dtype={"participant_id": str, "batch": str}, float_precision="round_trip").set_index("participant_id")
    assert t.index.is_unique, f"participant_id repeated in {path}"
    return t


def rho_ci(x, y):
    r, n = stats.spearmanr(x, y)[0], len(x)
    lo, hi = np.tanh(np.arctanh(r) + np.array([-1.96, 1.96]) / np.sqrt(n - 3))
    return f"{r:+.2f} [{lo:+.2f},{hi:+.2f}] (n={n})"


def cohen_d(a, b):
    return (b.mean() - a.mean()) / np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))


def d_ci(a, b, n_boot=p.n_boot, seed=p.boot_seed):
    rng = np.random.default_rng(seed)
    a, b = np.asarray(a, float), np.asarray(b, float)
    boot = [cohen_d(rng.choice(a, len(a)), rng.choice(b, len(b))) for _ in range(n_boot)]
    return f"{cohen_d(a, b):+.2f} [{np.percentile(boot, 2.5):+.2f},{np.percentile(boot, 97.5):+.2f}]"


def fit(d, y):
    d = d.dropna(subset=[y, "age10", "bmi5"]).copy()
    r = stats.rankdata(d[y]); d["z"] = stats.norm.ppf((r - 0.5) / len(r))
    m = smf.ols("z ~ age10 + female + bmi5 + C(batch)", d).fit()
    return {t: (m.params[t], *m.conf_int().loc[t]) for t in ["age10", "female"]}


X = pd.read_csv(rule.input.xcell, dtype={"participant_id": str}).set_index("participant_id")
assert X.index.is_unique and len(X) == p.n_people, (len(X), X.index.is_unique)
P = table(rule.input.analysable).loc[X.index, ["age", "recorded_sex", "batch"]].copy()
P = P.join(table(rule.input.anthro)["bmi"])
P["batch"] = P["batch"].astype(str)
P["chemistry"] = np.where(P["batch"] >= p.tde1_first_batch, "TDE1", "Nextera")
P["female"] = (P["recorded_sex"] == "Female").astype(float)
P["age10"], P["bmi5"] = P["age"] / 10, P["bmi"] / 5
G = pd.DataFrame({k: X[v] for k, v in CELLS.items()})
say(f"people {len(X)} | xCell columns {X.shape[1]} | {P['chemistry'].value_counts().to_dict()} | BMI missing {int(P['bmi'].isna().sum())}")
cib = table(rule.input.iobr_cibersort).loc[X.index]
ref = {"monocytes": cib["Monocytes_CIBERSORT"], "CD8": cib["T_cells_CD8_CIBERSORT"],
       "NK": cib["NK_cells_resting_CIBERSORT"] + cib["NK_cells_activated_CIBERSORT"]}
r = {k: stats.spearmanr(G[k], v)[0] for k, v in ref.items()}
say("C1 Spearman with IOBR CIBERSORT: " + ", ".join(f"{k} {v:+.2f}" for k, v in r.items())
    + f" -> {'PASS' if r['monocytes'] >= p.min_rho_monocytes else 'FAIL'} (monocytes >= {p.min_rho_monocytes})")
cbc = table(rule.input.blood_counts)["mono_share"].rename("measured")
M = P[["chemistry"]].join(cbc, how="inner").join(G["monocytes"].rename("est"), how="inner").dropna()
say("C2 measured monocyte share vs xCell monocytes: " + "  ".join(f"{ch} {rho_ci(d['measured'], d['est'])}" for ch, d in M.groupby("chemistry")))
D3 = P.join(G)
out, score = [], []
for cell, term, exp in TESTS:
    b, lo, hi = fit(D3, cell)[term]
    per = [fit(d, cell)[term][0] for _, d in D3.groupby("chemistry")]
    ok, opp = ((hi < 0), (lo > 0)) if exp == "-" else ((lo > 0), (hi < 0))
    same = all(np.sign(x) == (1 if exp == "+" else -1) for x in per)
    score.append((ok, opp, same))
    out.append(f"{cell} {'age' if term == 'age10' else 'sex'} {b:+.2f} [{lo:+.2f},{hi:+.2f}] {'pass' if ok else 'OPPOSITE' if opp else 'ns'}{'' if same else '!'}")
k, bad = sum(s[0] for s in score), sum(s[1] for s in score)
say("C3 " + " | ".join(out[:3])); say("   " + " | ".join(out[3:]))
say(f"   -> {'PASS' if (len(score) - k <= 1 and bad == 0 and all(s[2] for s in score)) else 'FAIL'} ({k} of {len(score)} expected, {bad} opposite; ! = sign differs between chemistries)")
a, b = M.loc[M["chemistry"] == "Nextera"], M.loc[M["chemistry"] == "TDE1"]
say(f"C4 Cohen's d TDE1 - Nextera (n {len(a)} / {len(b)}): measured share {d_ci(a['measured'], b['measured'])} | xCell monocytes {d_ci(a['est'], b['est'])}")
tde1 = P["chemistry"] == "TDE1"
dd = X.apply(lambda c: cohen_d(c[~tde1.to_numpy()], c[tde1.to_numpy()])).dropna()
say("   largest |d| over all xCell columns: " + ", ".join(f"{c} {v:+.2f}" for c, v in dd.reindex(dd.abs().sort_values(ascending=False).index).head(5).items()))
say("DONE")
with open(rule.output.report, "w") as f:
    f.write("\n".join(lines) + "\n")
