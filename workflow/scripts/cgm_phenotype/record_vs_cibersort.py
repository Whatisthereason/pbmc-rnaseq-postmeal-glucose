"""Rule cgm_record_vs_cibersort: association of each whole-record CGM feature with each
blood cell-type fraction (CIBERSORT). Per pair, OLS of the rank-inverse-normal fraction on the z-scored feature plus
batch, sex, age and BMI; t-test of the feature slope; Benjamini-Hochberg q over all pairs."""
import numpy as np
import pandas as pd
from scipy import stats
from lib.cgm_phenotype import persons_with_covariates, read_person_table
from lib.rule import load

rule = load()
p = rule.params


def bh(p):
    o = np.argsort(p)
    q = np.empty(len(p))
    q[o] = np.minimum.accumulate((p[o] * len(p) / (np.arange(len(p)) + 1))[::-1])[::-1]
    return np.minimum(q, 1)


Pm = persons_with_covariates(read_person_table(rule.input.table))
F = pd.read_csv(rule.input.features, dtype={"participant_id": str}, float_precision="round_trip").set_index("participant_id").drop(columns="n_points")
names = list(F.columns)
cb = pd.read_csv(rule.input.cibersort, dtype={"participant_id": str}, float_precision="round_trip")
cc = [c for c in cb.columns if c.endswith(p.cell_suffix)]
if not cc or cb["participant_id"].duplicated().any():
    raise ValueError("cibersort table: no *_CIBERSORT columns or duplicated participant_id")
Z = Pm.merge(cb[["participant_id"] + cc], on="participant_id", how="inner").reset_index(drop=True).set_index("participant_id")

cv_ = [c for c in ["age", "sex", "bmi", "batch"] if c in Z.columns]; print("covariates found:", cv_)
common = [q for q in Z.index if q in F.index and F.loc[q].notna().all()]
Zc = Z.loc[common]; Fc = F.loc[common]
X0 = pd.concat([pd.get_dummies(Zc["batch"].astype(str), drop_first=True).astype(float), pd.get_dummies(Zc["sex"].astype(str), drop_first=True).astype(float), Zc[["age", "bmi"]].astype(float)], axis=1)
ok = X0.notna().all(axis=1); Zc, Fc, X0 = Zc[ok], Fc[ok], X0[ok]
n = len(Zc); print("n persons:", n)
cells = [c for c in cc if (Zc[c] == 0).mean() <= p.max_zero_share]; print("cell types tested:", len(cells), "of", len(cc), "(zero share <=0.9)")
Yr = pd.DataFrame({c: stats.norm.ppf((stats.rankdata(Zc[c]) - 0.5) / n) for c in cells}, index=Zc.index)
Fz = (Fc - Fc.mean()) / Fc.std()
res = []
for f in names:
    X = np.column_stack([np.ones(n), Fz[f].to_numpy(), X0.to_numpy()]); XtXi = np.linalg.pinv(X.T @ X); dfree = n - X.shape[1]
    for c in cells:
        y = Yr[c].to_numpy(); b = XtXi @ X.T @ y; e = y - X @ b; s2 = e @ e / dfree
        t_ = b[1] / np.sqrt(s2 * XtXi[1, 1]); res.append((f, c, b[1], t_, 2 * stats.t.sf(abs(t_), dfree)))
R1 = pd.DataFrame(res, columns=["feature", "cell", "beta", "t", "p"]); R1["q"] = bh(R1["p"].to_numpy())
f1, f2 = p.fdr_levels
print("tests:", len(R1), "| FDR<0.05:", int((R1.q < f1).sum()), "| FDR<0.10:", int((R1.q < f2).sum()), "| min p: %.2e" % R1.p.min())
print(R1.sort_values("p").head(p.top_rows).round(4).to_string(index=False))
print("expected nominal p<0.05 under null:", round(f1 * len(R1), 1), "| observed:", int((R1.p < f1).sum()))
R1.to_csv(rule.output.table, index=False)
pd.DataFrame({"cell": cells}).to_csv(rule.output.cell_types, index=False)
