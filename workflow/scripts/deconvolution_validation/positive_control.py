# Positive control on the CGM cohort: do the IOBR CIBERSORT fractions
# follow age, BMI and sex as expected, in the people with meal-adjusted CGM traits and complete covariates?
# Model per cell type: rank-inverse-normal(fraction) ~ age (z) + BMI (z) + sex + batch dummies, OLS;
# Benjamini-Hochberg q across the cell types tested (those non-zero in >= min_nonzero people).
# Inputs: IOBR CIBERSORT table; persons with traits and covariates (rule cgm_person_table).
# Outputs: stats (one row per cell type: coefficients, t, q, R2 of all covariates);
#          persons (the merged table Q: ids, age, sex, BMI, batch and every *_CIBERSORT column).
import numpy as np
import pandas as pd
from scipy import stats

from lib.composition_stats import bh, rank_normal, read_table
from lib.rule import load

rule = load()
inp, par = rule.input, rule.params


def design(df):
    """Intercept, age and BMI as z-scores, sex and batch dummies (first level dropped), as in the earlier analysis."""
    z = lambda s: (s - s.mean()) / s.std()
    parts = [pd.DataFrame({"c": 1.0, "age": z(df["age"].astype(float)), "bmi": z(df["bmi"].astype(float))}, index=df.index),
             pd.get_dummies(df["sex"].astype(str), drop_first=True, dtype=float),
             pd.get_dummies(df["batch"].astype(str), drop_first=True, dtype=float)]
    return pd.concat(parts, axis=1).to_numpy(float)


def ols(y, X):
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ b
    df = len(y) - X.shape[1]
    se = np.sqrt(np.diag((r @ r) / df * np.linalg.inv(X.T @ X)))
    return b, b / se, df


cb = read_table(inp.cibersort, ["participant_id"], index=None)
persons = read_table(inp.persons, ["participant_id", "age", "sex", "bmi", "batch"], index=None)
cc = [c for c in cb.columns if c.endswith(par.column_suffix)]
Q = persons.merge(cb[["participant_id"] + cc], on="participant_id", how="inner").reset_index(drop=True)
print("persons with BLUPs+covariates+CIBERSORT:", len(Q), "| cell types:", len(cc), "| zero share per type (median, max):",
      round(float((Q[cc] == 0).mean().median()), 3), round(float((Q[cc] == 0).mean().max()), 3))
persons_out = Q[["participant_id", "age", "sex", "bmi", "batch"] + cc]   # the people and fractions of this control, for prediction
persons_out.to_csv(rule.output.persons, index=False)
print(f"saved {rule.output.persons}  {persons_out.shape}")
X = design(Q)
rows = []
for c in cc:
    if (Q[c] > 0).sum() < par.min_nonzero:
        continue
    y = rank_normal(Q[c].to_numpy(float))
    b, t, df = ols(y, X)
    r2 = 1 - ((y - X @ b) ** 2).sum() / ((y - y.mean()) ** 2).sum()
    rows.append((c.replace(par.column_suffix, ""), b[1], t[1], b[2], t[2], b[3], t[3], r2))
R = pd.DataFrame(rows, columns=["cell", "b_age", "t_age", "b_bmi", "t_bmi", "b_sex1", "t_sex1", "R2_all"])
for v in ("age", "bmi", "sex1"):
    R["q_" + v] = bh(2 * stats.t.sf(np.abs(R["t_" + v]), df))
print("cell types tested", len(R), "| FDR<%g per covariate: age" % par.fdr, int((R.q_age < par.fdr).sum()),
      "bmi", int((R.q_bmi < par.fdr).sum()), "sex1", int((R.q_sex1 < par.fdr).sum()))
print(R.sort_values("t_age", key=abs, ascending=False).head(par.n_show)[["cell", "b_age", "t_age", "q_age", "R2_all"]].round(3).to_string(index=False))
print("R2_all across cell types: median %.3f, max %.3f" % (R.R2_all.median(), R.R2_all.max()))
R.to_csv(rule.output.stats, index=False)
print(f"saved {rule.output.stats}  {R.shape}")
