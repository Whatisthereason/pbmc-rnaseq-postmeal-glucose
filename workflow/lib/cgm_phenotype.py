"""Small functions shared by the person-trait rules of module cgm_phenotype."""
import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.metrics import adjusted_rand_score


def read_person_table(path):
    # Missing dates and devices became the text levels "NaT"/"nan" in the earlier analysis; keep them as levels, only "" is missing.
    t = pd.read_csv(path, dtype={c: str for c in ("participant_id", "batch", "sex", "dq", "rq", "mon", "dev")},
                    keep_default_na=False, na_values=[""], float_precision="round_trip")
    need = {"participant_id", "batch", "age", "sex", "bmi", "in_clinical", "dq", "rq", "mon", "dev"}
    if not need <= set(t.columns) or t["participant_id"].duplicated().any():
        raise ValueError(f"person table: missing columns {need - set(t.columns)} or duplicated participant_id")
    return t


def persons_with_covariates(pt):
    """Persons with BLUPs, a clinical row and age, sex and BMI (n=1,793 in the TRE)."""
    return pt[pt["in_clinical"]].dropna(subset=["age", "sex", "bmi"]).reset_index(drop=True)


def std(F):
    return (F - F.mean(0)) / F.std(0)


def resid(F, X):
    return F - X @ np.linalg.lstsq(X, F, rcond=None)[0]


def r2w(F, X):
    """Share of the summed variance of all columns of F explained by X."""
    return 1 - (resid(F, X) ** 2).sum() / ((F - F.mean(0)) ** 2).sum()


def pcs(F, var):
    p = PCA().fit(F)
    k = int(np.searchsorted(np.cumsum(p.explained_variance_ratio_), var) + 1)
    return p.transform(F)[:, :k]


def stab(F, k, n_boot, seed, ref_n_init, ref_state, boot_n_init):
    """Mean adjusted Rand index between k-means on the full data and k-means fitted on person bootstraps."""
    ref = KMeans(k, n_init=ref_n_init, random_state=ref_state).fit(F).labels_
    rng = np.random.default_rng(seed)
    a = []
    for b in range(n_boot):
        i = rng.integers(0, len(F), len(F))
        a.append(adjusted_rand_score(ref, KMeans(k, n_init=boot_n_init, random_state=b).fit(F[i]).predict(F)))
    return float(np.mean(a))


def dmat(df, with_month):
    """Design: intercept, z-scored age and BMI, sex and batch dummies (+ dinner-month dummies)."""
    z = lambda s: (s - s.mean()) / s.std()
    parts = [pd.DataFrame({"c": 1.0, "age": z(df["age"].astype(float)), "bmi": z(df["bmi"].astype(float))}, index=df.index),
             pd.get_dummies(df["sex"].astype(str), drop_first=True, dtype=float),
             pd.get_dummies(df["batch"].astype(str), drop_first=True, dtype=float)]
    if with_month:
        parts.append(pd.get_dummies(df["mon"].astype(str), drop_first=True, dtype=float))
    return pd.concat(parts, axis=1).to_numpy(float)
