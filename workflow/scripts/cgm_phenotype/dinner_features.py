"""Rule cgm_dinner_features: glucose rise above the pre-dinner level at each curve point,
incremental area 0-120 min and mean late level 120-180 min per dinner; per-person medians; ICC(1) of single dinners
within person with a person bootstrap."""
import numpy as np
import pandas as pd
from lib.rule import load

rule = load()
p = rule.params
start, stop, step = p.curve_minutes
CURVE = [f"meal_{m // 60:02d}{m % 60:02d}" for m in range(start, stop + 1, step)]
BASE = p.baseline_column
NUM = [BASE] + CURVE
DELTA = [c.replace("meal_", "delta_") for c in CURVE]
N_EARLY = (p.iauc_end_min - start) // step  # trapezoids inside the iAUC window


def dinner_features(curves, ids):
    bad = [c for c in NUM if not pd.api.types.is_numeric_dtype(curves[c])]
    if bad:
        raise TypeError(f"non-numeric columns: {bad}")
    df = curves
    removed = {"rows_in": len(df)}
    for name, keep in [
        ("not_in_ids", lambda d: d["participant_id"].astype(str).isin({str(i) for i in ids})),
        ("not_complete", lambda d: d["is_complete"].eq(True)),
        ("not_clean", lambda d: d["is_clean"].eq(True)),
        ("nan_in_numeric", lambda d: d[NUM].notna().all(axis=1)),
    ]:
        n = len(df)
        df = df[keep(df)]
        removed[name] = n - len(df)
        print(f"filter {name}: removed {removed[name]}, left {len(df)}")
    if not df["episode_id"].is_unique:
        raise ValueError("episode_id is not unique among kept rows")
    df = df.copy()
    D = df[CURVE].to_numpy(float) - df[[BASE]].to_numpy(float)
    df[DELTA] = D
    trap = (D[:, :-1] + D[:, 1:]) * (step / 2)
    df["iauc_0_120"] = trap[:, :N_EARLY].sum(axis=1)
    df["late_120_180"] = trap[:, N_EARLY:].sum(axis=1) / (stop - p.iauc_end_min)
    df.attrs["removed"] = removed
    return df


def person_features(df):
    g = df.groupby("participant_id")
    out = g[DELTA].median().add_prefix("pmed_")
    out["iauc_0_120"] = g["iauc_0_120"].median()
    out["late_120_180"] = g["late_120_180"].median()
    out["share_timing_adjusted"] = g["timing_adjusted"].apply(lambda s: s.astype(float).mean())
    out.insert(0, "n_dinners", g.size())
    return out.reset_index()


def icc_stats(n, s, q):
    """One-way ANOVA ICC(1) from per-person count, sum and sum of squares; persons with one dinner are left out."""
    keep = n >= 2
    n, s, q = n[keep], s[keep], q[keep]
    k, N = len(n), n.sum()
    if k < 2 or N <= k:
        raise ValueError("ICC needs at least 2 persons with >=2 dinners and N > k")
    ssw_part = (s ** 2 / n).sum()
    msb = (ssw_part - s.sum() ** 2 / N) / (k - 1)
    msw = (q.sum() - ssw_part) / (N - k)
    n0 = (N - (n ** 2).sum() / N) / (k - 1)
    return (msb - msw) / (msb + (n0 - 1) * msw)


def person_stats(values, groups):
    v = np.asarray(values, float)
    v = v - v.mean()
    codes, _ = pd.factorize(np.asarray(groups))
    return (np.bincount(codes).astype(float), np.bincount(codes, v), np.bincount(codes, v * v))


def icc_report(df, cols, n_boot, seed):
    print(f"icc_report seed: {seed}, n_boot: {n_boot}")
    rng = np.random.default_rng(seed)
    codes, _ = pd.factorize(df["participant_id"].astype(str))
    P = codes.max() + 1
    idx = rng.integers(0, P, size=(n_boot, P))
    rows = []
    for c in cols:
        n, s, q = person_stats(df[c], codes)
        boot = [icc_stats(n[i], s[i], q[i]) for i in idx]
        lo, hi = np.percentile(boot, p.ci_percentiles)
        rows.append({"column": c, "icc": icc_stats(n, s, q), "ci_low": lo, "ci_high": hi,
                     "n_persons_icc": int((n >= 2).sum()), "n_dinners_icc": int(n[n >= 2].sum()),
                     "n_boot": n_boot, "seed": seed})
    return pd.DataFrame(rows)


cv = pd.read_parquet(rule.input.curves)
ids = set(pd.read_csv(rule.input.cohort, dtype={"participant_id": str}, float_precision="round_trip")["participant_id"])
df1 = dinner_features(cv, ids)
print("removed", df1.attrs["removed"])
pf1 = person_features(df1)
k = pf1["n_dinners"]
print("ids", len(ids), "| persons", len(pf1), "| dinners", len(df1), "| dinners/person min/med/max", k.min(), k.median(), k.max(),
      "| single-dinner", int((k == 1).sum()))
rep1 = icc_report(df1, p.icc_columns, p.n_boot, p.seed)
print(rep1.round(3).drop(columns=["n_boot", "seed"]).to_string(index=False))
df1.to_csv(rule.output.dinners, index=False)
pf1.to_csv(rule.output.persons, index=False)
rep1.to_csv(rule.output.icc, index=False)
