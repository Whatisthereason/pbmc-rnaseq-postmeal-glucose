"""Small statistics shared by the rules of module deconvolution_validation."""
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

STAT_COLUMNS = ["check", "method", "quantity", "subset", "statistic", "value", "ci_lo", "ci_hi", "n", "n2"]


def read_table(path, columns, index="participant_id", **kw):
    """A CSV with participant_id and batch read as text, numbers exactly as written; stops if a needed column is missing."""
    t = pd.read_csv(path, dtype={"participant_id": str, "batch": str}, float_precision="round_trip", **kw)
    missing = sorted(set(columns) - set(t.columns))
    if missing:
        raise SystemExit(f"{path}: missing columns {missing}")
    return t.set_index(index) if index else t


def write_stats(rows, path):
    pd.DataFrame(rows).reindex(columns=STAT_COLUMNS).to_csv(path, index=False)
    print(f"saved {path}  ({len(rows)} rows)")


def rank_normal(values):
    """Rank-inverse-normal transform: ranks (ties averaged) mapped to normal quantiles."""
    r = stats.rankdata(values)
    return stats.norm.ppf((r - 0.5) / len(r))


def rin_ols(d, y, rhs, terms):
    """OLS of rank_normal(y) on rhs, people with y, age10 and bmi5; ({term: (coef, ci_lo, ci_hi)}, n)."""
    d = d.dropna(subset=[y, "age10", "bmi5"]).copy()
    d["z"] = rank_normal(d[y])
    m = smf.ols("z ~ " + rhs, d).fit()
    return {t: (m.params[t], *m.conf_int().loc[t]) for t in terms}, len(d)


def spearman_ci(x, y):
    """Spearman rho with a Fisher-z 95 % CI: (rho, lo, hi, n)."""
    r, n = stats.spearmanr(x, y)[0], len(x)
    lo, hi = np.tanh(np.arctanh(r) + np.array([-1.96, 1.96]) / np.sqrt(n - 3))
    return r, lo, hi, n


def cohen_d(a, b):
    """Standardised difference of the means, b minus a (pooled SD, ddof 1)."""
    return (b.mean() - a.mean()) / np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))


def d_ci(a, b, n_boot, seed, as_series=False):
    """Cohen's d (b minus a) with a percentile bootstrap 95 % CI: (d, lo, hi).
    as_series: resamples as pandas Series, as rule dv_deconv_check uses them (dv_iobr_check uses arrays)."""
    rng = np.random.default_rng(seed)
    a, b = np.asarray(a), np.asarray(b)
    wrap = pd.Series if as_series else np.asarray
    boot = [cohen_d(wrap(rng.choice(a, len(a))), wrap(rng.choice(b, len(b)))) for _ in range(n_boot)]
    lo, hi = np.percentile(boot, [2.5, 97.5])
    return cohen_d(wrap(a), wrap(b)), lo, hi


def bh(p):
    """Benjamini-Hochberg q-values (step-up), capped at 1."""
    o = np.argsort(p)
    q = np.empty(len(p))
    q[o] = np.minimum.accumulate((p[o] * len(p) / (np.arange(len(p)) + 1))[::-1])[::-1]
    return np.minimum(q, 1)
