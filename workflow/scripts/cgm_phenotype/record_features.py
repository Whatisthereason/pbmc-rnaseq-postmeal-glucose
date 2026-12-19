"""Rule cgm_record_features: summary features of each person's whole
CGM record (mean, SD, CV, time in 70-140 and above 140 mg/dL, night mean, 5th percentile, 95th-5th percentile
range) and their split-half reliability: features on even vs odd calendar days, Pearson r, Spearman-Brown 2r/(1+r)."""
import os
from collections import Counter

import numpy as np
import pandas as pd
from lib.cgm_phenotype import persons_with_covariates, read_person_table
from lib.rule import load

rule = load()
p = rule.params
names = ["mean", "sd", "cv", "tir70_140", "gt140", "night_mean", "p5", "p95_p5"]
lo, hi = p.range_mgdl
n0, n1 = p.night_hours
q_lo, q_hi = p.percentiles


def feats(g):
    ix = pd.DatetimeIndex(g.index.get_level_values("collection_timestamp")).tz_localize(None)  # local clock time
    v = g["glucose"].to_numpy(float)
    ok = ~np.isnan(v)
    v = v[ok]
    ix = ix[ok]
    if len(v) < p.min_points: return None
    hr = np.asarray(ix.hour)
    day = ix.normalize().to_numpy("datetime64[D]").astype("int64")
    half = (day % 2 == 0)

    def one(m):
        w = v[m]
        h = hr[m]
        night = (h >= n0) & (h < n1)
        if len(w) < p.min_half_points or night.sum() < p.min_night_points: return [np.nan] * len(names)
        a, b = np.percentile(w, [q_lo, q_hi])
        return [w.mean(), w.std(), w.std() / w.mean(), ((w >= lo) & (w <= hi)).mean(), (w > hi).mean(), w[night].mean(), a, b - a]
    return one(np.ones(len(v), bool)), one(half), one(~half), len(v)


Pm = persons_with_covariates(read_person_table(rule.input.table))
cg = pd.read_parquet(rule.input.cgm, columns=["participant_id", "cgm_time_series"])
cg["participant_id"] = cg["participant_id"].astype(str)
pp = cg.drop_duplicates("participant_id").set_index("participant_id")["cgm_time_series"]
rows, bad, errs = [], 0, Counter()
for pid in Pm["participant_id"]:
    try:
        r = feats(pd.read_parquet(os.path.normpath(os.path.join(rule.input.series_dir, pp[pid]))))
        if r is None: bad += 1
        else: rows.append((pid,) + r)
    except Exception as e:  # a missing or unreadable record counts as unusable, as in the earlier analysis
        bad += 1
        errs[type(e).__name__] += 1  # the message may contain a participant id: only the type is printed
idx = [r[0] for r in rows]
F = pd.DataFrame([r[1] for r in rows], index=idx, columns=names)
Fa = pd.DataFrame([r[2] for r in rows], index=idx, columns=names)
Fb = pd.DataFrame([r[3] for r in rows], index=idx, columns=names)
npts = pd.Series([r[4] for r in rows], index=idx)
print("usable:", len(rows), "| short/failed:", bad, "| of", len(Pm), "| errors:", dict(errs))
print("points per person: median %d, min %d, max %d" % (npts.median(), npts.min(), npts.max()))
ok2 = ~(Fa.isna().any(axis=1) | Fb.isna().any(axis=1) | F.isna().any(axis=1))
print("persons with both halves usable:", int(ok2.sum()))
print("split-half (even vs odd days): feature -> (r, Spearman-Brown)")
sh = []
for n in names:
    r = float(np.corrcoef(Fa.loc[ok2, n], Fb.loc[ok2, n])[0, 1])
    sh.append((n, r, 2 * r / (1 + r), int(ok2.sum())))
    print(" ", n, round(r, 3), round(2 * r / (1 + r), 3))
pd.DataFrame(sh, columns=["feature", "r", "spearman_brown", "n_persons"]).to_csv(rule.output.split_half, index=False)
F.insert(0, "n_points", npts)
F.rename_axis("participant_id").reset_index().to_csv(rule.output.features, index=False)
