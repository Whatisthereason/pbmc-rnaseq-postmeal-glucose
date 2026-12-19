"""Checks every fold the R cross-validation wrote and aggregates them. Metric (as in the co-author's earlier
analysis): person-balanced pooled out-of-fold R2 against the training-mean null, with a percentile bootstrap over people. summary_m0.csv always; for M1/M2 also summary_m1|m2.csv and
delta_m1|m2_vs_m0.csv (paired: M0 and the extended model on the identical resample)."""
import json
import os

import numpy as np
import pandas as pd

from lib.prediction import (BASE_NUMERIC, CURVE_COLS, CURVE_MEAN, DATA_FILES, PERSON_NUMERIC, SCALARS, _read_csv,
                            _sha256)
from lib.rule import load


def fold_file(files, kind, fold):
    """Path of a per-fold R output, e.g. kind 'pred_m1' -> files['pred_m1_03'] (rule input keys)."""
    return files["%s_%02d" % (kind, fold)]


def pred_kind(model):
    return "pred" if model == "M0" else "pred_" + model.lower()


def check_data_files(files):
    """Integrity guard: the hand-over CSVs must exist, be non-empty and match the sha256/size recorded in
    provenance.json (an environment truncates parquet files to 0 bytes; this catches any such change)."""
    with open(files["provenance"]) as f:
        rec = json.load(f)["data_files"]
    for n, key in zip(DATA_FILES, ("model_input", "participant_folds")):
        p = files[key]
        size = os.path.getsize(p) if os.path.exists(p) else -1
        if size <= 0 or size != rec[n]["size"] or _sha256(p) != rec[n]["sha256"]:
            raise RuntimeError("%s changed or is empty/missing (size %d, recorded %d): %s"
                               % (n, size, rec[n]["size"], p))


def check_fold(files, fold, tol):
    """Checks one fold for the models of config families. Returns the fold's r_complete.json."""
    with open(files["config"]) as f:
        cfg = json.load(f)
    fams = cfg.get("families", ["M0"])
    mine = [fold_file(files, k, fold) for k in ["null", "scaling", "complete"] + [pred_kind(m) for m in fams]]
    empty = [p for p in mine if os.path.getsize(p) == 0]
    if empty:
        raise ValueError("fold %d result file(s) are empty (0 bytes): %s" % (fold, empty))
    df = _read_csv(files["model_input"])
    folds = _read_csv(files["participant_folds"])
    with open(fold_file(files, "complete", fold)) as f:
        comp = json.load(f)
    held = set(folds.participant_id[folds.fold == fold])
    rows = df[df.participant_id.isin(held)]
    if not (comp.get("complete") is True and comp.get("fold") == fold and comp.get("heldout_dinners") == len(rows)
            and comp.get("heldout_participants") == len(held)
            and comp.get("models") in (fams[0] if len(fams) == 1 else None, fams)  # jsonlite auto_unbox writes a length-1 vector as a scalar
            and comp.get("training_dinners") == len(df) - len(rows)
            and comp.get("training_participants") == cfg["expected_participants"] - len(held)):
        raise ValueError("fold %d completion record does not match the assignment: %s" % (fold, comp))
    _check_scaling(fold_file(files, "scaling", fold), df[~df.participant_id.isin(held)], cfg.get("z_columns", []),
                   fold, tol)
    pcols = ["pred_" + c for c in CURVE_COLS + SCALARS]
    ident = ["row_index", "participant_id", "episode_id", "sample_id"]
    first = None
    for model in fams:
        p = _read_csv(fold_file(files, pred_kind(model), fold))
        if (set(p.model) != {model} or len(p) != len(rows) or set(p.row_index) != set(rows.row_index)
                or not (p.fold == fold).all()):
            raise ValueError("fold %d %s predictions missing, duplicated or include training dinners" % (fold, model))
        j = p.merge(rows[ident], on="row_index", suffixes=("", "_t"))
        if any((j[c] != j[c + "_t"]).any() for c in ident[1:]):
            raise ValueError("fold %d held-out prediction identity changed" % fold)
        if not np.isfinite(p[pcols].to_numpy(dtype=float)).all():
            raise ValueError("fold %d has non-finite predictions" % fold)
        if first is None:
            first = p[ident]
        elif not first.equals(p[ident]):
            raise ValueError("fold %d: %s rows differ from M0 rows in ids/order (unpaired)" % (fold, model))
    print("fold %d verified: held-out people %d dinners %d | training people %d dinners %d" % (
        fold, len(held), len(rows), comp["training_participants"], comp["training_dinners"]))
    return comp


def _check_scaling(path, train, z_columns, fold, tol):
    """Recompute train_mean / train_sd (sd with n-1) from the fold's training dinners: age, bmi and z_columns over
    training people (one row per person), the other predictors over training dinners; compare with R's file."""
    sc = _read_csv(path)
    need = BASE_NUMERIC + list(z_columns)
    person = train.drop_duplicates("participant_id")
    if sorted(sc.predictor) != sorted(need) or not {"train_mean", "train_sd"} <= set(sc.columns):
        raise ValueError("fold %d scaling file has other predictors/columns than expected: %s" % (fold, path))
    for _, r in sc.iterrows():
        v = (person if r.predictor in PERSON_NUMERIC + list(z_columns) else train)[r.predictor].to_numpy(dtype=float)
        if abs(r.train_mean - v.mean()) > tol or abs(r.train_sd - v.std(ddof=1)) > tol:
            raise ValueError("fold %d scaling of %s differs from the training rows (mean %.12g vs %.12g, sd %.12g vs %.12g)"
                             % (fold, r.predictor, r.train_mean, v.mean(), r.train_sd, v.std(ddof=1)))


def person_balanced(values, person_idx, n_people):
    """Mean over a person's dinners, per column."""
    count = np.bincount(person_idx, minlength=n_people)
    return np.column_stack([np.bincount(person_idx, weights=values[:, j], minlength=n_people) / count
                            for j in range(values.shape[1])])


def _with_curve_mean(v):
    return np.column_stack([v, v[:, :len(CURVE_COLS)].mean(axis=1)])


def pooled_r2(actual, pred, null, person_idx, n_people):
    """R2 = 1 - person-balanced model MSE / person-balanced training-mean-null MSE, per column.
    Returns (r2, per-person model mse, per-person null mse), columns = input columns + curve mean."""
    mse = _with_curve_mean(person_balanced((actual - pred) ** 2, person_idx, n_people))
    nmse = _with_curve_mean(person_balanced((actual - null) ** 2, person_idx, n_people))
    if np.any(nmse.mean(axis=0) <= 0):
        raise ValueError("null MSE denominator is zero")
    return 1 - mse.mean(axis=0) / nmse.mean(axis=0), mse, nmse


def person_draws(n_people, resamples, seed):
    """Index arrays of people drawn with replacement (rng.integers(0, n, n) once per replicate). One draw =
    n_people people; all dinners of a drawn person go along because the statistics are per person."""
    rng = np.random.default_rng(seed)
    for _ in range(resamples):
        yield rng.integers(0, n_people, n_people)


def bootstrap_ci(mse, nmse, seed, resamples, quantiles):
    """People-level percentile interval of the pooled R2; same draw sequence as the deltas."""
    draws = np.empty((resamples, mse.shape[1]))
    for b, take in enumerate(person_draws(len(mse), resamples, seed)):
        den = nmse[take].mean(axis=0)
        if np.any(den <= 0):
            raise ValueError("undefined bootstrap denominator")
        draws[b] = 1 - mse[take].mean(axis=0) / den
    return np.quantile(draws, quantiles, axis=0)


def aggregate_frames(model_input, folds, preds, nulls, k, seed, resamples, quantiles, model="M0"):
    """Summary of one model. preds: concatenated fold predictions (model, row_index, fold, pred_*); nulls:
    concatenated null_reference tables (fold, outcome_coordinate, training_mean). The CI of a model's R2 alone is
    not in the earlier outputs (which bootstrap only deltas). Returns (summary, mse, nmse, r2)."""
    coords = CURVE_COLS + SCALARS
    df = model_input.sort_values("row_index").reset_index(drop=True)
    people = sorted(folds.participant_id)
    fold_of = dict(zip(folds.participant_id, folds.fold))
    if set(preds.model) != {model} or len(preds) != len(df) or preds.row_index.duplicated().any():
        raise ValueError("need exactly one %s prediction per dinner" % model)
    p = df[["row_index", "participant_id", "episode_id", "sample_id"]].merge(preds, on="row_index", how="left",
                                                                               suffixes=("", "_p"))
    if (p.isna().any().any() or any((p[c] != p[c + "_p"]).any() for c in ["participant_id", "episode_id", "sample_id"])
            or (p.fold != p.participant_id.map(fold_of)).any()):
        raise ValueError("predictions are missing or their identity/fold differs from the model table")
    pidx_map = {pid: i for i, pid in enumerate(people)}
    pidx = df.participant_id.map(pidx_map).to_numpy()
    if np.isnan(pidx.astype(float)).any():
        raise ValueError("dinner of a person without a fold")
    pidx = pidx.astype(int)
    ref = {}
    for f in range(1, k + 1):
        r = nulls[nulls.fold == f]
        if len(r) != len(coords) or set(r.outcome_coordinate) != set(coords):
            raise ValueError("missing or duplicated training-mean reference, fold %d" % f)
        ref[f] = r.set_index("outcome_coordinate").training_mean.reindex(coords).to_numpy(dtype=float)
    null = np.array([ref[fold_of[pid]] for pid in df.participant_id])
    actual = df[coords].to_numpy(dtype=float)
    pred = p[["pred_" + c for c in coords]].to_numpy(dtype=float)
    if not (np.isfinite(null).all() and np.isfinite(pred).all()):
        raise ValueError("non-finite null or prediction")
    r2, mse, nmse = pooled_r2(actual, pred, null, pidx, len(people))
    lo, hi = bootstrap_ci(mse, nmse, seed, resamples, quantiles)
    names = coords + [CURVE_MEAN]
    out = pd.DataFrame(dict(coordinate=names, r2=r2, ci_low=lo, ci_high=hi, n_people=len(people), n_dinners=len(df),
                            n_folds=k))
    print("note: ci_low/ci_high for M0 alone are not in the co-author's outputs (same bootstrap scheme as the deltas)")
    print("aggregate: people %d dinners %d folds %d | bootstrap seed %d, %d resamples | weighting: person-balanced"
          % (len(people), len(df), k, seed, resamples))
    return out, mse, nmse, r2


def delta_frame(mse0, mse1, nmse, r2_0, r2_1, names, n_dinners, k, seed, resamples, quantiles):
    """Extended model minus M0. Point estimates from the full data; paired percentile CI: both models evaluated on
    the identical resample of held-out people in each iteration (same null). RMSE = sqrt(person-balanced mean MSE).
    Column names say m1 for M2 too: kept as the original code wrote them."""
    n = len(mse0)
    d_r2 = np.empty((resamples, mse0.shape[1]))
    d_rmse = np.empty_like(d_r2)
    for b, take in enumerate(person_draws(n, resamples, seed)):
        den = nmse[take].mean(axis=0)
        if np.any(den <= 0):
            raise ValueError("undefined bootstrap denominator")
        m0, m1 = mse0[take].mean(axis=0), mse1[take].mean(axis=0)
        d_r2[b] = (1 - m1 / den) - (1 - m0 / den)
        d_rmse[b] = np.sqrt(m1) - np.sqrt(m0)
    q_r2, q_rmse = np.quantile(d_r2, quantiles, axis=0), np.quantile(d_rmse, quantiles, axis=0)
    rmse0, rmse1 = np.sqrt(mse0.mean(axis=0)), np.sqrt(mse1.mean(axis=0))
    return pd.DataFrame(dict(coordinate=names, r2_m0=r2_0, r2_m1=r2_1, delta_r2=r2_1 - r2_0,
                             delta_r2_ci_low=q_r2[0], delta_r2_ci_high=q_r2[1], rmse_m0=rmse0, rmse_m1=rmse1,
                             delta_rmse=rmse1 - rmse0, delta_rmse_ci_low=q_rmse[0], delta_rmse_ci_high=q_rmse[1],
                             n_people=n, n_dinners=n_dinners, n_folds=k))


def aggregate(files, seed, resamples, quantiles):
    """Returns {output name: frame}: summary_m0, and for M1/M2 summary_<ext> and delta_<ext>_vs_m0."""
    with open(files["config"]) as f:
        cfg = json.load(f)
    k = cfg["folds"]
    fams = cfg.get("families", ["M0"])
    ext = fams[1] if len(fams) == 2 else None  # the family with the extra predictor: M1 or M2
    cat = lambda kind: pd.concat([_read_csv(fold_file(files, kind, f)) for f in range(1, k + 1)], ignore_index=True)
    mi, pf, nulls = _read_csv(files["model_input"]), _read_csv(files["participant_folds"]), cat("null")
    out, mse0, nmse, r2_0 = aggregate_frames(mi, pf, cat("pred"), nulls, k, seed, resamples, quantiles)
    res = {"summary_m0": out}
    if ext:
        low = ext.lower()
        for f in range(1, k + 1):  # pairing: same dinners, same order in every fold, else refuse
            ident = ["row_index", "participant_id", "episode_id", "sample_id", "fold"]
            p0 = _read_csv(fold_file(files, "pred", f))[ident]
            p1 = _read_csv(fold_file(files, pred_kind(ext), f))[ident]
            if not p0.equals(p1):
                raise ValueError("fold %d: M0 and %s prediction rows differ in ids/order/count" % (f, ext))
        out1, mse1, nmse1, r2_1 = aggregate_frames(mi, pf, cat(pred_kind(ext)), nulls, k, seed, resamples, quantiles,
                                                   model=ext)
        if not np.array_equal(nmse, nmse1):
            raise ValueError("M0 and %s null errors differ" % ext)
        res["summary_" + low] = out1
        res["delta_%s_vs_m0" % low] = delta_frame(mse0, mse1, nmse, r2_0, r2_1, list(out.coordinate), len(mi), k,
                                                  seed, resamples, quantiles)
    for name, frame in res.items():
        if name != "summary_m0":
            print(name)
        print(frame.to_string(index=False, float_format=lambda v: "%.4f" % v))
    return res


if __name__ == "__main__":
    rule = load()
    p, files = rule.params, vars(rule.input)
    with open(files["config"]) as f:
        k = json.load(f)["folds"]
    check_data_files(files)
    for fold in range(1, k + 1):
        check_fold(files, fold, p.scaling_tol)
    res = aggregate(files, p.bootstrap_seed, p.bootstrap_resamples, p.ci_quantiles)
    if set(res) != set(vars(rule.output)):
        raise ValueError("outputs %s, rule declares %s" % (sorted(res), sorted(vars(rule.output))))
    for name, frame in res.items():
        frame.to_csv(getattr(rule.output, name), index=False)
