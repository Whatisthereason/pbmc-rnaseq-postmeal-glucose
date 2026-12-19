"""Outer held-out performance of the baseline and the two activity models.
First checks that the refitted baseline reproduces prediction's baseline forecasts (cv_fold.R, same folds and seed).
MSE averages time labels within a dinner, dinners within a person, then people equally; RMSE is its square root;
predictive R2 uses each outer fold's person-balanced training mean (can be negative). Paired participant bootstrap
(no refitting) gives 95% percentile intervals of candidate - baseline; they are not multiplicity-adjusted."""

import numpy as np
import pandas as pd

from lib.prediction import CURVE_COLS, SCALARS, _read_csv
from lib.rule import load


def models_of(variants):
    return ["M0"] + ["VIPER_" + v for v in variants]


def evaluate(rows, fold_rows, predictions, references, models, n_folds, seed, resamples, ci):
    coordinates = CURVE_COLS + SCALARS
    outcomes = ["glucose_curve_0_180", *SCALARS]
    people = [r["participant_id"] for r in fold_rows]
    person_index = {p: i for i, p in enumerate(people)}
    fold_lookup = {r["participant_id"]: r["fold"] for r in fold_rows}
    pi = np.array([person_index[r["participant_id"]] for r in rows], dtype=int)
    dinner_count = np.bincount(pi, minlength=len(people))
    actual = np.array([[r[c] for c in coordinates] for r in rows], dtype=float)
    null_by_fold = {}
    for f in range(1, n_folds + 1):
        rr = [r for r in references if r["fold"] == f]
        if len(rr) != len(coordinates) or {r["outcome_coordinate"] for r in rr} != set(coordinates):
            raise ValueError("Missing or duplicated training-mean reference coordinates")
        rr = {r["outcome_coordinate"]: r["training_mean"] for r in rr}
        null_by_fold[f] = [rr[c] for c in coordinates]
    null = np.array([null_by_fold[fold_lookup[r["participant_id"]]] for r in rows])
    if not np.isfinite(null).all():
        raise ValueError("Invalid training-only null reference")

    def by_person(values):
        return np.column_stack([np.bincount(pi, weights=values[:, j], minlength=len(people)) / dinner_count for j in range(values.shape[1])])

    def reduce_coordinates(values):  # curve = equal-weight mean of the 13 labels; the two scalars as they are
        return np.column_stack([values[:, :13].mean(axis=1), values[:, 13], values[:, 14]])
    null_mse = reduce_coordinates(by_person((actual - null) ** 2))
    if np.any(null_mse.mean(axis=0) <= 0):
        raise ValueError("Predictive R2 denominator is zero")
    mse = []; mae = []; contributions = []; time_metrics = []
    for model in models:
        selected = [r for r in predictions if r["model"] == model]
        if len(selected) != len(rows) or len({r["row_index"] for r in selected}) != len(rows):
            raise ValueError("Every dinner must have exactly one out-of-fold prediction per model")
        selected = sorted(selected, key=lambda r: r["row_index"])
        for r, p in zip(rows, selected):
            if p["row_index"] != r["row_index"] or any(p[n] != r[n] for n in ["participant_id", "sample_id", "episode_id"]) or p["fold"] != fold_lookup[r["participant_id"]]:
                raise ValueError("Out-of-fold prediction identity or fold is inconsistent")
        pred = np.array([[p["pred_" + c] for c in coordinates] for p in selected], dtype=float)
        if not np.isfinite(pred).all():
            raise ValueError("Nonfinite out-of-fold predictions")
        raw_mse = by_person((actual - pred) ** 2)
        pmse = reduce_coordinates(raw_mse)
        pmae = reduce_coordinates(by_person(abs(actual - pred)))
        mse.append(pmse); mae.append(pmae)
        for j, pid in enumerate(people):
            for o, outcome in enumerate(outcomes):
                contributions.append({"participant_id": pid, "fold": fold_lookup[pid], "dinners": int(dinner_count[j]),
                    "model": model, "outcome": outcome, "mse": float(pmse[j, o]), "mae": float(pmae[j, o]), "null_mse": float(null_mse[j, o])})
        for j, t in enumerate(range(0, 181, 15)):
            time_metrics.append({"model": model, "minute": t, "rmse": float(np.sqrt(raw_mse[:, j].mean()))})
    mse = np.stack(mse); mae = np.stack(mae)
    metrics = []
    pf = np.array([fold_lookup[p] for p in people])
    for f in [0, *range(1, n_folds + 1)]:
        keep = np.ones(len(people), dtype=bool) if f == 0 else pf == f
        denominator = null_mse[keep].mean(axis=0)
        for m, model in enumerate(models):
            avg = mse[m, keep].mean(axis=0)
            for j, outcome in enumerate(outcomes):
                metrics.append({"scope": "pooled_oof" if f == 0 else "heldout_fold", "fold": f, "model": model, "outcome": outcome,
                    "participants": int(keep.sum()), "dinners": int(dinner_count[keep].sum()),
                    "rmse": float(np.sqrt(avg[j])), "mae": float(mae[m, keep, j].mean()),
                    "predictive_r2": float(1 - avg[j] / denominator[j]), "null_mse": float(denominator[j])})
    rng = np.random.default_rng(seed)
    bootstrap = []
    for b in range(resamples):
        take = rng.integers(0, len(people), len(people))
        mean_mse = mse[:, take, :].mean(axis=1)
        denominator = null_mse[take].mean(axis=0)
        if np.any(denominator <= 0):
            raise ValueError("Undefined bootstrap R2 denominator")
        rmses = np.sqrt(mean_mse); r2s = 1 - mean_mse / denominator
        for m, model in enumerate(models[1:], 1):
            for j, outcome in enumerate(outcomes):
                bootstrap.append({"replicate": b + 1, "candidate": model, "reference": "M0", "outcome": outcome,
                    "delta_rmse": float(rmses[m, j] - rmses[0, j]), "delta_r2": float(r2s[m, j] - r2s[0, j]),
                    "rmse_reduction_percent": float(100 * (rmses[0, j] - rmses[m, j]) / rmses[0, j])})
    avg = mse.mean(axis=1); rmses = np.sqrt(avg); r2s = 1 - avg / null_mse.mean(axis=0)
    comparisons = []
    for m, model in enumerate(models[1:], 1):
        for j, outcome in enumerate(outcomes):
            rec = {"candidate": model, "reference": "M0", "outcome": outcome, "participants": len(people), "dinners": len(rows),
                   "M0_rmse": float(rmses[0, j]), "candidate_rmse": float(rmses[m, j]),
                   "M0_predictive_r2": float(r2s[0, j]), "candidate_predictive_r2": float(r2s[m, j]),
                   "delta_rmse": float(rmses[m, j] - rmses[0, j]), "delta_r2": float(r2s[m, j] - r2s[0, j]),
                   "rmse_reduction_percent": float(100 * (rmses[0, j] - rmses[m, j]) / rmses[0, j])}
            relevant = [r for r in bootstrap if r["candidate"] == model and r["outcome"] == outcome]
            for metric in ["delta_rmse", "delta_r2", "rmse_reduction_percent"]:
                low, high = np.quantile([r[metric] for r in relevant], ci)
                rec[metric + "_ci_low"] = float(low); rec[metric + "_ci_high"] = float(high)
            comparisons.append(rec)
    return {"prediction_metrics": metrics, "model_comparisons": comparisons, "bootstrap_draws": bootstrap,
            "participant_error_contributions": contributions, "timewise_rmse": time_metrics}


if __name__ == "__main__":
    rule = load()
    p = rule.params
    table = _read_csv(rule.input.model_input)
    folds = _read_csv(rule.input.participant_folds)
    if not table.row_index.is_monotonic_increasing or set(folds.participant_id) != set(table.participant_id):
        raise ValueError("model_input must be ordered by row_index and cover exactly the people of participant_folds")
    n = p.folds
    preds = pd.concat([_read_csv(getattr(rule.input, "pred_o%d" % k)) for k in range(1, n + 1)], ignore_index=True)
    nulls = pd.concat([_read_csv(getattr(rule.input, "null_o%d" % k)) for k in range(1, n + 1)], ignore_index=True)
    baseline = pd.concat([_read_csv(getattr(rule.input, "baseline_f%d" % k)) for k in range(1, n + 1)], ignore_index=True)
    # The refitted baseline must reproduce prediction's baseline forecasts before any comparison.
    fields = ["pred_" + c for c in CURVE_COLS + SCALARS]
    current = preds[preds.model == "M0"].sort_values("row_index")
    previous = baseline.sort_values("row_index")
    if list(current.row_index) != list(previous.row_index) or list(current.fold) != list(previous.fold):
        raise ValueError("Baseline forecasts cover different dinners or folds than prediction's baseline")
    cur, prev = current[fields].to_numpy(), previous[fields].to_numpy()
    if not np.isfinite(prev).all() or not np.allclose(cur, prev, rtol=p.reproduction.rtol, atol=p.reproduction.atol):
        raise ValueError("M0 does not reproduce the prediction module's forecasts; review before comparing activity models")
    print("baseline reproduces prediction/m0: max |difference| %.3g (rtol %g, atol %g)" % (
        np.max(np.abs(cur - prev)), p.reproduction.rtol, p.reproduction.atol))
    out = evaluate(table.to_dict("records"), folds.to_dict("records"), preds.to_dict("records"), nulls.to_dict("records"),
                   models_of(p.variants), n, p.bootstrap_seed, p.bootstrap_resamples, p.ci_quantiles)
    preds.to_csv(rule.output.out_of_fold_predictions, index=False)
    for name, rows in out.items():
        pd.DataFrame(rows).to_csv(getattr(rule.output, name), index=False)
    print("dinners %d | people %d | models %s | bootstrap seed %d, %d resamples" % (
        len(table), len(folds), models_of(p.variants), p.bootstrap_seed, p.bootstrap_resamples))
    pooled = pd.DataFrame(out["prediction_metrics"]).query("scope == 'pooled_oof'")
    print(pooled[["model", "outcome", "rmse", "predictive_r2"]].to_string(index=False))
    print(pd.DataFrame(out["model_comparisons"])[["candidate", "outcome", "delta_rmse", "delta_rmse_ci_low",
                                                   "delta_rmse_ci_high", "delta_r2"]].to_string(index=False))
