"""Number of activity PCs per outer fold and expression variant: the grid value with the lowest
person-balanced full-curve MSE over the outer fold's inner evaluation people (time labels averaged within a dinner,
dinners within a person, people equally). Ties within tie_tol prefer fewer PCs; 0 PCs is the baseline model itself.
Outer held-out outcomes are never read here."""
import math
from collections import defaultdict

import numpy as np
import pandas as pd

from lib.prediction import CURVE_COLS, _read_csv
from lib.rule import load


def select(pred, rows, expected_rows, outer, variants, grid, tie_tol):
    metrics = []; chosen = {}
    for variant in variants:
        for k in grid:
            label = "M0" if k == 0 else variant + "_k" + str(k)
            pp = [p for p in pred if p["model"] == label]
            if len(pp) != len(expected_rows) or {p["row_index"] for p in pp} != expected_rows:
                raise ValueError("Inner forecasts do not cover every outer-training dinner exactly once")
            errors = defaultdict(list)
            for p in pp:
                r = rows[p["row_index"]]
                errors[r["participant_id"]].append(float(np.mean([(r[c] - p["pred_" + c]) ** 2 for c in CURVE_COLS])))
            loss = float(np.mean([np.mean(v) for v in errors.values()]))
            metrics.append({"outer_fold": outer, "variant": variant, "components": k, "people": len(errors),
                            "dinners": len(pp), "person_balanced_curve_mse": loss, "rmse": math.sqrt(loss)})
        relevant = [r for r in metrics if r["variant"] == variant]
        minimum = min(r["person_balanced_curve_mse"] for r in relevant)
        chosen[variant] = min(r["components"] for r in relevant if r["person_balanced_curve_mse"] <= minimum + tie_tol * max(1, minimum))
    for r in metrics:
        r["selected"] = r["components"] == chosen[r["variant"]]
    return chosen, metrics


if __name__ == "__main__":
    rule = load()
    p = rule.params
    table = _read_csv(rule.input.model_input)
    folds = _read_csv(rule.input.participant_folds)
    rows = {r["row_index"]: r for r in table.to_dict("records")}
    chosen_rows = []; inner_metrics = []
    for outer in range(1, p.folds + 1):
        people = set(folds.participant_id[folds.fold != outer])
        expected_rows = {i for i, r in rows.items() if r["participant_id"] in people}
        pred = []
        for inner in range(1, p.inner_folds + 1):
            pred.extend(_read_csv(getattr(rule.input, "o%d_i%d" % (outer, inner))).to_dict("records"))
        chosen, metrics = select(pred, rows, expected_rows, outer, p.variants, p.component_grid, p.tie_tol)
        inner_metrics.extend(metrics)
        chosen_rows.extend({"outer_fold": outer, "variant": v, "components": k} for v, k in chosen.items())
        print("outer fold %d | chosen PCs: %s" % (outer, chosen))
    pd.DataFrame(chosen_rows).to_csv(rule.output.chosen, index=False)
    pd.DataFrame(inner_metrics).to_csv(rule.output.inner_metrics, index=False)
    print("inner metrics rows:", len(inner_metrics))
