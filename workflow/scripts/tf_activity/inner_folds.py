"""Inner participant folds inside each outer training set. Outer folds are prediction's folds
(participant_folds.csv of the baseline run). Inside each outer training set people are dealt to inner folds within
(batch, sex) strata, so every inner training split keeps >= 2 levels of batch and sex and covers the evaluation levels.
Writes one row per (task, person) with role training/evaluation; task outer_KK_inner_JJ (tuning) or outer_KK_final."""
from collections import defaultdict

import numpy as np
import pandas as pd

from lib.prediction import _read_csv
from lib.rule import load


def plan(fr, n_outer, n_inner, seed, attempts):
    assignments = []; summaries = []
    for outer in range(1, n_outer + 1):
        train = [r for r in fr if r["fold"] != outer]
        test = [r for r in fr if r["fold"] == outer]
        strata = defaultdict(list)
        for r in train:
            strata[(r["batch"], r["sex"])].append(r)
        for attempt in range(attempts):
            rng = np.random.default_rng(seed + outer * 1000 + attempt)
            total = np.zeros(n_inner, dtype=int); selected = {}
            for key in sorted(strata):
                records = sorted(strata[key], key=lambda r: r["participant_id"])
                local = np.zeros_like(total)
                for idx in rng.permutation(len(records)):
                    # smallest fold within the stratum, then smallest overall, then at random
                    choices = np.flatnonzero(local == local.min())
                    choices = choices[total[choices] == total[choices].min()]
                    chosen = int(rng.choice(choices))
                    selected[records[idx]["participant_id"]] = chosen + 1
                    total[chosen] += 1; local[chosen] += 1
            valid = all(total > 0)
            for inner in range(1, n_inner + 1):
                for field in ["batch", "sex"]:
                    training = {r[field] for r in train if selected[r["participant_id"]] != inner}
                    evaluation = {r[field] for r in train if selected[r["participant_id"]] == inner}
                    valid = valid and len(training) >= 2 and evaluation.issubset(training)
            if valid:
                break
        else:
            raise ValueError("Cannot form inner participant folds with estimable batch/sex effects. No person was dropped")
        for inner in range(1, n_inner + 1):
            key = f"outer_{outer:02d}_inner_{inner:02d}"
            for r in train:
                assignments.append({"task": key, "participant_id": r["participant_id"], "sample_id": r["sample_id"],
                                    "role": "evaluation" if selected[r["participant_id"]] == inner else "training"})
        key = f"outer_{outer:02d}_final"
        for r in fr:
            assignments.append({"task": key, "participant_id": r["participant_id"], "sample_id": r["sample_id"],
                                "role": "evaluation" if r["fold"] == outer else "training"})
        summaries.append({"fold": outer, "training_participants": len(train), "heldout_participants": len(test),
                          "training_dinners": sum(r["dinners"] for r in train), "heldout_dinners": sum(r["dinners"] for r in test),
                          "inner_assignment_attempt": attempt})
    return assignments, summaries


if __name__ == "__main__":
    rule = load()
    p = rule.params
    folds = _read_csv(rule.input.participant_folds)
    need = ["participant_id", "sample_id", "batch", "sex", "fold", "dinners"]
    if list(folds.columns) != need or folds.participant_id.duplicated().any() or set(folds.fold) != set(range(1, p.folds + 1)):
        raise ValueError("participant_folds.csv: columns %s, unique people and folds 1..%d expected" % (need, p.folds))
    assignments, summaries = plan(folds.to_dict("records"), p.folds, p.inner_folds, p.seed, p.attempts)
    pd.DataFrame(assignments).to_csv(rule.output.assignments, index=False)
    pd.DataFrame(summaries).to_csv(rule.output.summary, index=False)
    a = pd.DataFrame(assignments)
    print("people %d | outer folds %d | inner folds %d | seed %d | tasks %d" % (
        len(folds), p.folds, p.inner_folds, p.seed, a.task.nunique()))
    print(pd.DataFrame(summaries).to_string(index=False))
