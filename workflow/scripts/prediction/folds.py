"""Person folds stratified by batch x sex (as in the co-author's earlier analysis). Reads only
participant_id, batch and sex of the model table, so no outcome can leak into the split. Output: participant_id, fold."""
import numpy as np
import pandas as pd

from lib.prediction import _read_csv
from lib.rule import load


def assign_folds(df, seed, k, attempts):
    """Returns DataFrame[participant_id, fold], fold in 1..k, sorted by participant_id."""
    people = df[["participant_id", "batch", "sex"]].drop_duplicates()
    if people.participant_id.duplicated().any():
        raise ValueError("batch or sex varies within a participant")
    if k < 2:
        raise ValueError("k >= 2")
    stratum = {r.participant_id: (r.batch, r.sex) for r in people.itertuples(index=False)}
    for col, name in ((0, "batch"), (1, "sex")):
        if min(pd.Series([v[col] for v in stratum.values()]).value_counts()) < 2:
            raise ValueError("a %s level has fewer than two participants; no person removed" % name)
    strata = {}
    for pid in sorted(stratum):
        strata.setdefault(stratum[pid], []).append(pid)
    for attempt in range(attempts):
        rng = np.random.default_rng(seed + attempt)
        total = np.zeros(k, dtype=int)
        assignment = {}
        for key in sorted(strata):
            local = np.zeros(k, dtype=int)
            for pid in rng.permutation(strata[key]):
                choices = np.flatnonzero(local == local.min())
                choices = choices[total[choices] == total[choices].min()]
                chosen = int(rng.choice(choices))
                assignment[str(pid)] = chosen + 1
                local[chosen] += 1
                total[chosen] += 1
        valid = all(total > 0)
        for fold in range(1, k + 1):
            for col in (0, 1):
                train = {v[col] for p, v in stratum.items() if assignment[p] != fold}
                test = {v[col] for p, v in stratum.items() if assignment[p] == fold}
                valid = valid and test.issubset(train) and len(train) >= 2
        if valid:
            break
    else:
        raise ValueError("could not construct estimable batch/sex-stratified folds")
    out = pd.DataFrame({"participant_id": sorted(assignment)})
    out["fold"] = out.participant_id.map(assignment).astype("int64")
    print("folds: seed %d (attempt %d), k=%d, strata %d | people per fold %s | dinners per fold %s" % (
        seed, attempt, k, len(strata), out.fold.value_counts().sort_index().tolist(),
        df.participant_id.map(assignment).value_counts().sort_index().tolist()))
    return out


if __name__ == "__main__":
    rule = load()
    p = rule.params
    assign_folds(_read_csv(rule.input.table), p.seed, p.folds, p.attempts).to_csv(rule.output.folds, index=False)
