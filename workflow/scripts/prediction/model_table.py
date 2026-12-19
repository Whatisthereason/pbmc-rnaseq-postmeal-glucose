"""Dinner-level model table: complete and clean dinners of people with
CIBERSORT fractions and a baseline CGM visit, stored meal nutrient totals, covariates age/sex/bmi/batch, the two
scalar outcomes. Writes the table, and its control totals with the sha256 of every input (for provenance.json)."""
import json

import numpy as np
import pandas as pd

from lib.prediction import CURVE_COLS, KEY, NUTRIENTS, TABLE_COLUMNS, _ids, _need, _numeric, _sha256, _to_csv
from lib.rule import load


def _require_overlap(label, have, want):
    n = len(set(have) & set(want))
    print("  id overlap %-28s %d of %d / %d" % (label, n, len(set(have)), len(set(want))))
    if n == 0:
        raise ValueError(label + ": zero overlapping ids (dtype or format mismatch?)")


class _Steps:
    """Prints and stores people/dinner control totals before and after each step."""

    def __init__(self):
        self.rows = []

    def add(self, label, before, after):
        r = dict(step=label, people_before=int(before.participant_id.nunique()), dinners_before=len(before),
                 people_after=int(after.participant_id.nunique()), dinners_after=len(after))
        self.rows.append(r)
        print("%-52s people %5d -> %5d | dinners %6d -> %6d" % (label, r["people_before"], r["people_after"],
                                                               r["dinners_before"], r["dinners_after"]))
        return after


def build_table(curves, meals, cgm, clinical, analysable, A_ids, expected_participants, seed, baseline_visit):
    """Returns (table, counts). sample_id is set equal to participant_id: the R script only uses it as an
    identifier that is echoed into the predictions; there is no RNA sample here. seed is only recorded in counts;
    baseline_visit: the CGM research_stage a person must have."""
    _need(curves, KEY + ["is_complete", "is_clean", "meal_pre_0015"] + CURVE_COLS, "curves")
    _need(meals, KEY + NUTRIENTS, "meals")
    _need(cgm, ["participant_id", "research_stage"], "cgm")
    _need(clinical, ["participant_id", "age", "sex", "bmi"], "clinical")
    _need(analysable, ["participant_id", "batch", "age", "recorded_sex"], "analysable")
    print("seed (folds):", seed, "| pandas", pd.__version__, "| numpy", np.__version__)
    steps = _Steps()
    c = curves[KEY + ["is_complete", "is_clean", "meal_pre_0015"] + CURVE_COLS].copy()
    c["participant_id"] = _ids(c["participant_id"], "curves.participant_id")
    if c["episode_id"].isna().any() or c.duplicated(KEY).any():
        raise ValueError("(participant_id, episode_id) is not unique/complete in curves")
    steps.add("start (all dinners in curves)", c, c)

    k = steps.add("is_complete and is_clean", c, c[c["is_complete"].eq(True) & c["is_clean"].eq(True)])
    A = set(_ids(pd.Series(list(A_ids)), "A_ids")) if len(A_ids) else set()
    _require_overlap("curves vs A", k.participant_id, A)
    k = steps.add("participant in A", k, k[k.participant_id.isin(A)])
    cg = cgm[["participant_id", "research_stage"]]
    print("  cgm research_stage rows:", cg.research_stage.value_counts(dropna=False).to_dict())
    P = set(_ids(cg["participant_id"], "cgm.participant_id")[cg["research_stage"].eq(baseline_visit).to_numpy()])
    _require_overlap("A-dinners vs P (%s)" % baseline_visit, k.participant_id, P)
    k = steps.add("participant in P (baseline visit)", k, k[k.participant_id.isin(P)])

    # nutrients: stored per-dinner totals from meals, joined on BOTH keys.
    # No imputation, no NaN->0: a dinner whose total is missing, NaN or negative is dropped and counted.
    ml = meals[KEY + NUTRIENTS].copy()
    ml["participant_id"] = _ids(ml["participant_id"], "meals.participant_id")
    _numeric(ml, NUTRIENTS, "meals")
    if ml["episode_id"].isna().any() or ml.duplicated(KEY).any():
        raise ValueError("(participant_id, episode_id) is not unique/complete in meals")
    k2 = k.merge(ml, on=KEY, how="left", validate="one_to_one", indicator=True)
    absent = k2["_merge"].eq("left_only")
    nan_ = ~absent & k2[NUTRIENTS].isna().any(axis=1)
    neg = ~absent & ~nan_ & (k2[NUTRIENTS] < 0).any(axis=1)
    print("  dinners not in meals: %d | with a NaN meals nutrient: %d | with a negative meals nutrient: %d"
          % (absent.sum(), nan_.sum(), neg.sum()))
    k = steps.add("nutrients from meals finite and >= 0", k, k2[~(absent | nan_ | neg)].drop(columns="_merge"))

    _numeric(k, ["meal_pre_0015"] + CURVE_COLS, "curves")
    k = steps.add("no NaN in baseline or 13 curve points", k, k.dropna(subset=["meal_pre_0015"] + CURVE_COLS))

    # covariates
    an = analysable[["participant_id", "batch", "age", "recorded_sex"]].copy()
    an["participant_id"] = _ids(an["participant_id"], "analysable.participant_id")
    _numeric(an, ["age"], "analysable")
    an = an.drop_duplicates()
    if an.participant_id.duplicated().any():
        raise ValueError("analysable: a participant has conflicting batch/age/recorded_sex rows")
    cl = clinical[["participant_id", "age", "sex", "bmi"]].rename(columns={"age": "age_clin"})
    cl["participant_id"] = _ids(cl["participant_id"], "clinical.participant_id")
    _numeric(cl, ["age_clin", "bmi"], "clinical")
    if cl.participant_id.duplicated().any():
        raise ValueError("clinical: more than one row per participant")
    _require_overlap("dinner people vs analysable", k.participant_id, an.participant_id)
    _require_overlap("dinner people vs clinical", k.participant_id, cl.participant_id)
    m = (k.merge(an, on="participant_id", how="left", validate="many_to_one")
          .merge(cl, on="participant_id", how="left", validate="many_to_one"))
    _diagnostics(m, an, cl)
    need = ["age", "sex", "bmi", "batch"]
    keep_ok = m[need].notna().all(axis=1)
    lost = m[~m.participant_id.isin(set(m.participant_id[keep_ok]))].drop_duplicates("participant_id")
    lacking = {f: int(lost[f].isna().sum()) for f in need}
    print("  people dropped at this step: %d | lacking age %d, sex %d, bmi %d, batch %d"
          % (len(lost), lacking["age"], lacking["sex"], lacking["bmi"], lacking["batch"]))
    m = steps.add("age, sex, bmi, batch all present", m, m[keep_ok])

    if m["sex"].nunique() != 2:
        raise ValueError("sex must have exactly 2 levels, found %s" % sorted(m["sex"].unique()))
    batch_people = m.drop_duplicates("participant_id")["batch"].value_counts().sort_index()
    print("  people per batch:", batch_people.to_dict())
    n_people = int(m.participant_id.nunique())
    print("FINAL: people %d | dinners %d" % (n_people, len(m)))
    if expected_participants is not None and n_people != expected_participants:
        raise AssertionError("expected %d people, got %d" % (expected_participants, n_people))

    out = m.sort_values(KEY).reset_index(drop=True)
    y = out[CURVE_COLS].to_numpy(dtype=float) - out[["meal_pre_0015"]].to_numpy(dtype=float)
    # same operation order as the earlier analysis (exact doubles); 7.5 = half of the 15-min step (trapezoid), 60 = minutes 120-180
    out["signed_incremental_auc_0_120"] = sum((y[:, i] + y[:, i + 1]) * 7.5 for i in range(8))
    out["mean_late_excursion_120_180"] = sum((y[:, i] + y[:, i + 1]) * 7.5 for i in range(8, 12)) / 60.0
    out["row_index"] = np.arange(1, len(out) + 1)
    out["sample_id"] = out["participant_id"]
    out["baseline"] = out["meal_pre_0015"]
    out["age"] = out["age"].astype(float)
    out["bmi"] = out["bmi"].astype(float)
    out = out[TABLE_COLUMNS]
    counts = dict(steps=steps.rows, dropped_people_lacking=lacking, people=n_people, dinners=len(out), people_per_batch=batch_people.to_dict(),
                  seed=seed)
    return out, counts


def _diagnostics(m, an, cl):
    """Print only; no action."""
    for label, d in (("dinner people", m.drop_duplicates("participant_id")),
                     ("all analysable x clinical", an.merge(cl, on="participant_id"))):
        both = d.dropna(subset=["recorded_sex", "sex"])
        agediff = (d["age"] - d["age_clin"]).abs()
        print("  diagnostic [%s]: recorded_sex != clinical sex: %d of %d | mean |age - clinical age|: %.4g (n=%d)"
              % (label, int((both["recorded_sex"] != both["sex"]).sum()), len(both), agediff.mean(),
                 int(agediff.notna().sum())))


if __name__ == "__main__":
    rule = load()
    i, p = rule.input, rule.params
    # analysable is our CSV: ids and categories as text; only an empty field is missing (as in the parquet it replaces)
    analysable = pd.read_csv(i.analysable, dtype={"participant_id": str, "batch": str, "recorded_sex": str},
                             keep_default_na=False, na_values={"batch": [""], "recorded_sex": [""], "age": [""]},
                             float_precision="round_trip")
    A_ids = pd.read_csv(i.A_ids, dtype={"participant_id": str}, usecols=["participant_id"]).participant_id.tolist()
    df, counts = build_table(pd.read_parquet(i.curves), pd.read_parquet(i.meals), pd.read_parquet(i.cgm),
                             pd.read_parquet(i.clinical), analysable, A_ids, None, p.fold_seed, p.baseline_visit)
    e = p.expected
    if e.people is not None and (df.participant_id.nunique(), len(df)) != (e.people, e.dinners):  # asserted size of the real table
        raise AssertionError("expected %d people / %d dinners, got %d / %d" % (
            e.people, e.dinners, df.participant_id.nunique(), len(df)))
    casts = _to_csv(df, rule.output.table)
    prov = dict(inputs={n: dict(path=str(v), sha256=_sha256(v)) for n, v in vars(i).items()}, counts=counts,
                cast_columns=casts)
    with open(rule.output.provenance, "w") as f:
        f.write(json.dumps(prov, indent=2, default=str) + "\n")
    print("model table: people %d | dinners %d | float32 columns cast to float64: %s"
          % (df.participant_id.nunique(), len(df), [c["column"] for c in casts]))
