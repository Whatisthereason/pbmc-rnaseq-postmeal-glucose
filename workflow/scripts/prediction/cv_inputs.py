"""Inputs of the R cross-validation for one model family. params.model: M0 = baseline only; M1 = M0 + log(monocytes / 12 lymphocyte
fractions); M2 = M0 + CD4 memory (resting + activated) share of the same 12 columns. Writes model_input.csv,
participant_folds.csv, config.json (read by R) and provenance.json (sha256 of inputs and of both CSVs, counts, versions)."""
import json
import os
import re
import sys
from datetime import datetime, timezone

import numpy as np
import pandas as pd

from lib.prediction import TABLE_COLUMNS, _ids, _need, _numeric, _read_csv, _sha256, _to_csv
from lib.rule import load


def _ratio_table(path, lymph_pattern):
    r = pd.read_csv(path, dtype={"participant_id": str}, keep_default_na=False, float_precision="round_trip")
    return r, [c for c in r.columns if re.fullmatch(lymph_pattern, c)]


def add_mono_lymph_predictor(df, ratio_csv_path, pr, tol):
    """Adds pr.log_ratio_column (float64, the ratio table's own value) to df by participant_id. Raises on a
    duplicated id in the ratio table, a person of df missing from it, a non-finite value, or when the table's value
    differs by > tol from log(Monocytes / sum of the 12 lymphocyte fractions) recomputed from the fractions."""
    z, mono = pr.log_ratio_column, pr.monocytes_column
    if z in df.columns:
        raise ValueError(z + " already in the table")
    r, lymph = _ratio_table(ratio_csv_path, pr.lymph_pattern)
    _need(r, ["participant_id", mono, z], "ratio table")
    if len(lymph) != pr.n_lymph_columns:
        raise ValueError("expected %d lymphocyte fraction columns, found %d: %s" % (pr.n_lymph_columns, len(lymph), lymph))
    r["participant_id"] = _ids(r["participant_id"], "ratio.participant_id")
    if r.participant_id.duplicated().any():
        raise ValueError("ratio table: duplicated participant_id")
    _numeric(r, [mono, z] + lymph, "ratio table")
    r = r.set_index("participant_id")
    ids = _ids(df["participant_id"], "df.participant_id")
    missing = sorted(set(ids) - set(r.index))
    if missing:
        raise ValueError("%d people of the model table are not in the ratio table" % len(missing))
    used = r.loc[sorted(set(ids))]
    with np.errstate(divide="ignore", invalid="ignore"):
        recomputed = np.log(used[mono] / used[lymph].sum(axis=1))
    if not ((used[z] - recomputed).abs() <= tol).all():
        raise ValueError("ratio table's %s disagrees with the log ratio of its fractions (> %g)" % (z, tol))
    out = df.copy()
    out[z] = ids.map(r[z]).to_numpy(dtype="float64")
    if not np.isfinite(out[z].to_numpy()).all():
        raise ValueError(z + " is not finite for every row")
    if len(out) != len(df) or not out["participant_id"].equals(df["participant_id"]):
        raise AssertionError("row count or order changed")
    print("added %s: %d people, range %.4g .. %.4g | lymphocyte columns: %d" % (
        z, ids.nunique(), out[z].min(), out[z].max(), len(lymph)))
    return out


def add_cd4_memory_share_predictor(df, ratio_csv_path, pr, tol):
    """Adds pr.cd4_share_column (float64) = (CD4 memory resting + activated) / sum of the same 12 lymphocyte fraction
    columns as M1, computed from the fractions. Raw share: no log, no pseudocount, no clipping; 0.0 is valid.
    Raises on a duplicated id, a person of df missing from the table, a non-finite value, a non-positive
    denominator, or when the table's lymphocytes_sum differs by > tol from the recomputed sum (used people)."""
    z, cd4 = pr.cd4_share_column, list(pr.cd4_memory_columns)
    if z in df.columns:
        raise ValueError(z + " already in the table")
    r, lymph = _ratio_table(ratio_csv_path, pr.lymph_pattern)
    _need(r, ["participant_id", "lymphocytes_sum"] + cd4, "ratio table")
    if len(lymph) != pr.n_lymph_columns or not set(cd4) <= set(lymph):
        raise ValueError("expected %d lymphocyte fraction columns incl. both CD4 memory columns, found %d: %s"
                         % (pr.n_lymph_columns, len(lymph), lymph))
    r["participant_id"] = _ids(r["participant_id"], "ratio.participant_id")
    if r.participant_id.duplicated().any():
        raise ValueError("ratio table: duplicated participant_id")
    _numeric(r, ["lymphocytes_sum"] + lymph, "ratio table")
    r = r.set_index("participant_id")
    ids = _ids(df["participant_id"], "df.participant_id")
    missing = sorted(set(ids) - set(r.index))
    if missing:
        raise ValueError("%d people of the model table are not in the ratio table" % len(missing))
    used = r.loc[sorted(set(ids))]
    den = used[lymph].sum(axis=1)
    if not ((used["lymphocytes_sum"] - den).abs() <= tol).all() or not (den > 0).all():
        raise ValueError("lymphocytes_sum disagrees with the sum of the fraction columns (> %g) or is not positive" % tol)
    share = used[cd4].sum(axis=1) / den
    out = df.copy()
    out[z] = ids.map(share).to_numpy(dtype="float64")
    if not np.isfinite(out[z].to_numpy()).all():
        raise ValueError(z + " is not finite for every row")
    if len(out) != len(df) or not out["participant_id"].equals(df["participant_id"]):
        raise AssertionError("row count or order changed")
    print("added %s: %d people (%d with value 0.0), range %.4g .. %.4g" % (
        z, ids.nunique(), int((share == 0).sum()), out[z].min(), out[z].max()))
    return out


def make_config(df, seed, k, families=None, z_columns=None):
    """families=None gives exactly the M0 config of v4 (no families/z_columns keys)."""
    cfg = dict(folds=k, expected_participants=int(df.participant_id.nunique()), expected_dinners=len(df),
               seed=seed, include_reduced_sensitivity=False)
    if families is not None:
        if list(families) not in (["M0"], ["M0", "M1"], ["M0", "M2"]) or (len(families) == 2) != bool(z_columns):
            raise ValueError("families must be ['M0'] without z_columns or ['M0','M1'|'M2'] with z_columns")
        cfg.update(families=list(families), z_columns=list(z_columns or []))
    return cfg


def check_expected_fold_structure(folds, df, people_expected, dinners_expected):
    """Assert-only check of the real table's fold sizes (people and dinners per fold)."""
    people = [int((folds.fold == f).sum()) for f in range(1, len(people_expected) + 1)]
    dinners = [int(df.participant_id.isin(set(folds.participant_id[folds.fold == f])).sum())
               for f in range(1, len(people_expected) + 1)]
    if people != list(people_expected) or dinners != list(dinners_expected):
        raise AssertionError("fold structure: people %s (expected %s), dinners %s (expected %s)"
                             % (people, people_expected, dinners, dinners_expected))


def write_inputs(out, df, folds, cfg, inputs, counts, table_casts, code, real):
    """out: {model_input, participant_folds, config, provenance} paths; inputs: {name: {path, sha256}} of the source
    files; table_casts: float32 columns cast when the model table was written; real: the real table's size and
    fold structure, checked only when the table has that size."""
    if list(df.columns) != TABLE_COLUMNS + list(cfg.get("z_columns", [])):
        raise ValueError("model table columns differ from the R script's contract")
    base_keys = {"folds", "expected_participants", "expected_dinners", "seed", "include_reduced_sensitivity"}
    if (set(cfg) not in (base_keys, base_keys | {"families", "z_columns"})
            or cfg["include_reduced_sensitivity"] is not False
            or cfg["expected_dinners"] != len(df) or cfg["expected_participants"] != df.participant_id.nunique()
            or cfg["folds"] != folds.fold.max()
            or set(folds.participant_id) != set(df.participant_id) or folds.participant_id.duplicated().any()):
        raise ValueError("cfg / folds disagree with the model table")
    if cfg["expected_participants"] == real["people"] and cfg["expected_dinners"] == real["dinners"]:  # the real table
        check_expected_fold_structure(folds, df, real["fold_people"], real["fold_dinners"])
    pf = folds.merge(df.drop_duplicates("participant_id")[["participant_id", "sample_id", "batch", "sex"]],
                     on="participant_id")
    pf["dinners"] = pf.participant_id.map(df.participant_id.value_counts()).astype("int64")
    pf = pf[["participant_id", "sample_id", "batch", "sex", "fold", "dinners"]]
    cast_columns = {"model_input.csv": list(table_casts) + _to_csv(df, out["model_input"]),
                    "participant_folds.csv": _to_csv(pf, out["participant_folds"])}
    data_files = {n: dict(sha256=_sha256(out[k]), size=os.path.getsize(out[k]))
                  for n, k in (("model_input.csv", "model_input"), ("participant_folds.csv", "participant_folds"))}
    with open(out["config"], "w") as f:
        f.write(json.dumps(cfg, indent=2) + "\n")
    prov = dict(created_utc=datetime.now(timezone.utc).isoformat(), inputs=inputs, counts=counts, seed=cfg["seed"],
                config=cfg, packages=dict(python=sys.version.split()[0], pandas=pd.__version__, numpy=np.__version__),
                data_files=data_files, cast_columns=cast_columns, code=code)
    with open(out["provenance"], "w") as f:
        f.write(json.dumps(prov, indent=2, default=str) + "\n")
    print("written | people %d dinners %d | CSV sizes %s" % (
        cfg["expected_participants"], len(df), {n: v["size"] for n, v in data_files.items()}))


if __name__ == "__main__":
    rule = load()
    p, model = rule.params, rule.params.model
    df = _read_csv(rule.input.table)
    with open(rule.input.table_provenance) as f:
        tp = json.load(f)
    if model == "M1":
        df = add_mono_lymph_predictor(df, rule.input.ratio, p.predictors, p.predictor_tol)
    elif model == "M2":
        df = add_cd4_memory_share_predictor(df, rule.input.ratio, p.predictors, p.predictor_tol)
    elif model != "M0":
        raise ValueError("model must be M0, M1 or M2, got %s" % model)
    z = {"M1": p.predictors.log_ratio_column, "M2": p.predictors.cd4_share_column}.get(model)
    cfg = make_config(df, p.seed, p.folds, ["M0", model], [z]) if z else make_config(df, p.seed, p.folds)
    write_inputs(vars(rule.output), df, _read_csv(rule.input.folds), cfg, tp["inputs"], tp["counts"],
                 tp["cast_columns"], {"cv_inputs_py": _sha256(__file__)}, vars(p.real_table))
