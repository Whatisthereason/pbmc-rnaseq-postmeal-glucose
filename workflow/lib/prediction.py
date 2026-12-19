"""Shared by the prediction rules: column names of the model table (the contract with the R cross-validation script),
id handling and the exact CSV writer/reader."""
import hashlib
import re
from pathlib import Path

import numpy as np
import pandas as pd

CURVE_COLS = ["meal_%02d%02d" % (t // 60, t % 60) for t in range(0, 181, 15)]
NUTRIENTS = ["carbohydrate_g", "lipid_g", "protein_g", "dietary_fiber_g"]
SCALARS = ["signed_incremental_auc_0_120", "mean_late_excursion_120_180"]
CURVE_MEAN = "glucose_curve_0_180_mean13"  # the earlier "glucose_curve_0_180": equal-weight mean over the 13 labels
TABLE_COLUMNS = (["row_index", "participant_id", "episode_id", "sample_id", "sex", "batch", "age", "bmi",
                  "baseline"] + NUTRIENTS + CURVE_COLS + SCALARS)
KEY = ["participant_id", "episode_id"]
BASE_NUMERIC = ["age", "bmi", "baseline", "carbohydrate_g", "lipid_g", "protein_g", "dietary_fiber_g"]
PERSON_NUMERIC = ["age", "bmi"]  # scaled over training people; z_columns are added to this (e.g. module eigengenes)
DATA_FILES = ["model_input.csv", "participant_folds.csv"]
STR_COLS = {"participant_id", "sample_id", "episode_id", "batch", "sex", "model", "outcome_coordinate",
            "predictor", "weighting"}
INT_COLS = {"row_index", "fold", "dinners"}


def _ids(series, name):
    """Participant ids as str. Accepts integer dtype or digit strings; anything else is an error."""
    if pd.api.types.is_bool_dtype(series):
        raise TypeError(name + ": boolean ids")
    if pd.api.types.is_integer_dtype(series):
        if series.isna().any():
            raise ValueError(name + ": missing ids")
        return pd.Series(series.astype("int64").astype(str).to_numpy(dtype=object), index=series.index)
    vals = series.tolist()
    if not all(isinstance(v, str) and re.fullmatch(r"\d+", v) for v in vals):
        raise TypeError(name + ": ids must be integers or digit strings (no floats, NaN, padding-less mismatch)")
    return pd.Series(np.array(vals, dtype=object), index=series.index)


def _numeric(df, cols, name):
    for c in cols:
        if not pd.api.types.is_numeric_dtype(df[c]) or pd.api.types.is_bool_dtype(df[c]):
            raise TypeError("%s.%s must be numeric, got %s" % (name, c, df[c].dtype))
        if np.isinf(df[c].to_numpy(dtype=float)).any():
            raise ValueError("%s.%s contains inf" % (name, c))


def _need(df, cols, name):
    miss = [c for c in cols if c not in df.columns]
    if miss:
        raise KeyError("%s lacks columns %s" % (name, miss))


def _sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def _cast_f32(df):
    """float32 columns -> float64 (exact: the same real number; repr of a float32 would not round-trip as float64).
    Returns (new frame, [{column, from, to}]); df itself is not modified."""
    cols = [c for c in df.columns if df[c].dtype == np.float32]
    return df.astype({c: "float64" for c in cols}), [dict(column=c, dtype_from="float32", dtype_to="float64") for c in cols]


def _to_csv(df, path):
    """float32 columns are cast to float64 first; then index=False, floats written as repr (shortest string that
    round-trips). Reads the file back and asserts exact equality with the cast table (shape, names, floats bit
    for bit incl. -0.0, ids as strings). Returns the list of cast columns."""
    df, casts = _cast_f32(df)
    df.to_csv(path, index=False)
    back = _read_csv(path)
    if list(back.columns) != list(df.columns) or back.shape != df.shape:
        raise ValueError("CSV round trip changed shape or column names: " + str(path))
    for c in df.columns:
        if c in STR_COLS:
            ok = (back[c] == df[c].astype(str)).all()
        else:
            a, b = df[c].to_numpy(dtype=float), back[c].to_numpy(dtype=float)
            ok = np.array_equal(a, b, equal_nan=True) and (np.signbit(a) == np.signbit(b)).all()
        if not ok:
            raise ValueError("CSV round trip is not exact in column %s of %s" % (c, path))
    return casts


def _read_csv(path):
    """Ids/categories as str (no NA parsing, no numeric guessing), counters as int64, the rest as float64 parsed
    with the round-trip float parser (pandas' default parser may differ in the last bit)."""
    path = Path(path)
    if path.stat().st_size == 0:
        raise ValueError("file is empty (0 bytes): " + str(path))
    cols = pd.read_csv(path, nrows=0).columns
    dtype = {c: (str if c in STR_COLS else "float64") for c in cols}
    df = pd.read_csv(path, dtype=dtype, keep_default_na=False, na_values={c: ["", "NA", "NaN"] for c in cols
                                                                           if c not in STR_COLS},
                     float_precision="round_trip")
    for c in cols:
        if c in INT_COLS:
            if not (df[c] == df[c].round()).all():
                raise ValueError("%s: counter column is not integer-valued in %s" % (c, path))
            df[c] = df[c].astype("int64")
    return df
