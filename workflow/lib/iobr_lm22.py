"""IOBR's CIBERSORT table (rule iobr_cibersort) in the shape of the retired lm22.csv: cell types named as in LM22."""
import pandas as pd

SUFFIX = "_CIBERSORT"
STATISTICS = ["P-value" + SUFFIX, "Correlation" + SUFFIX, "RMSE" + SUFFIX]


def read_cibersort(path, lm22_path):
    """Index participant_id (text); the 22 LM22 cell types as columns, named and ordered as in the header of
    lm22_path; values as written. Raises ValueError if participant_id is missing or repeated, if the cell columns
    are not exactly the LM22 cell types, or if a cell value is missing or not a number."""
    with open(lm22_path) as f:
        lm22 = f.readline().rstrip("\r\n").split("\t")[1:]          # first field is "Gene symbol"
    t = pd.read_csv(path, dtype={"participant_id": str}, float_precision="round_trip")
    if "participant_id" not in t.columns:
        raise ValueError(f"{path}: no column participant_id")
    ids = t["participant_id"]
    if ids.isna().any():
        raise ValueError(f"{path}: participant_id missing in {int(ids.isna().sum())} rows")
    if ids.duplicated().any():
        raise ValueError(f"{path}: participant_id repeated: {sorted(ids[ids.duplicated()].unique())[:5]}")
    t = t.set_index("participant_id").drop(columns=[c for c in STATISTICS if c in t.columns])
    named = {c: c[:-len(SUFFIX)].replace("_", " ") for c in t.columns if c.endswith(SUFFIX)}
    unknown = sorted(set(t.columns) - set(named))
    if unknown or set(named.values()) != set(lm22) or len(named) != len(lm22):
        raise ValueError(f"{path}: cell columns are not the {len(lm22)} LM22 cell types of {lm22_path};"
                         f" without the suffix {SUFFIX}: missing {sorted(set(lm22) - set(named.values()))},"
                         f" not in LM22 {sorted(set(named.values()) - set(lm22))}, other columns {unknown}")
    t = t.rename(columns=named)[lm22]
    bad = [c for c in lm22 if not pd.api.types.is_numeric_dtype(t[c]) or pd.api.types.is_bool_dtype(t[c])]
    if bad:
        raise ValueError(f"{path}: columns with values that are not numbers: {bad}")
    if t.isna().any().any():
        raise ValueError(f"{path}: missing values in {t.isna().any().sum()} cell columns: {list(t.columns[t.isna().any()])}")
    return t
