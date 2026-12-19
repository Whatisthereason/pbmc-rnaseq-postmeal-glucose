"""Shared by the ingest and qc rules: ids as text, reading our CSV files, step counts.
HPP tables store participant_id and the sample-key columns as int, float or text,
so '123', 123 and 123.0 must all become '123' before tables are merged."""
import pandas as pd

# Columns read as text from our CSV files (sample key, sequencing batch and pool)
ID_COLUMNS = ["participant_id", "cohort", "research_stage", "array_index", "batch", "pool"]


def as_text(df, columns):
    for c in columns:
        df[c] = df[c].astype(str).str.replace(r"\.0$", "", regex=True)
    return df


def fix_ids(df):
    return as_text(df, ["participant_id"])


def read_csv(path, **kwargs):
    """Id columns as text; only empty cells are missing, so a batch written as 'nan' stays 'nan' (as in the old
    parquet files); numbers parsed back to the exact value written (pandas' default parser can be 1 ulp off)."""
    return pd.read_csv(path, dtype={c: str for c in ID_COLUMNS}, keep_default_na=False, na_values=[""],
                       float_precision="round_trip", **kwargs)


def count(steps, label, df):
    """Remember how many samples and people are left after a step."""
    steps.append({"step": label, "samples": len(df), "people": df["participant_id"].nunique()})
    print(f"{label:<40} samples={len(df):>5}  people={df['participant_id'].nunique():>5}")
