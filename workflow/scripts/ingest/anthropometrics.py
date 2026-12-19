# BMI and waist at the baseline visit for the analysable people, from 002-anthropometrics (measured at the HPP visit).
# Runs in env pheno (needs pheno_utils).
# Output: participant_id, the anthropometric fields, anthro_date. Prints counts and quantiles only.
import re
import pandas as pd
from pheno_utils import PhenoLoader

from lib.rule import load
from lib.hpp import fix_ids, read_csv

rule = load()
FIELDS = rule.params.anthro_fields
people = read_csv(rule.input.analysable)[["participant_id"]]
pl = PhenoLoader("anthropometrics")
try:
    names = [str(x) for x in pl.dict.index]
    print("dictionary fields with bmi/waist/weight/height:", [n for n in names if re.search("bmi|waist|weight|height", n, re.I)])
except Exception as err:
    print("could not list the dictionary:", repr(err))
df = fix_ids(pl[FIELDS + ["collection_date"]].reset_index())
print("columns loaded:", list(df.columns))
if "research_stage" in df.columns:
    print("rows by research stage:", df["research_stage"].value_counts().head(6).to_dict())
    df = df[df["research_stage"] == rule.params.baseline]
df = df[df["participant_id"].isin(people["participant_id"])].copy()
for f in FIELDS:
    df[f] = pd.to_numeric(df[f], errors="coerce").astype(float)
print("rows for analysable people at baseline:", len(df), "| people:", df["participant_id"].nunique(), "of", len(people))
print("people with more than one baseline row:", int(df["participant_id"].duplicated().sum()))
df["anthro_date"] = pd.to_datetime(df["collection_date"])
df = df.sort_values(["participant_id", "anthro_date"]).drop_duplicates("participant_id")
for f in FIELDS:
    print(f"{f}: missing {int(df[f].isna().sum())} | 1st/50th/99th pct", df[f].quantile([.01, .5, .99]).round(1).tolist())
df[["participant_id"] + FIELDS + ["anthro_date"]].reset_index(drop=True).to_csv(rule.output.anthro, index=False)
