# Measured blood counts of the analysable people, from 016-blood_tests: tests the participants uploaded
# from their health fund, not taken at the HPP visit; each upload has its own collection_date.
# Runs in env pheno (needs pheno_utils).
# Output: all uploaded tests of our people, one row per test date. Prints counts only.
import pandas as pd
from pheno_utils import PhenoLoader

from lib.rule import load
from lib.hpp import fix_ids, read_csv

rule = load()
FIELDS = rule.params.cbc_fields
people = read_csv(rule.input.analysable)[["participant_id"]]
pl = PhenoLoader("blood_tests")
bt = fix_ids(pl[FIELDS + ["collection_date"]].reset_index())
have = [f for f in FIELDS if f in bt.columns]
print("fields documented but not loaded:", sorted(set(FIELDS) - set(have)) or "none")
print("all tests:", len(bt), "| people:", bt["participant_id"].nunique())

bt = bt[bt["participant_id"].isin(people["participant_id"])]
bt = bt[["participant_id", "array_index", "collection_date"] + have].reset_index(drop=True)
bt["collection_date"] = pd.to_datetime(bt["collection_date"])
for f in have:
    bt[f] = pd.to_numeric(bt[f], errors="coerce").astype(float)
print("tests of analysable people:", len(bt), "| people:", bt["participant_id"].nunique(),
      "of", len(people))
print("tests per person:", bt.groupby("participant_id").size().describe()[["50%", "max"]].to_dict())
print("non-missing values per field:")
print(bt[have].notna().sum().to_string())
bt.to_csv(rule.output.blood_tests, index=False)
