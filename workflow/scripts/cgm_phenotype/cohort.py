"""Rule cgm_cohort: persons with kept RNA, a baseline CGM visit and at least one
complete and clean dinner curve; prints the funnel and people per sequencing batch."""
import re

import pandas as pd
from lib.rule import load

rule = load()
p = rule.params

cv = pd.read_parquet(rule.input.curves, columns=["participant_id", "is_complete", "is_clean"])
kp = pd.read_csv(rule.input.keep, dtype={"participant_id": str}, float_precision="round_trip")
cf = pd.read_parquet(rule.input.cgm, columns=["participant_id", "research_stage"])
an = pd.read_csv(rule.input.analysable, dtype={"participant_id": str, "batch": str}, float_precision="round_trip")
if kp["keep"].dtype != bool or an["participant_id"].duplicated().any():
    raise ValueError("keep.csv: column keep must be True/False; analysable.csv: one row per person")

ok = cv.is_complete.astype(bool) & cv.is_clean.astype(bool)
kept = set(kp.participant_id[kp["keep"]].astype(str))
pc = set(cv.participant_id.astype(str))
po = set(cv[ok].participant_id.astype(str))
pb = set(cf.participant_id[cf.research_stage == p.baseline_stage].astype(str))
print("curve people: all", len(pc), "both-ok", len(po))
print("kept & any curves", len(kept & pc), "| kept & ok curves", len(kept & po))
print("baseline-CGM people", len(pb), "| kept & baseline-CGM", len(kept & pb), "| kept & baseline & ok curves", len(kept & pb & po))
print("research_stage counts", cf.research_stage.value_counts().to_dict())

ids = kept & pb & po
t = an[an.participant_id.isin(ids)]
print("in 1802:", len(t))
for c in [c for c in an.columns if re.search(p.batch_column_regex, c)]:
    vc = t[c].value_counts()
    print(c, "levels", len(vc), "| min, q25, median, max people/level", vc.min(), int(vc.quantile(p.level_quantile)), int(vc.median()), vc.max(),
          "| levels with <20 people:", int((vc < p.small_level[0]).sum()), "| <10:", int((vc < p.small_level[1]).sum()))
    if vc.size <= p.max_levels_listed: print(vc.to_dict())

print("kept-samples table rows", len(kp), "| keep", int(kp["keep"].sum()), "| reasons:", kp.loc[~kp["keep"], "reason"].value_counts().to_dict())
A = set(an.participant_id)
print("analysable RNA people", len(A), "| with any curves", len(A & pc), "| with ok curves", len(A & po), "| with baseline CGM", len(A & pb))
print("funnel kept(", len(kept), ") -> +baseline CGM", len(kept & pb), "-> +ok dinner curves", len(kept & pb & po))
print("kept with ok curves but no baseline CGM:", len((kept & po) - pb), "| kept with baseline CGM but no ok curve:", len((kept & pb) - po))
bk = an.set_index("participant_id").batch.astype(str)
ex = kp[~kp["keep"]].participant_id.astype(str)
print("excluded people per batch (top 5):", bk.reindex(ex).value_counts().head(p.top_batches).to_dict())

pd.DataFrame({"participant_id": sorted(ids)}).to_csv(rule.output.cohort, index=False)
print("written cohort:", len(ids), "persons")
