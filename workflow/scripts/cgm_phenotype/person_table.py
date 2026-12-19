"""Rule cgm_person_table: one row per person with mixed-model person
effects (BLUPs), sequencing batch, RNA-draw date, typical dinner date, CGM device, age, sex, BMI and two HbA1c
summaries. Row order = BLUP table order (the bootstraps downstream depend on it)."""
import json

import numpy as np
import pandas as pd
from lib.cgm_phenotype import persons_with_covariates
from lib.draw_time import local_time
from lib.rule import load

rule = load()
# default float parser, as the earlier analysis read this file (the other reads use round_trip: exact doubles across rules)
bl = pd.read_csv(rule.input.blups, dtype={"participant_id": str})
cl = pd.read_parquet(rule.input.clinical, columns=["participant_id", "age", "sex", "bmi", "hba1c_median_history", "hba1c_history"])
an = pd.read_csv(rule.input.analysable, dtype={"participant_id": str, "batch": str}, float_precision="round_trip")
cv = pd.read_parquet(rule.input.curves, columns=["participant_id", "date"])
cg = pd.read_parquet(rule.input.cgm, columns=["participant_id", "cgm_device_type"])
if bl["participant_id"].duplicated().any() or not any(c.startswith("blup_") for c in bl.columns):
    raise ValueError("person_blups.csv: expected one row per person and blup_* columns")

cp = cl.drop_duplicates("participant_id").copy()
cp["participant_id"] = cp["participant_id"].astype(str)
cp["sex"] = cp["sex"].astype(str).where(cp["sex"].notna())  # sex only enters as text levels; keep "1" from becoming "1.0" after the left merge
pj = lambda v: json.loads(v) if isinstance(v, str) else v
# hb_last: value of the latest year in the yearly-median history; hb_med: median of all HbA1c values (agent's proxies)
cp["hb_last"] = cp["hba1c_median_history"].map(lambda v: (lambda d: d[sorted(d)[-1]] if d else np.nan)(pj(v)))
cp["hb_med"] = cp["hba1c_history"].map(lambda v: (lambda d: float(np.median(list(d.values()))) if d else np.nan)(pj(v)))

an2 = an[["participant_id", "batch", "collection_timestamp"]].drop_duplicates("participant_id")
cvd = cv.copy()
cvd["participant_id"] = cvd["participant_id"].astype(str)
cvd["date"] = pd.to_datetime(cvd["date"])
dd = cvd.groupby("participant_id")["date"].agg(lambda s: s.sort_values().iloc[len(s) // 2]).rename("dinner_date").reset_index()
cgd = cg.copy()
cgd["participant_id"] = cgd["participant_id"].astype(str)
cgd = cgd.drop_duplicates("participant_id")

P = (bl.merge(an2, on="participant_id")
     .merge(cp[["participant_id", "age", "sex", "bmi", "hb_last", "hb_med"]], on="participant_id", how="left", indicator="in_clinical")
     .merge(dd, on="participant_id", how="left").merge(cgd, on="participant_id", how="left"))
P["in_clinical"] = P["in_clinical"] == "both"
# collection_timestamp comes from a CSV with +02:00/+03:00 offsets: parse through UTC back to local time, as in the earlier analysis (2026-12-17)
P["rna_date"] = local_time(P.pop("collection_timestamp"), rule.params.timezone)
# Labels computed over all persons at once, as in the earlier analysis (a missing date turns months into "5.0"-style text)
P["dq"] = P["dinner_date"].dt.to_period("Q").astype(str)
P["rq"] = P["rna_date"].dt.to_period("Q").astype(str)
P["mon"] = P["dinner_date"].dt.month.astype(str)
P["dev"] = P["cgm_device_type"].astype(str)
print("blup persons", len(bl), "| with batch", len(P), "| with clinical row", int(P["in_clinical"].sum()),
      "| with age/sex/bmi", int(P["in_clinical"].sum() - P.loc[P["in_clinical"], ["age", "sex", "bmi"]].isna().any(axis=1).sum()))
P.to_csv(rule.output.table, index=False)
Pm = persons_with_covariates(P)
Pm[["participant_id"] + [c for c in P.columns if c.startswith("blup_")] + ["batch", "age", "sex", "bmi", "rna_date", "dinner_date",
    "cgm_device_type", "dq", "rq", "mon", "dev"]].to_csv(rule.output.persons_covariates, index=False)
print("persons with BLUPs, batch, age, sex and BMI:", len(Pm))
