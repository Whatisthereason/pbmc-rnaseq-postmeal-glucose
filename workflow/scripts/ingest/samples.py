# Which RNA-seq samples exist? One row per sequenced sample, with batch, draw time, age and recorded sex.
# Runs in env pheno (needs pheno_utils).
import pandas as pd
from pheno_utils import PhenoLoader

from lib.rule import load
from lib.hpp import fix_ids, count

rule = load()
KEY = rule.params.key
SEX_CODING = dict(rule.params.sex_coding)

pl = PhenoLoader("rna_seq")
steps = []

# 1. Alignment statistics: one row per sequenced sample
star = fix_ids(pl.get("star", flexible=True).reset_index())
print("STAR columns:", star.columns.tolist())

# 2. When the blood was drawn and in which sequencing batch
info = fix_ids(pl[["collection_timestamp", "batch", "pool"]].reset_index())
samples = star.merge(info, on=KEY, how="outer", indicator=True)
print(samples["_merge"].value_counts())           # expect almost everything in 'both'
samples = samples.drop(columns="_merge")
samples["batch"] = samples["batch"].astype(str).str.replace(r"\.0$", "", regex=True)

# 3. Age and sex (this table may not have every key column, so merge on the shared ones)
agesex = fix_ids(pl[["age", "sex"]].reset_index())
keys = [k for k in KEY if k in agesex.columns]
print("age/sex merged on:", keys)
print("raw sex values:\n", agesex["sex"].value_counts(dropna=False))   # confirm the sex coding in config
print("sex stored as:", agesex["sex"].dtype)
# sex may be stored as text or category ("0"/"1"): turn it into numbers first
agesex["recorded_sex"] = pd.to_numeric(agesex["sex"].astype(str), errors="coerce").map(SEX_CODING)
print("recorded sex:\n", agesex["recorded_sex"].value_counts(dropna=False))
samples = samples.merge(agesex[keys + ["age", "recorded_sex"]].drop_duplicates(keys), on=keys, how="left")

# 4. Visits
print(samples["research_stage"].value_counts())
count(steps, "all sequenced samples", samples)
baseline = samples[samples["research_stage"] == rule.params.baseline]
count(steps, "baseline visit", baseline)

# People with more than one baseline sample (resolved in rule qc_flags)
n_per_person = baseline["participant_id"].value_counts()
print("baseline samples per person:\n", n_per_person.value_counts().sort_index())
print("missing values at baseline:\n", baseline[["batch", "collection_timestamp", "age", "recorded_sex"]].isna().sum())

samples.to_csv(rule.output.samples, index=False)
pd.DataFrame(steps).to_csv(rule.output.counts, index=False)
