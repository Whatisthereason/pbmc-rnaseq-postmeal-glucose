# Are the samples who we think they are? RNA sex (XIST, a female gene, against Y-chromosome genes) against the record.
import numpy as np
import pandas as pd

from lib.rule import load
from lib.hpp import read_csv

rule = load()
FEMALE, MALE = rule.params.female_genes, rule.params.male_genes
panel = FEMALE + MALE + rule.params.purity_genes + rule.params.biology_genes
people = read_csv(rule.input.analysable).reset_index(drop=True)
counts = read_csv(rule.input.panel_counts)
assert counts["participant_id"].tolist() == people["participant_id"].tolist(), "panel rows are not the analysable people"
raw = counts.reindex(columns=panel).fillna(0).astype(float)   # genes not in the data = 0

# CPM uses the library size of the FULL matrix, so these values equal what we would get
# by normalising all genes and then picking these.
cpm = raw.div(people["library_size"].astype(float).to_numpy(), axis=0) * 1e6

sex = pd.DataFrame({
    "participant_id": people["participant_id"],
    "recorded_sex": people["recorded_sex"],
    "female_cpm": cpm[FEMALE].sum(axis=1),
    "male_cpm": cpm[MALE].sum(axis=1),
})
score = (np.log2(sex["male_cpm"] + 1) - np.log2(sex["female_cpm"] + 1)).to_numpy(dtype=float)
sex["inferred_sex"] = np.select([score > 1, score < -1], ["Male", "Female"], "unclear")
sex["mismatch"] = (sex["inferred_sex"] != "unclear") & sex["recorded_sex"].notna() \
                  & (sex["inferred_sex"] != sex["recorded_sex"])
print(pd.crosstab(sex["recorded_sex"].fillna("missing"), sex["inferred_sex"]))
mismatch_rate = sex["mismatch"].sum() / max(sex["recorded_sex"].notna().sum(), 1)
print(f"sex mismatches: {sex['mismatch'].sum()} ({mismatch_rate:.2%})")
sex.to_csv(rule.output.sex_check, index=False)
