# DNA sex for the analysable people, from 014-human_genetics (low-pass whole-genome sequencing).
# Runs in env pheno (needs pheno_utils).
# Fields (knowledgebase.pheno.ai/datasets/014-human_genetics.html):
#   genetic_sex                   DNA sex from the share of reads on X and Y (coding not documented)
#   chr_x_proportion, chr_y_proportion
#   sample_qc_gender_match_check  HPP's own check of DNA sex against the record
# Output: one row per analysable person; missing = no DNA data. Prints counts only.
from pheno_utils import PhenoLoader

from lib.rule import load
from lib.hpp import fix_ids, read_csv

rule = load()
FIELDS = rule.params.dna_fields
people = read_csv(rule.input.analysable)[["participant_id"]]
pl = PhenoLoader("human_genetics")
g = fix_ids(pl[FIELDS].reset_index())
have = [f for f in FIELDS if f in g.columns]       # documented fields may be absent
print("fields documented but not loaded:", sorted(set(FIELDS) - set(have)) or "none")
print("genetics rows:", len(g), "| people:", g["participant_id"].nunique())
print("rows per person:", g.groupby("participant_id").size().value_counts().to_dict())

# One row per person: if a person has several, keep the last (the dictionary has no
# version field in these columns, so later rows are assumed to be newer releases)
g = g.drop_duplicates("participant_id", keep="last")
out = people.merge(g[["participant_id"] + have], on="participant_id", how="left")
for f in have:
    out[f] = out[f].astype(str).where(out[f].notna()) if out[f].dtype.name in ("category", "object") else out[f]
print("analysable people:", len(out), "| with DNA data:", int(out["genetic_sex"].notna().sum()))
print("\ngenetic_sex values:\n", out["genetic_sex"].value_counts(dropna=False).to_string())
if "sample_qc_gender_match_check" in have:
    print("\nsample_qc_gender_match_check values:\n",
          out["sample_qc_gender_match_check"].astype(str).value_counts(dropna=False).to_string())
print("\nchr_y_proportion by genetic_sex (median, 1st and 99th percentile):")
print(out.groupby("genetic_sex")["chr_y_proportion"].quantile([0.01, 0.5, 0.99]).unstack().to_string())
out.to_csv(rule.output.genetics, index=False)
