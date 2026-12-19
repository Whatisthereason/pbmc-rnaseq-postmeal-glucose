# DNA sex against RNA sex and the recorded sex. Three independent readings of sex for each person:
#   record (questionnaire), RNA (XIST vs Y genes, rule qc_sex_check), DNA (014-human_genetics, rule ingest_genetics).
# When the record and the RNA disagree, DNA tells which one is wrong:
#   DNA = record, RNA differs  -> the RNA came from someone else
#   DNA = RNA, record differs  -> the record is wrong; the RNA is the person's own
# Groups: the excluded sequencing groups (module expression) versus all other groups.
# Output: per person dna_sex, verdict, group. Prints counts only.
import numpy as np
import pandas as pd

from lib.rule import load
from lib.hpp import read_csv

rule = load()
DNA_SEX_CODING = dict(rule.params.dna_sex_coding)
sex = read_csv(rule.input.sex_check).set_index("participant_id")[["recorded_sex", "inferred_sex"]]
keep = read_csv(rule.input.keep).set_index("participant_id")[["keep", "reason", "flagged"]]
dna = read_csv(rule.input.genetics).set_index("participant_id")
assert keep["flagged"].dtype == bool, "flagged column is not boolean"
d = sex.join(keep).join(dna[["genetic_sex", "chr_y_proportion"]])
d["dna_sex"] = pd.to_numeric(d["genetic_sex"], errors="coerce").map(DNA_SEX_CODING)
d["group"] = np.where(d["reason"] == "excluded sequencing group", "excluded groups", "other groups")
d["rna_sex"] = d["inferred_sex"]

rec, rna, dsx = d["recorded_sex"], d["rna_sex"], d["dna_sex"]
d["verdict"] = np.select(
    [dsx.isna(),
     rna == "unclear",
     (rec == rna) & (rna == dsx),
     (dsx == rec) & (rna != rec),
     (dsx == rna) & (rec != rna),
     (rec == rna) & (dsx != rna)],
    ["no DNA data",
     "RNA sex unclear",
     "all three agree",
     "RNA from someone else (DNA = record)",
     "record wrong (DNA = RNA)",
     "DNA differs from record and RNA"],
    "other")
print("people:", len(d), "| with DNA sex:", int(dsx.notna().sum()))
print("\nverdict by group:")
print(pd.crosstab(d["verdict"], d["group"], margins=True).to_string())
print("\nverdict among people flagged by the sex rules of module expression:")
print(pd.crosstab(d.loc[d["flagged"], "verdict"], d.loc[d["flagged"], "group"], margins=True).to_string())
print("\nrecorded x DNA sex (people with both):")
print(pd.crosstab(rec, dsx).to_string())
print("\nRNA x DNA sex (people with both):")
print(pd.crosstab(rna, dsx).to_string())
d[["dna_sex", "verdict", "group"]].reset_index().to_csv(rule.output.dna_sex, index=False)
