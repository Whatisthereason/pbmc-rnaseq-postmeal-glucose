# Pilot people and the paths of their read files. The pilot set is shared by TRUST4 and HERV:
# a fixed number of kept people per cDNA-library chemistry x recorded sex, drawn with a fixed seed.
# Runs in env pheno (needs pheno_utils), where the pilot draw was first made.
# Output: one row per pilot person. Prints counts, file sizes and path patterns
# with all digits masked. No ids.
import os
import re
import numpy as np
from pheno_utils import PhenoLoader

from lib.rule import load
from lib.hpp import as_text, fix_ids, read_csv

rule = load()
KEY = rule.params.key
P = read_csv(rule.input.analysable)
keep = read_csv(rule.input.keep).set_index("participant_id")["keep"]
assert keep.dtype == bool, "keep column is not boolean"
P = P[P["participant_id"].isin(keep.index[keep])].sort_values("participant_id").reset_index(drop=True)
print("pilot seed:", rule.params.pilot_seed)
P["chemistry"] = np.where(P["batch"].astype(str) >= rule.params.tde1_first_batch, "TDE1", "Nextera")
pilot = (P.groupby(["chemistry", "recorded_sex"], group_keys=False)
          .sample(n=rule.params.pilot_per_group, random_state=rule.params.pilot_seed)
          .sort_values(["chemistry", "recorded_sex", "participant_id"]).reset_index(drop=True))
print("kept people:", len(P), "| pilot people:", len(pilot))
print(pilot.groupby(["chemistry", "recorded_sex"]).size().to_string())
# Is the pilot typical in sequencing depth? (median library size, million counts)
print("median library size, million: pilot %.2f | all kept %.2f" % (pilot["library_size"].median() / 1e6, P["library_size"].median() / 1e6))
out = as_text(pilot[KEY + ["chemistry", "recorded_sex"]].copy(), KEY)

pl = PhenoLoader("rna_seq")
for f in rule.params.file_fields:
    try:
        t = fix_ids(pl[[f]].reset_index())
    except Exception as err:
        print(f"\n{f}: NOT LOADED ({type(err).__name__})")
        continue
    keys = [k for k in KEY if k in t.columns]
    t = as_text(t.dropna(subset=[f]).copy(), keys).drop_duplicates(keys)
    out = out.merge(t[keys + [f]], on=keys, how="left")
    out[f] = out[f].astype(str).where(out[f].notna())
    p = out[f].dropna()
    exists = p.map(os.path.exists)
    print(f"\n{f}: rows in table {len(t)} | merged on {keys}")
    print(f"  pilot people with a path: {len(p)} of {len(out)} | file exists: {int(exists.sum())}")
    print("  path patterns:", p.map(lambda s: re.sub(r"\d+", "#", s)).value_counts().head(3).to_dict())
    if exists.any():
        gb = p[exists].map(os.path.getsize) / 1e9
        print("  size GB: min %.2f, median %.2f, max %.2f, total %.1f" % (gb.min(), gb.median(), gb.max(), gb.sum()))

out.to_csv(rule.output.pilot_paths, index=False)
