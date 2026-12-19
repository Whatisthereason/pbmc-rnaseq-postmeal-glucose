# Feasibility verdict against thresholds fixed in advance (QC failures, sex mismatches, core genes robust),
# the 2x2 slide (one panel per feasibility question) and the PBMC purity figure.
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

from lib.rule import load
from lib.hpp import read_csv

rule = load()
prm = rule.params
qc = read_csv(rule.input.baseline_qc)
sex = read_csv(rule.input.sex_check)
det = read_csv(rule.input.detectability)
people = read_csv(rule.input.analysable).reset_index(drop=True)
counts = read_csv(rule.input.panel_counts)
assert counts["participant_id"].tolist() == people["participant_id"].tolist(), "panel rows are not the analysable people"
assert sex["mismatch"].dtype == bool and qc["qc_pass"].dtype == bool, "flag columns are not boolean"

# 4. Verdict against the thresholds fixed in advance
qc_fail_rate = 1 - qc["qc_pass"].mean()
mismatch_rate = sex["mismatch"].sum() / max(sex["recorded_sex"].notna().sum(), 1)
core = det.set_index("gene").loc[prm.core_genes, "category"]
print("\nCHECKS (thresholds fixed in advance)")
print("QC failures      ", f"{qc_fail_rate:.1%}", "PASS" if qc_fail_rate <= prm.max_qc_fail else "WORRY")
n_recorded = sex["recorded_sex"].notna().sum()
if n_recorded == 0:
    print("sex mismatches    NOT ASSESSED - no recorded sex was linked (check rule ingest_samples)")
else:
    print("sex mismatches   ", f"{mismatch_rate:.2%} of {n_recorded} with recorded sex",
          "PASS" if mismatch_rate <= prm.max_sex_mismatch else "WORRY")
print("core genes robust", core.to_dict(), "PASS" if (core == "robust").all() else "WORRY")

# 5. The 2x2 slide: one panel per feasibility question
steps = pd.concat([read_csv(rule.input.ingest_counts), read_csv(rule.input.qc_counts)], ignore_index=True)
cut = read_csv(rule.input.thresholds).set_index("metric").loc["library_size", "threshold"]
colors = {"robust": "#2E7D32", "low": "#F9A825", "sparse": "#C0504D", "not in data": "#BDBDBD"}

fig, ax = plt.subplots(2, 2, figsize=(11, 8))

a = ax[0, 0]                                        # Q1 enough data?
y = range(len(steps))[::-1]
a.barh(y, steps["people"], color="#2E5597")
a.set_yticks(list(y), steps["step"], fontsize=8)
for yi, (p, s) in zip(y, zip(steps["people"], steps["samples"])):
    a.text(p, yi, f"  {p:,} people ({s:,} samples)", va="center", fontsize=7)
a.set_xlim(0, steps["people"].max() * 1.6)
a.set_title("1  Is there enough data?", loc="left", fontweight="bold")

a = ax[0, 1]                                        # Q2 good quality?
a.hist(np.log10(qc["library_size"].clip(lower=1)), bins=60, color="#2E5597")
a.axvline(np.log10(cut), color="red", linestyle="--", label="QC threshold (fixed in advance)")
a.set_xlabel("log10 library size")
a.legend(fontsize=7, frameon=False)
a.set_title("2  Is the data good quality?", loc="left", fontweight="bold")

a = ax[1, 0]                                        # Q3 right people?
for s, c in [("Female", "#C0504D"), ("Male", "#2E5597")]:
    d = sex[(sex["recorded_sex"] == s) & ~sex["mismatch"]]
    a.scatter(np.log2(d["female_cpm"] + 1), np.log2(d["male_cpm"] + 1), s=6, alpha=0.5,
              color=c, label=f"recorded {s.lower()}")
d = sex[sex["recorded_sex"].isna()]                 # no recorded sex: grey
a.scatter(np.log2(d["female_cpm"] + 1), np.log2(d["male_cpm"] + 1), s=6, alpha=0.5,
          color="grey", label=f"no recorded sex (n={len(d)})")
d = sex[sex["mismatch"]]
a.scatter(np.log2(d["female_cpm"] + 1), np.log2(d["male_cpm"] + 1), s=40, facecolors="none",
          edgecolors="black", label=f"mismatch (n={len(d)})")
a.set_xlabel("log2(XIST CPM + 1)  female gene")
a.set_ylabel("log2(Y genes CPM + 1)  male genes")
a.legend(fontsize=7, frameon=False)
a.set_title("3  Are the samples who we think they are?", loc="left", fontweight="bold")

a = ax[1, 1]                                        # Q4 measurable biology?
d = det[det["gene"].isin(prm.biology_genes)].sort_values("median_count")
a.barh(d["gene"], np.log10(d["median_count"] + 1), color=d["category"].map(colors))
a.axvline(np.log10(prm.robust_median + 1), color="grey", linestyle=":")
a.tick_params(axis="y", labelsize=7)
a.set_xlabel("log10(median raw count + 1)")
a.legend(handles=[Patch(color=colors[n], label=n) for n in ["robust", "low", "sparse"]],
         fontsize=7, frameon=False, loc="lower right")
a.set_title("4  Can we measure our biology?", loc="left", fontweight="bold")

fig.tight_layout()
fig.savefig(rule.output.slide, dpi=200)

# Purity markers: other blood cells that should be rare in PBMC (CPM with the full-matrix library size)
raw = counts.reindex(columns=prm.purity_genes).fillna(0).astype(float)
cpm = raw.div(people["library_size"].astype(float).to_numpy(), axis=0) * 1e6
fig, a = plt.subplots(figsize=(5, 3.5))
a.boxplot([np.log10(cpm[g] + 1) for g in prm.purity_genes], flierprops={"markersize": 2})
a.set_xticks(range(1, len(prm.purity_genes) + 1), prm.purity_genes)
a.set_ylabel("log10(CPM + 1)")
a.set_title("PBMC purity markers", loc="left", fontweight="bold")
fig.tight_layout()
fig.savefig(rule.output.purity, dpi=200)
