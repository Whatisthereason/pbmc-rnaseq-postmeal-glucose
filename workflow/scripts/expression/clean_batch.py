# Drop samples whose RNA does not fit the record, then check batches.
# 1. Exclude people whose RNA sex disagrees with the record, is unclear, or looks like a
#    mixture (female and male genes both clearly expressed): the RNA may be someone else's.
#    Also exclude the sequencing groups listed in params excluded_groups.
# 2. Batch check:
#    a. Do the people flagged by the sex rules cluster in some batches or pools? An error
#       during plate or pool handling would put several in one place.
#    b. On the people kept: how much of PC1 and of rough cell-type scores does batch explain,
#       and do batches with more T/NK signal have less monocyte signal? Opposite movement
#       points to different cell make-up; all scores moving together points to a technical shift.
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

from lib.draw_time import local_time
from lib.rule import load

rule = load()
p, inp = rule.params, rule.input
ids = {"participant_id": str, "batch": str, "pool": str}
sex = pd.read_csv(inp.sex_check, dtype=ids).set_index("participant_id")
people = pd.read_csv(inp.analysable, dtype=ids).set_index("participant_id")
pcs = pd.read_csv(inp.pcs, dtype=ids).set_index("participant_id")
sf = pd.read_csv(inp.size_factors, dtype=ids).set_index("participant_id")["size_factor"]
counts = pd.read_csv(inp.counts, index_col="participant_id", dtype=ids)
assert sex["mismatch"].dtype == bool, "mismatch column is not True/False"
assert set(sex.index) <= set(people.index), "sex check has people who are not analysable"

# 1. Exclusions (a person can meet several rules; the first in this order is reported)
log_f = np.log2(sex["female_cpm"] + 1)
log_m = np.log2(sex["male_cpm"] + 1)
rules = {"RNA sex disagrees with record": sex["mismatch"].astype(bool),
         "RNA sex unclear": sex["inferred_sex"] == "unclear",
         "possible mixture": (log_f > p.mixture_xist_log2) & (log_m > p.mixture_y_log2)}
flagged = pd.concat(rules.values(), axis=1).any(axis=1)
grp = people.loc[sex.index, ["batch", "pool"]].astype(str)
excluded = pd.Series(False, index=sex.index)
for b, pools in vars(p.excluded_groups).items():
    in_b = grp["batch"] == b
    excluded |= in_b if pools == "all" else in_b & grp["pool"].isin(pools)
rules = {"excluded sequencing group": excluded, **rules}
reason = pd.Series("", index=sex.index)
for name, hit in reversed(list(rules.items())):
    reason[hit] = name
for name, hit in rules.items():
    print(f"{name:<32} {int(hit.sum()):>5}")
keep = pd.DataFrame({"keep": reason == "", "reason": reason, "flagged": flagged})
print("flagged by the sex rules:", int(flagged.sum()))
print("excluded (any rule):", int((~keep["keep"]).sum()), "| kept:", int(keep["keep"].sum()))
keep.reset_index().to_csv(rule.output.keep, index=False)

# 2a. Do the people flagged by the sex rules cluster by batch or pool? One-sided binomial
#     test per group against the overall flag rate, Benjamini-Hochberg across groups.
d = people[["batch", "pool"]].astype(str).join(keep)
rate = d["flagged"].mean()
for level in ["batch", "pool"]:
    g = d.groupby(level)["flagged"].agg(people="size", excluded="sum")
    g["p"] = [stats.binomtest(int(e), int(n), rate, alternative="greater").pvalue
              for n, e in zip(g["people"], g["excluded"])]
    g["q"] = stats.false_discovery_control(g["p"])
    print(f"\nflagged by {level}: {len(g)} groups, overall rate {rate:.1%}; groups with q < 0.05:")
    print(g[g["q"] < 0.05].to_string() if (g["q"] < 0.05).any() else "  none")
    print(f"  most flagged in one {level}: {g['excluded'].max()} of {g.loc[g['excluded'].idxmax(), 'people']}")

# 2b. Rough cell-type scores: mean z-score of log2 normalised counts of a few marker genes
k = keep.loc[counts.index, "keep"].to_numpy()
scores = pd.DataFrame(index=counts.index)
for cell, genes in vars(p.cell_score_genes).items():
    have = [g for g in genes if g in counts.columns]
    if not have:
        print(f"score {cell:<10} skipped: none of {genes} in the matrix")
        continue
    x = np.log2(counts[have].div(sf.loc[counts.index], axis=0) + 1)
    scores[cell] = ((x - x.mean()) / x.std()).mean(axis=1)
    print(f"score {cell:<10} genes used: {have}")
s = scores.join(pcs[["PC1", "PC2", "PC3", "batch"]])[k]
s["batch"] = s["batch"].astype(str)


def r2_batch(v):
    fitted = s.groupby("batch")[v].transform("mean")
    return 1 - ((s[v] - fitted) ** 2).sum() / ((s[v] - s[v].mean()) ** 2).sum()


cols = ["PC1", "PC2", "PC3"] + list(scores.columns)
print("\nshare of variance explained by batch (people kept):")
print(pd.Series({c: r2_batch(c) for c in cols}).round(2).to_string())
print("\ncorrelation of the scores with PC1 (people kept, Spearman):")
print(s[list(scores.columns)].corrwith(s["PC1"], method="spearman").round(2).to_string())

# Per-batch table: size, exclusions, QC failures, dates, medians
ts = local_time(people["collection_timestamp"], p.timezone)
qc = pd.read_csv(inp.baseline_qc, dtype=ids)
assert qc["qc_pass"].dtype == bool, "qc_pass column is not True/False"
tab = d.groupby("batch").agg(people=("keep", "size"), flagged=("flagged", "sum"),
                             excluded=("keep", lambda k: int((~k).sum())))
tab["qc_fail_%"] = (100 * (1 - qc.groupby("batch")["qc_pass"].mean())).round(1)   # all baseline samples
tab["first_draw"] = ts.groupby(people["batch"].astype(str)).min().dt.strftime("%Y-%m")
tab["last_draw"] = ts.groupby(people["batch"].astype(str)).max().dt.strftime("%Y-%m")
tab = tab.join(s.groupby("batch")[cols].median().round(2))
print("\nper batch (medians over people kept):")
print(tab.to_string())
print("\nacross batches (Spearman of batch medians):")
for a, b in [("T cells", "monocytes"), ("NK cells", "monocytes"), ("T cells", "NK cells"), ("PC1", "T cells"), ("PC1", "monocytes")]:
    if a not in tab or b not in tab:
        continue
    rho, pval = stats.spearmanr(tab[a], tab[b], nan_policy="omit")
    print(f"  {a:<9} vs {b:<9} rho {rho:+.2f}  p {pval:.2g}")
tab.reset_index().to_csv(rule.output.batches, index=False)

# Figure: per batch, in batch order (batch names are dates)
order = sorted(s["batch"].unique())
fig, axes = plt.subplots(4, 1, figsize=(max(10, 0.35 * len(order)), 13), sharex=True)
axes[0].bar(range(len(order)), tab.loc[order, "excluded"], color="#C0392B")
axes[0].set_ylabel("people excluded")
for a, v in zip(axes[1:], [c for c in ["PC1", "T cells", "monocytes"] if c in s]):
    a.boxplot([s.loc[s["batch"] == b, v] for b in order], positions=range(len(order)),
              widths=0.6, showfliers=False)
    a.set_ylabel(v if v == "PC1" else f"{v} score")
    a.axhline(s[v].median(), color="grey", lw=0.8, ls=":")
axes[-1].set_xticks(range(len(order)), order, rotation=90, fontsize=7)
axes[0].set_title("Exclusions, PC1 and cell-type scores by sequencing batch", loc="left", fontweight="bold")
fig.tight_layout(); fig.savefig(rule.output.fig_batch_check, dpi=200)
print("saved figure batch check")
