# How strongly the library chemistry shows in each method's cell estimates.
# Why: stage iobr_check tested the chemistry step only for the monocyte share, the one quantity with a measurement.
# Stage iobr_attached then showed single columns tied to the chemistry (CIBERSORT regulatory T cells: rho +0.73).
# A covariate that mostly encodes the chemistry is of little use, so the choice of the covariate method should
# see every column. Descriptive: there is no measurement for T, B and NK cells, so a difference between the
# chemistries is not proven to be technical; the measured monocyte share differed by d = +0.05.
# Cohen's d, TDE1 minus Nextera, all kept people, for every cell column of the four methods that passed
# stage iobr_check, largest first.
# Output: stats (method, column, Cohen's d).
from lib.composition_stats import cohen_d, read_table, write_stats
from lib.rule import load

rule = load()
inp, par = rule.input, rule.params
rows = []

keep = read_table(inp.keep, ["participant_id", "keep"])["keep"]
tde1 = read_table(inp.analysable, ["participant_id", "batch"]).loc[keep.index[keep], "batch"].astype(str) >= par.tde1_first_batch
print(f"people: {len(tde1)} (TDE1 {int(tde1.sum())}, Nextera {int((~tde1).sum())}); Cohen's d of each column, TDE1 minus Nextera")
for m in par.methods:
    t = read_table(getattr(inp, m), ["participant_id"]).reindex(tde1.index)
    t.columns = [c.rsplit("_", 1)[0] for c in t.columns]                      # drop the method suffix
    t = t.drop(columns=[c for c in par.fit_columns if c in t.columns])
    d = t.apply(lambda col: cohen_d(col[~tde1], col[tde1]))
    d = d[d.abs().sort_values(ascending=False).index]
    print(f"\n{m}: {len(d)} columns; |d| >= {par.large_d} in {int((d.abs() >= par.large_d).sum())}, "
          f"|d| >= {par.small_d} in {int((d.abs() >= par.small_d).sum())}; median |d| {d.abs().median():.2f}")
    print("   " + ", ".join(f"{c} {v:+.2f}" for c, v in d.items()))
    rows += [dict(check="chemistry", method=m, quantity=c, subset="TDE1 - Nextera", statistic="cohen_d", value=v,
                  n=int((~tde1).sum()), n2=int(tde1.sum())) for c, v in d.items()]
write_stats(rows, rule.output.stats)
print("DONE")
