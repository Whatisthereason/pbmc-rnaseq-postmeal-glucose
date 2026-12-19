# Is every IOBR table attached to the right people?
# 2026-12-17: the xCell part (2), the comparison with our nu-SVR (4) and the tables xcell, timer, estimate, ips were
# removed with those rules; parts 1 and 3 are unchanged.
# Why: in stage iobr_check the xCell scores showed no relation to anything: measured monocytes, age, sex, chemistry.
# Two explanations: (a) the scores carry no information in this cohort; (b) the rows of the table belong to
# other people than their participant_id says (an error in the IOBR run). A table with (b) must not be passed on.
# Test, the same for all tables: over all columns of a table, the strongest rank correlation with sex,
# age, chemistry and library size. Reading, fixed before the run (2,449 people: one rho has a standard error
# of 0.02, and the largest of a few hundred chance values stays below 0.08):
#   some column with |rho| >= attached_rho                -> the rows are attached to the right people;
#   all columns with |rho| <  unclear_rho                  -> rows on the wrong people cannot be ruled out;
#   in between                                             -> unclear, report.
# Then, for all methods, the agreement with CIBERSORT for monocytes, CD8 T cells and NK cells.
# Output: stats (every printed statistic).
import re

from scipy import stats

from lib.composition_stats import read_table, write_stats
from lib.rule import load

rule = load()
inp, par = rule.input, rule.params
CELLS = {m: tuple(v) for m, v in vars(par.cell_columns).items()}   # method: columns for monocytes, CD8 T, NK
rows = []

keep = read_table(inp.keep, ["participant_id", "keep"])["keep"]
P = read_table(inp.analysable, ["participant_id", "age", "recorded_sex", "batch", "library_size"]).loc[
    keep.index[keep], ["age", "recorded_sex", "batch", "library_size"]].copy()
P["female"] = (P["recorded_sex"] == "Female").astype(float)
P["TDE1"] = (P["batch"].astype(str) >= par.tde1_first_batch).astype(float)
P["library_size"] = P["library_size"].astype(float)
COVARIATES = ["female", "age", "TDE1", "library_size"]

print(f"1. strongest rank correlation of any column with each covariate ({len(P)} people); column name in brackets")
tables = {}
for m in par.iobr_tables:
    t = read_table(getattr(inp, m), ["participant_id"])
    t.columns = [c.rsplit("_", 1)[0] for c in t.columns]            # drop the method suffix
    t = tables[m] = t.reindex(P.index)
    varying = t.loc[:, t.nunique() > 1]                              # a constant column has no correlation
    best = {}
    for cov in COVARIATES:
        rho = varying.corrwith(P[cov], method="spearman")
        best[cov] = (rho[rho.abs().idxmax()], rho.abs().idxmax())
        rows.append(dict(check=1, method=m, quantity=best[cov][1], subset=cov, statistic="strongest_spearman", value=best[cov][0]))
    top = max(abs(b[0]) for b in best.values())
    reading = "attached" if top >= par.attached_rho else "CANNOT RULE OUT WRONG PEOPLE" if top < par.unclear_rho else "unclear"
    print(f"   {m:<14}" + " | ".join(f"{cov} {best[cov][0]:+.2f} ({best[cov][1]})" for cov in COVARIATES) + f"  -> {reading}")
    rows.append(dict(check=1, method=m, quantity=reading, subset="all covariates", statistic="largest_abs_spearman", value=top))

print("\n3. agreement with IOBR CIBERSORT, Spearman over all people (sum of the matching columns)")
for k, cell in enumerate(["monocytes", "CD8 T cells", "NK cells"]):
    value = {m: tables[m][[c for c in tables[m].columns if re.search(p[k], c)]].sum(axis=1) for m, p in CELLS.items()}
    line = []
    for m in [m for m in CELLS if m != "cibersort"]:
        r = stats.spearmanr(value["cibersort"], value[m])[0]
        rows.append(dict(check=3, method=m + " vs cibersort", quantity=cell, subset="all kept", statistic="spearman_rho", value=r))
        line.append(f"{m} {r:+.2f}")
    print(f"   {cell:<12}" + ", ".join(line))

write_stats(rows, rule.output.stats)
print("DONE")
