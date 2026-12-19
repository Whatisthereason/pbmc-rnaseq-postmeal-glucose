# Positive control: do the deconvolved cell types show KNOWN immunology?
# Expectations and pass rule fixed BEFORE running, in config (cells, pass_min_expected):
#   age:  naive CD8 T down, all CD8 T down, naive CD4 T down, NK up  [Marquez 2020; Chang 2024; Fang 2023]
#   sex (female minus male): naive CD4 T up, NK down  [Marquez 2020; Huang 2021; Chang 2024]
#   descriptive only: monocytes (male higher mainly <50, Bongen 2019), B, plasma (female higher, Huang 2021)
#   PASS for a method: >= pass_min_expected of its scored tests have the 95 % CI on the expected side (pooled),
#   none on the opposite side, and the signs agree in both chemistries.
# Model: rank-inverse-normal(y) ~ age/10 + female + BMI/5 + C(batch); per chemistry and pooled (batch nests
# chemistry). BMI effects are printed but not scored for cell types.
# Measured blood counts get the same model without batch. CMV status is unmeasured.
# Output: cells_age_sex (every printed statistic, full precision).
import re

import numpy as np

from lib.composition_stats import read_table, rin_ols, write_stats
from lib.iobr_lm22 import read_cibersort
from lib.rule import load

rule = load()
inp, par = rule.input, rule.params
CH = "cdna_library_change"
TERMS = ["age10", "female", "bmi5"]
rows = []

P = read_table(inp.analysable, ["participant_id", "age", "recorded_sex", "batch"])
keep = read_table(inp.keep, ["participant_id", "keep"])["keep"]
P = P.loc[keep.index[keep], ["age", "recorded_sex", "batch"]].copy()
P = P.join(read_table(inp.anthro, ["participant_id", par.bmi_field])[par.bmi_field].rename("bmi"))
P["batch"] = P["batch"].astype(str)
P[CH] = np.where(P["batch"] >= par.tde1_first_batch, "TDE1", "Nextera")
P["female"] = (P["recorded_sex"] == "Female").astype(float)
P["age10"] = P["age"] / 10
P["bmi5"] = P["bmi"] / 5


def fit(d, y, method, quantity, subset, batch=True):
    res, n = rin_ols(d, y, "age10 + female + bmi5" + (" + C(batch)" if batch else ""), TERMS)
    rows.extend(dict(check="age_sex", method=method, quantity=quantity, subset=subset, statistic="coef_" + t,
                     value=b, ci_lo=lo, ci_hi=hi, n=n) for t, (b, lo, hi) in res.items())
    return res, n


def txt(res, n):
    return "  ".join(f"{t[:3]} {b:+.2f} [{lo:+.2f},{hi:+.2f}]" for t, (b, lo, hi) in res.items()) + f" n={n}"


def side(b, lo, hi, exp):
    return "pass" if (exp == "-" and hi < 0) or (exp == "+" and lo > 0) else ("OPPOSITE" if (exp == "-" and lo > 0) or (exp == "+" and hi < 0) else "ns")


young, old = f"age<{par.age_split}", f"age>={par.age_split}"
for meth in ["abis", "cibersort"]:   # cibersort: IOBR's CIBERSORT, LM22 cell-type names
    E = read_table(inp.abis, ["participant_id"]) if meth == "abis" else read_cibersort(inp.cibersort, inp.lm22_signature)
    print(f"\n== {meth.upper()}: SD per 10 y of age; female minus male; per 5 kg/m2 BMI; 95 % CI")
    score = []
    for name, (ra, rl, ea, es) in vars(par.cells).items():
        pat = ra if meth == "abis" else rl
        cols = [c for c in E.columns if pat and re.search(pat, c, re.I) and not re.search("dendritic", c, re.I)]
        if not cols:
            continue
        D = P.join(E[cols].sum(axis=1).rename("y"), how="inner")
        print(f"{name:<10} expect age {ea or '.'} sex {es or '.'} | {cols}")
        per = {}
        for p, d in D.groupby(CH):
            per[p], n = fit(d, "y", meth, name, p); print(f"   {p:<8} {txt(per[p], n)}")
        pooled, n = fit(D, "y", meth, name, "pooled"); print(f"   {'pooled':<8} {txt(pooled, n)}")
        if name == "monocytes":
            for lab, d in [(young, D[D["age"] < par.age_split]), (old, D[D["age"] >= par.age_split])]:
                print(f"   {lab:<8} {txt(*fit(d, 'y', meth, name, lab))}")
        for t, exp in [("age10", ea), ("female", es)]:
            if exp:
                same = all(np.sign(per[p][t][0]) == (1 if exp == "+" else -1) for p in per)
                score.append((f"{name} {t}", side(*pooled[t], exp), same))
                rows.append(dict(check="score", method=meth, quantity=f"{name} {t}", subset=score[-1][1],
                                 statistic="signs_agree_by_chemistry", value=float(same)))
    k = sum(s == "pass" for _, s, _ in score); bad = sum(s == "OPPOSITE" for _, s, _ in score)
    verdict = k >= par.pass_min_expected and bad == 0 and all(c for *_, c in score)
    print(f"-- {meth.upper()} scored tests: " + "; ".join(f"{a}: {s}{'' if c else ' (signs differ by chemistry)'}" for a, s, c in score))
    print(f"-- {meth.upper()} PASS: {verdict}  ({k}/{len(score)} on expected side, {bad} opposite)")
    rows += [dict(check="score", method=meth, quantity="PASS", statistic="pass", value=float(verdict)),
             dict(check="score", method=meth, quantity="PASS", statistic="n_expected_side", value=k, n=len(score)),
             dict(check="score", method=meth, quantity="PASS", statistic="n_opposite", value=bad, n=len(score))]

print("\n== measured blood counts (016, within", par.cbc_window_days, "d; no batch term)")
C = read_table(inp.blood_counts, ["participant_id", "mono_share"])
D = P.join(C.drop(columns=[c for c in ["period", CH] if c in C]), how="inner")
for v in [c for c in C.columns if c.startswith("bt__") or c == "mono_share"]:
    print(f"{v:<34} {txt(*fit(D, v, 'measured', v, 'all', batch=False))}")
for lab, d in [(f"<{par.age_split}", D[D["age"] < par.age_split]), (f">={par.age_split}", D[D["age"] >= par.age_split])]:
    print(f"mono_share, age {lab:<4}: female {txt(*fit(d, 'mono_share', 'measured', 'mono_share', 'age' + lab, batch=False)).split('fem')[1]}")
write_stats(rows, rule.output.stats)
