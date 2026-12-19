# Two composition checks before any RNA x CGM model.
# Expectations written BEFORE running:
# A. Is the BMI axis granulocyte contamination? Low-density granulocytes (neutrophils that settle with the
#    mononuclear layer) rise in obesity/inflammation, and SOCS3/PIM1/CISH are high in neutrophils.
#    Neutrophil panel (mean z). If BMI genes are contamination: panel rises with BMI in both chemistries AND
#    their BMI t drops by > 50 % after adding the panel. Prior (low confidence): SOCS3 drops most; CISH/SOCS2
#    (STAT5 targets, lymphocyte-expressed) keep >= 50 %.
# B. Monocytes by sex. Measured monocyte share of PBMC, mono% / (mono% + lymph%), is lower in women
#    (-0.44 SD, stage cells_age_sex), but deconvolution shows no sex gap. Monocyte marker panel: if the measured
#    gap reaches PBMC RNA, female < 0 in both chemistries. Validity: marker score should track measured
#    monocyte share (Spearman > 0.2 in people with a blood count within the window).
# Model: rank-inverse-normal(score) ~ age/10 + female + BMI/5 + C(batch); per chemistry and pooled.
# Gene-level t: OLS on log2(count / size factor + 1), as in the earlier analysis.
# Outputs: bmi_t (BMI t and BH q of every gene, three models), stats (every other printed statistic).
import numpy as np
import pandas as pd
from scipy import stats

from lib.composition_stats import bh, read_table, rin_ols, write_stats
from lib.iobr_lm22 import read_cibersort
from lib.rule import load

rule = load()
inp, par = rule.input, rule.params
CH = "cdna_library_change"
NEUT, MONO, BMI_GENES, PURITY = par.neutrophil_genes, par.monocyte_genes, par.bmi_genes, par.purity_genes
rows = []

keep = read_table(inp.keep, ["participant_id", "keep"])["keep"]
P = read_table(inp.analysable, ["participant_id", "age", "recorded_sex", "batch"]).loc[keep.index[keep], ["age", "recorded_sex", "batch"]]
P = P.join(read_table(inp.anthro, ["participant_id", par.bmi_field])[par.bmi_field].rename("bmi")).dropna()
sf = read_table(inp.size_factors_kept, ["participant_id", "size_factor"])["size_factor"]
C = read_table(inp.counts, ["participant_id"])
ids = P.index.intersection(C.index).intersection(sf.index)
P = P.loc[ids].copy()
P["batch"] = P["batch"].astype(str)
P[CH] = np.where(P["batch"] >= par.tde1_first_batch, "TDE1", "Nextera")
P["female"] = (P["recorded_sex"] == "Female").astype(float)
P["age10"], P["bmi5"] = P["age"] / 10, P["bmi"] / 5
want = NEUT + MONO + BMI_GENES + PURITY
have = [g for g in want if g in C.columns]
G = C.loc[ids, have].astype(float)
miss = [g for g in want if g not in C.columns]
if miss:  # genes dropped by the gene filter of the matrix: read them from the unfiltered counts
    t = pd.concat(chunk[chunk["gene"].isin(miss)] for chunk in pd.read_csv(inp.raw_counts, chunksize=par.raw_chunk_rows))
    t = t.set_index("gene")
    G = G.join(t.T.loc[ids].astype(float))
    print("read from unfiltered counts:", list(t.index), "| absent:", [g for g in miss if g not in t.index])
L = np.log2(G / sf.loc[ids].to_numpy()[:, None] + 1)
for g in NEUT + MONO:
    if g in L:
        print(f"  {g:<7} median count {G[g].median():>7.0f} | zero in {float((G[g] == 0).mean()):.0%}")
z = (L - L.mean()) / L.std()
for lab, panel in [("neutrophil", NEUT), ("monocyte", MONO)]:
    found = [g for g in panel if g in z]
    print(f"{lab} panel genes found: {found}")
    assert len(found) >= par.min_panel_genes, f"{lab} panel: fewer than {par.min_panel_genes} genes found, score not meaningful"
P["neut"] = z[[g for g in NEUT if g in z]].mean(axis=1)
P["mono"] = z[[g for g in MONO if g in z]].mean(axis=1)


def fit(d, y, subset, rhs="age10 + female + bmi5 + C(batch)", terms=("age10", "female", "bmi5")):
    res, n = rin_ols(d, y, rhs, terms)
    rows.extend(dict(check="panel_model", quantity=y, subset=subset, statistic="coef_" + t, value=b, ci_lo=lo, ci_hi=hi, n=n)
                for t, (b, lo, hi) in res.items())
    return "  ".join(f"{t[:6]} {b:+.2f} [{lo:+.2f},{hi:+.2f}]" for t, (b, lo, hi) in res.items()) + f" n={n}"


def rho(x, y, check, quantity, subset, n=None, **kw):
    r = stats.spearmanr(x, y, **kw)[0]
    rows.append(dict(check=check, quantity=quantity, subset=subset, statistic="spearman_rho", value=r, n=n))
    return r


young, old = f"age<{par.age_split}", f"age>={par.age_split}"
for name in ["neut", "mono"]:
    print(f"\n== {name} panel score (SD per 10 y; female - male; per 5 kg/m2)")
    for p, d in P.groupby(CH):
        print(f"  {p:<8} {fit(d, name, p)}")
    print(f"  {'pooled':<8} {fit(P, name, 'pooled')}")
    for lab, d in [(young, P[P["age"] < par.age_split]), (old, P[P["age"] >= par.age_split])]:
        print(f"  {lab:<8} {fit(d, name, lab)}")

print("\n== A. BMI t (pooled, batch dummies): base | + neutrophil panel | + panel + purity genes")
for g in PURITY:
    P["pur_" + g] = z[g] if g in z else 0.0
genes = C.columns
Y = np.log2(C.loc[ids].to_numpy(float) / sf.loc[ids].to_numpy()[:, None] + 1)
del C


def tscan(extra):
    X = pd.get_dummies(P["batch"], drop_first=True, dtype=float)
    X.insert(0, "const", 1.0)
    for c in ["age10", "female", "bmi5"] + extra:
        X[c] = P[c].to_numpy()
    Xm = X.to_numpy()
    XtXi = np.linalg.pinv(Xm.T @ Xm)
    B = XtXi @ Xm.T @ Y
    df = len(P) - np.linalg.matrix_rank(Xm)
    s2 = ((Y - Xm @ B) ** 2).sum(0) / df
    j = X.columns.get_loc("bmi5")
    t = B[j] / np.sqrt(XtXi[j, j] * s2)
    p = 2 * stats.t.sf(np.abs(t), df)
    return t, bh(p)


pur = ["pur_" + g for g in PURITY]
(t0, q0), (t1, q1), (t2, q2) = tscan([]), tscan(["neut"]), tscan(["neut"] + pur)
pd.DataFrame({"gene": genes, "t_base": t0, "q_base": q0, "t_panel": t1, "q_panel": q1,
              "t_panel_purity": t2, "q_panel_purity": q2}).to_csv(rule.output.bmi_t, index=False)
print(f"saved {rule.output.bmi_t}  ({len(genes)} genes)")
for g in BMI_GENES + NEUT:
    if g in genes:
        k = genes.get_loc(g)
        r = rho(P["neut"], L[g], "bmi_gene", g, "all kept")
        print(f"  {g:<7} t {t0[k]:+6.1f} | {t1[k]:+6.1f} | {t2[k]:+6.1f}  kept {t1[k] / t0[k]:.0%} / {t2[k] / t0[k]:.0%}"
              f"  | rho with panel {r:+.2f}")
n_sig = [int((q < par.fdr).sum()) for q in (q0, q1, q2)]
r1, r2 = rho(t0, t1, "bmi_t", "t base vs + panel", "genes"), rho(t0, t2, "bmi_t", "t base vs + panel + purity", "genes")
print(f"  BMI genes at FDR {par.fdr * 100:g} %: {n_sig[0]} | {n_sig[1]} | {n_sig[2]};"
      f" rho of t base vs +panel {r1:+.2f}, vs +panel+purity {r2:+.2f}")
rows += [dict(check="bmi_t", quantity=f"genes with q < {par.fdr}", subset=s, statistic="count", value=v, n=len(genes))
         for s, v in zip(["base", "+ panel", "+ panel + purity"], n_sig)]
o = np.argsort(t1)
up, down = list(genes[o[::-1][:par.n_top]]), list(genes[o[:par.n_top]])
print("  top BMI-up after panel:", up)
print("  top BMI-down after panel:", down)
rows += [dict(check="bmi_top", quantity=g, subset="+ panel", statistic=s, value=i + 1)
         for s, top in [("rank_up", up), ("rank_down", down)] for i, g in enumerate(top)]

print("\n== validity against measured counts (016, CBC within", par.cbc_window_days, "d)")
NEU = par.neutrophils_pct
B = read_table(inp.blood_counts, ["participant_id", "mono_share", NEU])
D = P.join(B[["mono_share", NEU]].rename(columns={NEU: "neut_pct"}), how="inner")
D = D.dropna(subset=["mono_share"])
print("people:", len(D))
print(f"  neut panel vs blood neutrophil %: rho {rho(D['neut'], D['neut_pct'], 'validity', 'neut panel vs blood neutrophil %', 'measured', nan_policy='omit'):+.2f}")
pg = par.neutrophil_purity_gene
print(f"  neut panel vs {pg}: rho {rho(P['neut'], L[pg], 'validity', 'neut panel vs ' + pg, 'all kept'):+.2f}" if pg in L else "")
for lab, d in [("all", D), ("women", D[D["female"] == 1]), ("men", D[D["female"] == 0])]:
    r = rho(d["mono"], d["mono_share"], "validity", "mono markers vs measured monocyte share", lab, n=len(d))
    print(f"  mono markers vs measured monocyte share, {lab:<5}: rho {r:+.2f} (n={len(d)})")
print("  same people, measured share :", fit(D, "mono_share", "measured", rhs="age10 + female + bmi5", terms=("female",)))
print("  same people, marker score   :", fit(D, "mono", "measured", terms=("female",)))
D["share_z"] = (D["mono_share"] - D["mono_share"].mean()) / D["mono_share"].std()
print("  marker score given measured share (female = sex gap in RNA per unit of share):",
      fit(D, "mono", "given measured share", rhs="share_z + age10 + female + bmi5 + C(batch)", terms=("share_z", "female")))
E = read_cibersort(inp.cibersort, inp.lm22_signature)
m = [c for c in E.columns if c.startswith(par.lm22_monocyte_prefix)]
J = P.join(E[m].sum(axis=1).rename("cibersort_mono"), how="inner")
print(f"  marker score vs CIBERSORT (IOBR) monocytes: rho {rho(J['mono'], J['cibersort_mono'], 'validity', 'mono markers vs CIBERSORT (IOBR) monocytes', 'all kept'):+.2f}")
write_stats(rows, rule.output.stats)
