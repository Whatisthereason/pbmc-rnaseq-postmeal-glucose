"""Tests of the rules report_aggregates and report_xcell_by_type on synthetic data with the real column layouts.

    python -I tests/workflow/test_report_rules.py        (from the repository root)

Each rule runs through workflow/run.py with a temporary config whose envs call this Python. Outputs are compared
with the earlier computation (reference functions below: its arithmetic unchanged, only reading and writing adapted).
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "workflow" / "lib"))
from iobr_lm22 import read_cibersort  # noqa: E402

SEED = 7102
N = 400            # people in analysable
N_XCELL = 300      # people of the xCell cohort
LM22 = ["B cells naive", "B cells memory", "Plasma cells", "T cells CD8", "T cells CD4 naive", "T cells CD4 memory resting",
        "T cells CD4 memory activated", "T cells follicular helper", "T cells regulatory (Tregs)", "T cells gamma delta",
        "NK cells resting", "NK cells activated", "Monocytes", "Macrophages M0", "Macrophages M1", "Macrophages M2",
        "Dendritic cells resting", "Dendritic cells activated", "Mast cells resting", "Mast cells activated",
        "Eosinophils", "Neutrophils"]
ABIS = ["Monocyte classical", "Monocyte non-classical", "NK cell", "T cell CD8 naive", "T cell CD8 memory",
        "T cell CD4 naive", "T cell CD4 memory", "MAIT cell", "B cell naive", "B cell memory", "Plasmablast",
        "Myeloid dendritic cell", "Plasmacytoid dendritic cell", "Neutrophil", "Basophil", "T cell gamma delta"]
XCELL = ["Monocytes", "CD8+ T-cells", "NK cells"] + [f"xCell type {i}" for i in range(61)]
CURVE = [f"meal_{t // 60:02d}{t % 60:02d}" for t in range(0, 181, 15)]
TABLES = ["box_cibersort_by_chem", "box_abis_by_chem", "box_cibersort_sex_age", "deciles_mono_share", "agreement_rho",
          "pca_hist_Nextera", "pca_hist_TDE1", "pca_moments", "curve_rise"]


# ---- reference: the earlier computation ----

def reference_aggregates(D, F, lm22_path):
    """D: results folder with a trailing /, F: the figures section of the config (dict)."""
    rd = lambda f: pd.read_csv(D + f, dtype={"participant_id": str, "batch": str}).set_index("participant_id")
    k = rd("expression/keep.csv")["keep"]; P = rd("qc/analysable.csv").loc[k.index[k == True], ["age", "recorded_sex", "batch"]]
    P["chem"] = np.where(P["batch"] >= F["tde1_first_batch"], "TDE1", "Nextera")
    P["sex"] = np.where(P["recorded_sex"] == "Female", "F", "M"); AG = F["age_group_cut"]
    P["agegrp"] = np.where(P["age"] < AG, f"<{AG}", f">={AG}")
    NOT = re.compile(F["not_cell"], re.I)
    def cells(E):
        E = E[[c for c in E.columns if not NOT.search(str(c))]].select_dtypes("number"); return E.loc[E.index.intersection(P.index)]
    def grp(E, pat): return E[[c for c in E.columns if re.search(pat, c) and not re.search(F["group_exclude"], c, re.I)]].sum(axis=1)
    def bx(v):
        q1, q2, q3 = v.quantile([.25, .5, .75]); i = q3 - q1
        return dict(n=len(v), whisker_lo=v[v >= q1 - 1.5 * i].min(), q25=q1, median=q2, q75=q3, whisker_hi=v[v <= q3 + 1.5 * i].max())
    L = cells(read_cibersort(D + "deconvolution/iobr_cibersort.csv", lm22_path)); A = cells(rd("deconvolution/abis.csv"))
    ix = lambda E, m: P.index[m].intersection(E.index)
    R = {}
    for nm, E in [("box_cibersort_by_chem", L), ("box_abis_by_chem", A)]:
        R[nm] = pd.DataFrame([dict(cell=c, chem=ch, **bx(E.loc[ix(E, P["chem"] == ch), c])) for c in E.median().sort_values(ascending=False).index for ch in ["Nextera", "TDE1"]])
    R["box_cibersort_sex_age"] = pd.DataFrame([dict(group=g, sex=s, age=a, **bx(grp(L, pat).loc[ix(L, (P["sex"] == s) & (P["agegrp"] == a))]))
        for g, pat in F["sex_age_groups"].items() for s in ["F", "M"] for a in [f"<{AG}", f">={AG}"]])
    Bc = rd("deconvolution_validation/blood_counts.csv")["mono_share"]; rows = []
    for m, E in [("LM22", L), ("ABIS", A)]:
        pt = F["monocyte_share"][m]; mo, ly = grp(E, pt["monocytes"]).clip(lower=0), grp(E, pt["lymphocytes"]).clip(lower=0)
        Dd = P[["chem"]].join(Bc, how="inner").join((mo / (mo + ly)).rename("est"), how="inner").dropna()
        for ch in ["Nextera", "TDE1"]:
            d = Dd[Dd["chem"] == ch].copy(); d["bin"] = pd.qcut(d["mono_share"], F["n_deciles"], labels=False, duplicates="drop")
            g = d.groupby("bin").agg(measured_mean=("mono_share", "mean"), est_mean=("est", "mean"), est_se=("est", "sem"), n=("est", "size")).reset_index()
            rows.append(g.assign(method=m, chem=ch, rho=stats.spearmanr(d["mono_share"], d["est"])[0], n_chem=len(d)))
    R["deciles_mono_share"] = pd.concat(rows)[["method", "chem", "bin", "n", "measured_mean", "est_mean", "est_se", "rho", "n_chem"]]
    GL, GA = F["agreement_groups"]["LM22"], F["agreement_groups"]["ABIS"]; ii = L.index.intersection(A.index); M = np.zeros((len(GL), len(GA)))
    for ch in ["Nextera", "TDE1"]:
        i = ii.intersection(P.index[P["chem"] == ch])
        for r, pl in enumerate(GL.values()):
            for c, pa in enumerate(GA.values()): M[r, c] += stats.spearmanr(grp(L, pl).loc[i], grp(A, pa).loc[i])[0] / 2
    R["agreement_rho"] = pd.DataFrame(M, index=[f"CIBERSORT {g}" for g in GL], columns=[f"ABIS {g}" for g in GA]).reset_index()
    pc = pd.read_csv(D + "expression/pcs_kept.csv", dtype={"participant_id": str}, index_col=0)[["PC1", "PC2"]].join(P["chem"], how="inner")
    ex, ey = np.linspace(np.floor(pc.PC1.min()), np.ceil(pc.PC1.max()), 13), np.linspace(np.floor(pc.PC2.min()), np.ceil(pc.PC2.max()), 13)
    for ch in ["Nextera", "TDE1"]:
        h = np.histogram2d(pc.loc[pc.chem == ch, "PC1"], pc.loc[pc.chem == ch, "PC2"], [ex, ey])[0].astype(int); h[(h > 0) & (h < 5)] = -1
        R[f"pca_hist_{ch}"] = pd.DataFrame(h.T[::-1], index=[f"{a:.1f}..{b:.1f}" for a, b in zip(ey[:-1], ey[1:])][::-1], columns=[f"{a:.0f}" for a in ex[:-1]]).reset_index()
    R["pca_moments"] = pd.DataFrame([dict(chem=ch, n=len(d), mean_PC1=d.PC1.mean(), mean_PC2=d.PC2.mean(), sd_PC1=d.PC1.std(), sd_PC2=d.PC2.std(), r=d.PC1.corr(d.PC2)) for ch, d in pc.groupby("chem")])
    mt = pd.read_csv(D + "prediction/model_table.csv", dtype={"participant_id": str}); cc = [f"meal_{t // 60:02d}{t % 60:02d}" for t in range(0, 181, 15)]
    y = mt[cc].sub(mt["baseline"], axis=0).assign(pid=mt["participant_id"]).groupby("pid").mean()
    R["curve_rise"] = pd.DataFrame(dict(minute=range(0, 181, 15), mean=y.mean().values, sd=y.std().values, n_people=len(y), n_dinners=len(mt)))
    R["curve_rise"]["ci_lo"] = R["curve_rise"]["mean"] - 1.96 * R["curve_rise"]["sd"] / np.sqrt(len(y)); R["curve_rise"]["ci_hi"] = 2 * R["curve_rise"]["mean"] - R["curve_rise"]["ci_lo"]
    return R


def reference_xcell(D, n_people):
    def rd(p):
        t = pd.read_csv(D + p, dtype={"participant_id": str}).set_index("participant_id"); t.index = t.index.astype(str); return t
    X = pd.read_csv(D + "deconvolution/xcell_fixed_cohort.csv", dtype={"participant_id": str}).set_index("participant_id")
    assert len(X) == n_people and X.index.is_unique and X.shape[1] == 64
    tde = (rd("qc/analysable.csv").loc[X.index, "batch"].astype(str) >= "20230524").to_numpy()
    cb = rd("deconvolution/iobr_cibersort.csv").loc[X.index]
    ref = {"Monocytes": cb["Monocytes_CIBERSORT"], "CD8+ T-cells": cb["T_cells_CD8_CIBERSORT"], "NK cells": cb["NK_cells_resting_CIBERSORT"] + cb["NK_cells_activated_CIBERSORT"]}
    def d(a, b): return (b.mean() - a.mean()) / np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
    zz_xc = pd.DataFrame({"xcell_type": X.columns, "n": len(X), "n_nextera": int((~tde).sum()), "n_tde1": int(tde.sum()),
        "zero_pct": [100 * (X[c] == 0).mean() for c in X], "median": [X[c].median() for c in X],
        "d_tde1_minus_nextera": [d(X[c].to_numpy()[~tde], X[c].to_numpy()[tde]) for c in X],
        "cibersort_counterpart": [{"Monocytes": "Monocytes", "CD8+ T-cells": "T cells CD8", "NK cells": "NK resting + NK activated"}.get(c, "") for c in X],
        "spearman_with_cibersort": [stats.spearmanr(X[c], ref[c])[0] if c in ref else np.nan for c in X]})
    return zz_xc


# ---- synthetic inputs ----

def synthetic(res, lm22_path):
    """Write the input tables under the results folder res; returns the participant ids."""
    rng = np.random.default_rng(SEED)
    print("seed", SEED)
    ids = np.array([str(700000 + 37 * i) for i in range(N)])
    def save(df, rel):
        (res / rel).parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(res / rel, index=False)
    lm22_path.parent.mkdir(parents=True, exist_ok=True)
    lm22_path.write_text("Gene symbol\t" + "\t".join(LM22) + "\nCD14" + "\t1" * len(LM22) + "\n")
    batches = np.array(["20220301", "20221110", "20230508", "20230524", "20231015", "20240620"])
    sex = rng.choice(["Female", "Male", None], N, p=[0.5, 0.45, 0.05])
    save(pd.DataFrame({"participant_id": ids, "research_stage": "baseline", "batch": rng.choice(batches, N),
                       "age": rng.integers(25, 75, N).astype(float), "recorded_sex": sex,
                       "library_size": rng.integers(10**6, 10**7, N)}), "qc/analysable.csv")
    keep = rng.random(N) > 0.1
    save(pd.DataFrame({"participant_id": ids, "keep": keep, "reason": np.where(keep, "", "outlier"), "flagged": ~keep}),
         "expression/keep.csv")
    some = rng.permutation(ids)[: N - 20]                       # not everyone has every table
    frac = rng.dirichlet(np.ones(len(LM22)), len(some))
    frac[rng.random(frac.shape) < 0.2] = 0                       # CIBERSORT gives many exact zeros
    cb = pd.DataFrame(frac, columns=[c.replace(" ", "_") + "_CIBERSORT" for c in LM22])
    cb.insert(0, "participant_id", some)
    cb["P-value_CIBERSORT"], cb["Correlation_CIBERSORT"], cb["RMSE_CIBERSORT"] = rng.random(len(some)), rng.random(len(some)), rng.random(len(some))
    save(cb, "deconvolution/iobr_cibersort.csv")
    some = rng.permutation(ids)[: N - 10]
    ab = pd.DataFrame(rng.normal(5, 6, (len(some), len(ABIS))), columns=ABIS)   # ABIS scores can be negative
    ab["participant_id"] = some
    save(ab, "deconvolution/abis.csv")
    some = rng.permutation(ids)[: N - 50]
    lym, mono = rng.uniform(20, 50, len(some)), rng.uniform(3, 15, len(some)).round(0)   # rounded: tied deciles
    ms = mono / (mono + lym)
    ms[rng.random(len(some)) < 0.05] = np.nan
    save(pd.DataFrame({"participant_id": some, "days": rng.integers(0, 90, len(some)), "bt__lymphocytes_%_float_value": lym,
                       "bt__monocytes_%_float_value": mono, "bt__neutrophils_%_float_value": 100 - lym - mono,
                       "mono_share": ms, "period": "before"}), "deconvolution_validation/blood_counts.csv")
    kept = ids[keep]
    pcs = np.clip(rng.normal(0, 6, (len(kept), 10)), -20, 20)
    chem = pd.read_csv(res / "qc/analysable.csv", dtype={"participant_id": str, "batch": str}).set_index("participant_id").loc[kept, "batch"] >= "20230524"
    pcs[np.flatnonzero(chem.to_numpy())[:3], :2] = 40          # 3 TDE1 people alone in the top-right histogram cell
    pc = pd.DataFrame(pcs, columns=[f"PC{i + 1}" for i in range(10)])
    pc.insert(0, "participant_id", kept)
    pc["batch"], pc["sex"], pc["age"] = "20230524", "Female", 50.0
    save(pc, "expression/pcs_kept.csv")
    people = rng.choice(kept, 250, replace=False)
    dinners = np.repeat(people, rng.integers(1, 8, len(people)))
    nd = len(dinners)
    mt = pd.DataFrame({"row_index": np.arange(1, nd + 1), "participant_id": dinners, "episode_id": [f"e{i}" for i in range(nd)],
                       "sample_id": dinners, "sex": "F", "batch": "20230524", "age": 50.0, "bmi": 25.0,
                       "baseline": rng.normal(95, 10, nd)})
    for c in ["carbohydrate_g", "lipid_g", "protein_g", "dietary_fiber_g"]:
        mt[c] = rng.uniform(0, 100, nd)
    rise = np.sin(np.linspace(0, np.pi, len(CURVE))) * 30
    for j, c in enumerate(CURVE):
        mt[c] = mt["baseline"] + rise[j] + rng.normal(0, 8, nd)
    mt["signed_incremental_auc_0_120"], mt["mean_late_excursion_120_180"] = rng.normal(0, 1, nd), rng.normal(0, 1, nd)
    save(mt, "prediction/model_table.csv")
    cohort = rng.choice(pd.read_csv(res / "deconvolution/iobr_cibersort.csv", dtype={"participant_id": str})["participant_id"], N_XCELL, replace=False)
    xc = pd.DataFrame(rng.gamma(0.5, 0.05, (N_XCELL, len(XCELL))), columns=XCELL)
    xc[rng.random(xc.shape) < 0.3] = 0                            # corrected xCell has many zeros
    xc.insert(0, "participant_id", cohort)
    save(xc, "deconvolution/xcell_fixed_cohort.csv")
    return set(ids)


# ---- running the rules ----

def setup(tmp):
    """A copy of workflow/ whose pipeline holds only the figures rules, a config pointing to tmp, and the inputs."""
    shutil.copytree(ROOT / "workflow", tmp / "repo" / "workflow", ignore=shutil.ignore_patterns("__pycache__"))
    (tmp / "repo" / "workflow" / "pipeline.yaml").write_text("include:\n  - rules/figures.yaml\n")
    config = yaml.safe_load((ROOT / "config" / "config.yaml").read_text())
    config["paths"]["studies"] = str(tmp / "studies")
    config["envs"] = {k: [sys.executable, "{script}", "{json}"] for k in config["envs"]}
    config["deconvolution"]["xcell_fixed"]["cohort_n_people"] = N_XCELL
    (tmp / "config.yaml").write_text(yaml.safe_dump(config, sort_keys=False))
    res = Path(str(config["paths"]["results"]).replace("{S}", "{studies}/rna-seq").replace("{studies}", str(tmp / "studies")))
    lm22 = Path(config["deconvolution"]["lm22_path"].replace("{S}", str(tmp / "studies" / "rna-seq")))
    ids = synthetic(res, lm22)
    return config, res, lm22, ids


def run(tmp, *args, runner=None):
    return subprocess.run([sys.executable, str(runner or tmp / "repo" / "workflow" / "run.py"), "--config", str(tmp / "config.yaml"), *args],
                          capture_output=True, text=True)


def compare(path, ref, float_format=None):
    """Differences of the written CSV from the reference table written the same way; empty if equal."""
    expect = ref.to_csv(index=False, float_format=float_format)
    got = Path(path).read_text()
    if got == expect:
        return []
    a, b = pd.read_csv(path), pd.read_csv(pd.io.common.StringIO(expect))
    if list(a.columns) != list(b.columns) or a.shape != b.shape:
        return [f"{Path(path).name}: columns/shape {list(a.columns)} {a.shape} vs {list(b.columns)} {b.shape}"]
    bad = []
    for c in a.columns:
        if pd.api.types.is_numeric_dtype(a[c]) and pd.api.types.is_numeric_dtype(b[c]) and not pd.api.types.is_integer_dtype(b[c]):
            if not np.allclose(a[c], b[c], rtol=1e-12, atol=0, equal_nan=True):
                bad.append(f"{Path(path).name}: column {c} differs")
        elif not a[c].equals(b[c]):
            bad.append(f"{Path(path).name}: column {c} differs")
    return bad


def check_tables(tmp, config, res, lm22):
    out = res / "figures" / "report"
    R = reference_aggregates(str(res) + "/", config["figures"], str(lm22))
    bad = [m for nm in TABLES for m in compare(out / f"{nm}.csv", R[nm])]
    bad += compare(out / "xcell_by_type.csv", reference_xcell(str(res) + "/", N_XCELL), "%.6g")
    return bad


# ---- checks ----

def t1(tmp):
    """T1: all 10 tables equal the reference; a perturbed math line in either script is caught."""
    config, res, lm22, _ = setup(tmp)
    r = run(tmp, "report_aggregates", "report_xcell_by_type")
    assert r.returncode == 0, r.stdout + r.stderr
    bad = check_tables(tmp, config, res, lm22)
    assert not bad, bad
    for script, old, new, table in [("report_aggregates.py", "1.96 *", "1.95 *", "curve_rise"),
                                    ("xcell_by_type.py", "100 * (X[c] == 0)", "99 * (X[c] == 0)", "xcell_by_type")]:
        f = tmp / "repo" / "workflow" / "scripts" / "figures" / script
        text = f.read_text()
        assert text.count(old) == 1, f"{script}: perturbation target not found once"
        f.write_text(text.replace(old, new))
        r = run(tmp, "report_aggregates", "report_xcell_by_type")
        f.write_text(text)
        assert r.returncode == 0, r.stdout + r.stderr
        bad = check_tables(tmp, config, res, lm22)
        assert bad and all(table in m for m in bad), f"perturbing {script} not caught as expected: {bad}"
        print(f"     self-check: {old!r} -> {new!r} caught: {bad}")


def t2(tmp):
    """T2: a PCA histogram cell with 3 people is -1."""
    _, res, _, _ = setup(tmp)
    r = run(tmp, "report_aggregates")
    assert r.returncode == 0, r.stdout + r.stderr
    h = pd.read_csv(res / "figures" / "report" / "pca_hist_TDE1.csv")
    raw = pd.read_csv(res / "expression" / "pcs_kept.csv")
    assert (raw["PC1"] == 40).sum() == 3, "synthetic data lack the planted cell"
    assert h.iloc[0, -1] == -1, f"top-right cell is {h.iloc[0, -1]}, expected -1"
    counts = h.iloc[:, 1:].to_numpy()
    assert not ((counts > 0) & (counts < 5)).any(), "a count of 1-4 is shown"


def t3(tmp):
    """T3: a participant id planted as a cell-type name stops each script; nothing is written."""
    _, res, _, ids = setup(tmp)
    pid = sorted(ids)[5]
    for rel, old, rule, outputs in [("deconvolution/abis.csv", "Basophil", "report_aggregates", TABLES),
                                    ("deconvolution/xcell_fixed_cohort.csv", "xCell type 0", "report_xcell_by_type", ["xcell_by_type"])]:
        f = res / rel
        f.write_text(f.read_text().replace(old, pid, 1))
        r = run(tmp, rule)
        assert r.returncode != 0 and "participant id" in r.stdout + r.stderr, f"{rule} did not stop: {r.stdout[-500:]}"
        written = [n for n in outputs if (res / "figures" / "report" / f"{n}.csv").exists()]
        assert not written, f"{rule} wrote {written}"


def t4(tmp):
    """T4: the full pipeline's dry run lists both new rules (external inputs as empty placeholders)."""
    config, res, lm22, _ = setup(tmp)
    studies = tmp / "studies"
    (studies / "hpp_datasets" / "cgm").mkdir(parents=True)
    for rel in [f"paper_method/highest_calory_windows/dinner/03_paper_dinner_{x}.parquet" for x in ("curves", "meals", "items")] + \
               ["results/cgm_filtered.parquet", "results/clinical_variables_expanded_yearly0_filtered.parquet"]:
        (studies / "rna-seq" / rel).parent.mkdir(parents=True, exist_ok=True)
        (studies / "rna-seq" / rel).touch()
    r = run(tmp, "--dry-run", runner=ROOT / "workflow" / "run.py")
    assert r.returncode == 0, r.stdout + r.stderr
    listed = [line.split()[1] for line in r.stdout.splitlines() if line.startswith("rule ")]
    assert "report_aggregates" in listed and "report_xcell_by_type" in listed, r.stdout[-800:]
    print(f"     dry run lists {len(listed)} rules, both new ones included")


CHECKS = [t1, t2, t3, t4]
failed = []
for check in CHECKS:
    with tempfile.TemporaryDirectory() as tmp:
        try:
            check(Path(tmp))
            print(f"PASS {check.__doc__}")
        except Exception as e:  # report every check, then the summary
            failed.append(check.__name__)
            print(f"FAIL {check.__doc__}\n     {type(e).__name__}: {e}")
print("ALL PASS" if not failed else "FAIL: " + ", ".join(failed))
sys.exit(1 if failed else 0)
