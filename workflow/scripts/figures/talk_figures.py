# Presentation figures for the four feasibility questions, drawn from the saved outputs of the ingest and qc modules.
# One PNG per question and one slide with all four.
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter
import numpy as np
import pandas as pd

from lib.rule import load

rule = load()
inp, out, p = rule.input, rule.output, rule.params
plt.rcParams.update({"font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10,
                     "xtick.labelsize": 9, "ytick.labelsize": 9, "legend.fontsize": 9,
                     "axes.spines.top": False, "axes.spines.right": False})
BLUE, LIGHT, ORANGE, GREY, ALARM = "#1F4E9C", "#9DB4D9", "#E69F00", "#9E9E9E", "#C0392B"
FEMALE, MALE = "#CC79A7", "#0072B2"          # colour-blind safe pair


def read(path, columns):
    df = pd.read_csv(path, dtype={"participant_id": str}, float_precision="round_trip")
    missing = set(columns) - set(df.columns)
    assert not missing, f"{path} lacks columns {missing}"
    return df


def counts_label(x, _=None):
    """1500 -> 1.5k, 2000000 -> 2M"""
    for div, suffix in ((1e6, "M"), (1e3, "k")):
        if x >= div:
            return f"{x / div:.3g}{suffix}"
    return f"{x:g}"


def panel_cascade(ax, steps):
    """steps: table with columns step, samples, people (in order)."""
    y = np.arange(len(steps))[::-1]
    colors = [LIGHT] * (len(steps) - 1) + [BLUE]
    ax.barh(y, steps["people"], color=colors, height=0.7)
    for yi, n_people, n_samples in zip(y, steps["people"], steps["samples"]):
        ax.text(n_people, yi, f"  {n_people:,} people ({n_samples:,} samples)", va="center", fontsize=9)
    ax.set_yticks(y, steps["step"])
    ax.set_xlim(0, steps["people"].max() * 1.8)
    ax.set_xlabel("number of people")
    ax.set_title(f"1  Is there enough data?  {steps['people'].iloc[-1]:,} people analysable", loc="left")


def panel_quality(ax, qc, cut, n_bins):
    """qc: one row per baseline sample with library_size and qc_pass; cut: library-size threshold."""
    lib = qc["library_size"].astype(float).clip(lower=1)
    bins = np.logspace(np.log10(lib.min()), np.log10(lib.max()), n_bins)
    ok = qc["qc_pass"].astype(bool)
    ax.hist([lib[ok], lib[~ok]], bins=bins, stacked=True, color=[BLUE, ORANGE],
            label=[f"pass QC (n={ok.sum():,})", f"fail at least one QC rule (n={(~ok).sum():,})"])
    ax.axvline(cut, color=ALARM, linestyle="--", linewidth=1.2)
    ax.text(cut, ax.get_ylim()[1] * 0.6, f"depth cut-off {counts_label(cut)} \n(fixed in advance) ",
            color=ALARM, va="top", ha="right", fontsize=9)
    ax.set_xscale("log")
    ax.xaxis.set_major_formatter(FuncFormatter(counts_label))
    ax.set_xlabel("sequencing depth per sample (total counts, log scale)")
    ax.set_ylabel("number of samples")
    ax.legend(frameon=False, loc="upper left")
    ax.set_title(f"2  Is the data good quality?  {(~ok).mean():.1%} of samples fail QC", loc="left")


def panel_sex(ax, sex):
    """sex: one row per person with female_cpm, male_cpm, recorded_sex, mismatch."""
    x, y = np.log2(sex["female_cpm"] + 1), np.log2(sex["male_cpm"] + 1)
    mm = sex["mismatch"].astype(bool)
    for s, c in (("Female", FEMALE), ("Male", MALE)):
        k = (sex["recorded_sex"] == s) & ~mm
        ax.scatter(x[k], y[k], s=6, alpha=0.5, color=c, linewidths=0, label=f"recorded {s.lower()} (n={k.sum():,})")
    k = sex["recorded_sex"].isna()
    if k.any():
        ax.scatter(x[k], y[k], s=6, color=GREY, label=f"no recorded sex (n={k.sum():,})")
    ax.scatter(x[mm], y[mm], s=36, facecolors="none", edgecolors="black", linewidths=1,
               label=f"RNA disagrees with record (n={mm.sum():,})")
    ax.set_xlabel("XIST, female gene  [log2(CPM + 1)]")
    ax.set_ylabel("Y-chromosome genes, male  [log2(CPM + 1)]")
    ax.legend(frameon=False, loc="center", markerscale=1.5)
    ax.margins(0.04)
    ax.set_title(f"3  Are the samples who we think they are?  {mm.mean():.1%} mismatch", loc="left")


def panel_detect(ax, det, genes, robust):
    """det: table with gene, median_count, pct_zero, category; genes: which genes to show.
    Bars show log10(median + 1), so the bar origin (0) means a median of zero counts."""
    colors = {"robust": BLUE, "low": ORANGE, "sparse": GREY, "not in data": GREY}
    d = det[det["gene"].isin(genes)].sort_values("median_count").reset_index(drop=True)
    length = np.log10(d["median_count"] + 1)
    ax.barh(d.index, length, height=0.7, color=d["category"].map(colors), zorder=3)
    for i, r in d.iterrows():
        if r["median_count"] == 0:                      # zero-length bar: draw a visible stub
            ax.plot([0, 0.04], [i, i], color=colors[r["category"]], linewidth=6, solid_capstyle="butt", zorder=3)
        if r["category"] != "robust" and r["pct_zero"] >= 1:
            ax.text(max(length[i], 0.04) + 0.05, i, f"zero in {r['pct_zero']:.0f}%", va="center", fontsize=8, color="dimgray")
    ax.axvline(np.log10(robust + 1), color="dimgray", linestyle=":", linewidth=1, zorder=4)
    ax.set_ylim(-0.7, len(d) + 0.3)
    ax.text(np.log10(robust + 1) + 0.04, len(d) - 0.15, f"robust: median >= {robust}", fontsize=8, color="dimgray", va="center")
    ticks = [0, 1, 10, 100, 1000, 10000]
    ax.set_xticks(np.log10(np.array(ticks) + 1), [counts_label(t) if t else "0" for t in ticks])
    ax.set_xlim(0, np.log10(d["median_count"].max() + 1) * 1.08)
    ax.set_yticks(d.index, d["gene"], fontsize=8, fontstyle="italic")
    ax.grid(axis="x", color="0.92", zorder=0)
    ax.set_xlabel("median raw count per person (log scale)")
    n_rob = (d["category"] == "robust").sum()
    ax.legend(handles=[Patch(color=colors[k], label=k) for k in ("robust", "low", "sparse")], frameon=False, loc="lower right")
    ax.set_title(f"4  Can we measure our biology?  {n_rob} of {len(d)} genes robust", loc="left")


# 1. Samples and people per step; the last step is the RNA sex check
steps = pd.concat([read(inp.ingest_counts, ["step", "samples", "people"]),
                   read(inp.qc_counts, ["step", "samples", "people"])], ignore_index=True)
sex = read(inp.sex_check, ["participant_id", "recorded_sex", "female_cpm", "male_cpm", "inferred_sex", "mismatch"])
assert sex["mismatch"].dtype == bool, f"{inp.sex_check}: column mismatch is not True/False"
bad = sex["mismatch"] | (sex["inferred_sex"] == "unclear")
steps.loc[len(steps)] = {"step": "RNA sex matches record", "samples": int((~bad).sum()),
                         "people": int(sex.loc[~bad, "participant_id"].nunique())}
same = steps[["samples", "people"]].eq(steps[["samples", "people"]].shift()).all(axis=1)
steps = steps[~same].reset_index(drop=True)        # drop steps that removed nobody
print(steps.to_string(index=False))

qc = read(inp.baseline_qc, ["library_size", "qc_pass"])
assert qc["qc_pass"].dtype == bool, f"{inp.baseline_qc}: column qc_pass is not True/False"   # astype(bool) would turn text into True
cut = read(inp.thresholds, ["metric", "threshold"]).set_index("metric").loc["library_size", "threshold"]
det = read(inp.detectability, ["gene", "median_count", "pct_zero", "category"])

# 2. Exact histogram of sequencing depth; the bin counts are also printed
n, e = np.histogram(np.log10(qc["library_size"].astype(float).clip(lower=1)), bins=p.depth_hist_bins)
print(f"exact histogram: {p.depth_hist_bins} bins of log10(library size) from {e[0]:.4f} to {e[-1]:.4f}; total {n.sum()}")
for i in range(0, p.depth_hist_bins, 10):
    print(f"  bins {i:2d}-{i + 9:2d}:", " ".join(f"{v:4d}" for v in n[i:i + 10]))

# 3. One figure per question, then all four on one slide
panels = [(out.q1_data, panel_cascade, (steps,)), (out.q2_quality, panel_quality, (qc, cut, p.depth_hist_bins)),
          (out.q3_identity, panel_sex, (sex,)), (out.q4_biology, panel_detect, (det, p.biology_genes, p.robust_median))]
for path, draw, args in panels:
    fig, ax = plt.subplots(figsize=(7, 5))
    draw(ax, *args)
    fig.tight_layout(); fig.savefig(path, dpi=200); plt.close(fig)

fig, axes = plt.subplots(2, 2, figsize=(15, 10))
for ax, (path, draw, args) in zip(axes.ravel(), panels):
    draw(ax, *args)
fig.tight_layout(); fig.savefig(out.slide, dpi=200)
print("sex check: mismatches", int(sex["mismatch"].sum()), "| unclear", int((sex["inferred_sex"] == "unclear").sum()))
print(pd.crosstab(sex["recorded_sex"].fillna("missing"), sex["inferred_sex"]))
