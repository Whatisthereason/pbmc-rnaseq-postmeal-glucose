# Is the data good quality? QC flags for every baseline sample, then one good sample per person.
# A sample fails a rule if it is more than n_mads robust SDs from the median on the bad side.
# The library sizes come from rule qc_library_size.
# Outputs: all baseline samples with flags; one good sample per person; thresholds; counts per step;
#          the list for the CGM merge; a histogram per QC metric.
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from lib.rule import load
from lib.hpp import as_text, read_csv, count

rule = load()
KEY = rule.params.key


def outliers(values, bad_side, log, n_mads):
    """Flag values more than n_mads robust SDs from the median. Returns (flags, threshold)."""
    x = np.log10(values.clip(lower=1)) if log else values
    median = x.median()
    robust_sd = 1.4826 * (x - median).abs().median()
    if bad_side == "low":
        cut = median - n_mads * robust_sd
        flags = x < cut
    else:
        cut = median + n_mads * robust_sd
        flags = x > cut
    return flags, (10 ** cut if log else cut)


samples = read_csv(rule.input.samples)
lib = read_csv(rule.input.library_stats)
assert set(KEY) <= set(samples.columns) and set(KEY + ["library_size", "n_genes_detected"]) <= set(lib.columns)
baseline = samples[samples["research_stage"] == rule.params.baseline].copy()
steps = []

# 1. Library sizes; key columns as text on both sides (each table was written from a different HPP table)
baseline = as_text(baseline, KEY).merge(as_text(lib, KEY), on=KEY, how="inner")
count(steps, "baseline samples with counts", baseline)

# 2. QC flags (samples are flagged, not deleted)
thresholds = []
for col, bad_side, log in rule.params.qc_rules:
    if col not in baseline.columns:
        print("no column", col, "- rule skipped")
        continue
    flags, cut = outliers(baseline[col], bad_side, log, rule.params.n_mads)
    baseline["fail_" + col] = flags
    thresholds.append({"metric": col, "bad_side": bad_side, "log": log,
                       "threshold": cut, "n_fail": int(flags.sum())})
thresholds = pd.DataFrame(thresholds)
print(thresholds)

fail_cols = [c for c in baseline.columns if c.startswith("fail_")]
baseline["qc_pass"] = ~baseline[fail_cols].any(axis=1)
print(f"QC fail: {(~baseline['qc_pass']).sum()} of {len(baseline)} "
      f"({1 - baseline['qc_pass'].mean():.1%})")
count(steps, "baseline samples passing QC", baseline[baseline["qc_pass"]])

# Are failures concentrated in some batches?
print(baseline.groupby("batch")["qc_pass"].agg(n="size", n_fail=lambda s: (~s).sum())
      .sort_values("n_fail", ascending=False).head(10))

# 3. One sample per person: among passing samples, the one with the largest library
analysable = (baseline[baseline["qc_pass"]]
              .sort_values("library_size", ascending=False)
              .drop_duplicates("participant_id"))
count(steps, "one sample per person", analysable)

baseline.to_csv(rule.output.baseline_qc, index=False)
analysable.to_csv(rule.output.analysable, index=False)
thresholds.to_csv(rule.output.thresholds, index=False)
pd.DataFrame(steps).to_csv(rule.output.counts, index=False)
analysable[["participant_id", "research_stage", "array_index", "collection_timestamp", "batch"]] \
    .to_csv(rule.output.for_cgm, index=False)

# 4. Figure: one histogram per QC metric, threshold as a red line
fig, axes = plt.subplots(1, len(thresholds), figsize=(3.5 * len(thresholds), 3))
for ax, (_, t) in zip(np.atleast_1d(axes), thresholds.iterrows()):
    values = baseline[t["metric"]].astype(float)
    cut = t["threshold"]
    if t["log"]:
        values, cut = np.log10(values.clip(lower=1)), np.log10(cut)
    ax.hist(values, bins=60, color="#2E5597")
    ax.axvline(cut, color="red", linestyle="--")
    ax.set_title(f"{t['metric']}: {t['n_fail']} fail", fontsize=9)
    ax.set_xlabel(("log10 " if t["log"] else "") + t["metric"], fontsize=8)
fig.tight_layout()
fig.savefig(rule.output.fig, dpi=200)
