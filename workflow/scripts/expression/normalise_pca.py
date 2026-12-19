# Normalise (DESeq2 method) and look at the main sources of variation (PCA).
# Two rules run this script: on all analysable people, and,
# when the rule has input "keep", only on the people kept by clean_batch (gene set stays from matrix).
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from lib.draw_time import local_time
from lib.rule import load

rule = load()
p, out = rule.params, rule.output
counts = pd.read_csv(rule.input.counts, index_col="participant_id", dtype={"participant_id": str})
keep_path = getattr(rule.input, "keep", None)
if keep_path:
    keep = pd.read_csv(keep_path, dtype={"participant_id": str}).set_index("participant_id")["keep"]
    assert keep.dtype == bool, "keep column is not True/False"
    counts = counts[keep.loc[counts.index].to_numpy()]
print("people set:", "kept" if keep_path else "all")
people = pd.read_csv(rule.input.analysable, dtype={"participant_id": str, "batch": str}) \
    .set_index("participant_id").loc[counts.index]
X = counts.to_numpy(dtype=float)
print("people x genes:", X.shape)

# 1. DESeq2 size factors (median of ratios).
#    Each sample is compared gene by gene with a "typical sample" (the geometric
#    mean of each gene); the median ratio is that sample's size factor. A few very
#    abundant genes (S100A8/9, platelet PPBP) cannot pull it, unlike a plain total.
with np.errstate(divide="ignore"):
    log_X = np.log(X)
log_typical = log_X.mean(axis=0)              # -inf for genes with a zero somewhere
usable = np.isfinite(log_typical)             # DESeq2 uses genes with no zeros
print("genes used for size factors (no zeros in anyone):", usable.sum())
size_factor = np.exp(np.median(log_X[:, usable] - log_typical[usable], axis=1))
lib = people["library_size"].astype(float).to_numpy()
print("size factors: min %.2f  median %.2f  max %.2f" % (size_factor.min(), np.median(size_factor), size_factor.max()))
print("correlation of log size factor with log library size: %.3f"
      % np.corrcoef(np.log(size_factor), np.log(lib))[0, 1])

# 2. Normalised counts on a log2 scale (what Luiz used for his heatmaps)
log_norm = np.log2(X / size_factor[:, None] + 1)
genes = counts.columns

# 3. PCA on the most variable genes (centred; computed with SVD; sign of each PC as SVD returns it)
top = np.argsort(log_norm.var(axis=0))[::-1][:p.n_top_genes]
Z = log_norm[:, top] - log_norm[:, top].mean(axis=0)
U, S, Vt = np.linalg.svd(Z, full_matrices=False)
explained = S ** 2 / (S ** 2).sum()
n_pc = p.n_pcs
pcs = pd.DataFrame(U[:, :n_pc] * S[:n_pc], index=counts.index, columns=[f"PC{i + 1}" for i in range(n_pc)])
print(f"variance explained by PC1-{n_pc} (%):", np.round(100 * explained[:n_pc], 1).tolist())
for i in range(3):                             # genes that load most on each of the first PCs
    order = np.argsort(np.abs(Vt[i]))[::-1][:8]
    print(f"PC{i + 1} top genes:", [genes[top][j] for j in order])

# 4. What drives each PC? R2 = share of the PC's variance explained by each factor
ts = local_time(people["collection_timestamp"], p.timezone)
factors = pd.DataFrame({
    "batch": people["batch"].astype(str),
    "sex": people["recorded_sex"].astype(str),
    "age": people["age"].astype(float),
    "log library size": np.log10(lib),
    "hour of blood draw": ts.dt.hour + ts.dt.minute / 60,
}, index=counts.index)
for cell, g in vars(p.marker_genes).items():
    if g in genes:
        factors[f"{g} ({cell})"] = log_norm[:, genes.get_loc(g)]


def r_squared(pc, factor):
    d = pd.DataFrame({"pc": pc, "x": factor}).dropna()
    if d["x"].dtype == object:                 # category: compare group means
        fitted = d.groupby("x")["pc"].transform("mean")
    else:                                      # number: straight-line fit
        fitted = np.polyval(np.polyfit(d["x"], d["pc"], 1), d["x"])
    return 1 - ((d["pc"] - fitted) ** 2).sum() / ((d["pc"] - d["pc"].mean()) ** 2).sum()


drivers = pd.DataFrame({pc: [r_squared(pcs[pc], factors[f]) for f in factors] for pc in pcs},
                       index=factors.columns)
print("\nR2 of each PC explained by each factor:")
print(drivers.round(2).to_string())

pd.DataFrame({"size_factor": size_factor, "library_size": lib}, index=counts.index).to_csv(out.size_factors)
pcs.join(factors).to_csv(out.pcs)
drivers.rename_axis("factor").to_csv(out.pc_drivers)
print("saved size factors", (len(size_factor), 2), "| pcs", pcs.join(factors).shape, "| drivers", drivers.shape)

# 5. Figures
fig, a = plt.subplots(figsize=(4.5, 4))
a.scatter(lib, size_factor, s=4, alpha=0.4, color="#2E5597")
a.set_xscale("log"); a.set_yscale("log")
a.set_xlabel("library size (total counts)"); a.set_ylabel("DESeq2 size factor")
a.set_title("Size factors vs sequencing depth", loc="left", fontweight="bold")
fig.tight_layout(); fig.savefig(out.fig_size_factors, dpi=200)

xlab, ylab = f"PC1 ({100 * explained[0]:.1f}%)", f"PC2 ({100 * explained[1]:.1f}%)"
panels = ["batch", "sex", "log library size", "age"] + [c for c in factors.columns if c.startswith(("CD14", "PPBP"))]
fig, axes = plt.subplots(2, 3, figsize=(13, 8))
for a, name in zip(axes.ravel(), panels):
    f = factors[name]
    if f.dtype == object:
        codes = pd.Categorical(f).codes
        a.scatter(pcs["PC1"], pcs["PC2"], c=codes, cmap="tab20", s=4, alpha=0.6)
    else:
        sc = a.scatter(pcs["PC1"], pcs["PC2"], c=f, cmap="viridis", s=4, alpha=0.6)
        fig.colorbar(sc, ax=a, shrink=0.8)
    a.set_title(f"coloured by {name}", loc="left", fontsize=10)
    a.set_xlabel(xlab, fontsize=8); a.set_ylabel(ylab, fontsize=8)
fig.tight_layout(); fig.savefig(out.fig_pca, dpi=200)

fig, a = plt.subplots(figsize=(9, 5))
im = a.imshow(drivers.to_numpy(), cmap="Blues", vmin=0, vmax=1, aspect="auto")
a.set_xticks(range(n_pc), [f"{c}\n{100 * e:.0f}%" for c, e in zip(pcs.columns, explained[:n_pc])], fontsize=8)
a.set_yticks(range(len(drivers)), drivers.index, fontsize=8)
for i in range(drivers.shape[0]):
    for j in range(drivers.shape[1]):
        v = drivers.iat[i, j]
        a.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=7, color="white" if v > 0.5 else "black")
fig.colorbar(im, ax=a, label="R2 (share of the PC explained)")
a.set_title("What drives the main axes of variation?", loc="left", fontweight="bold")
fig.tight_layout(); fig.savefig(out.fig_pc_drivers, dpi=200)
print("saved 3 figures")
