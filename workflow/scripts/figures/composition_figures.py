# Presentation figures for cell composition and batch removal. Aggregate plots only
# (boxplots without outlier points, decile means, correlation matrices, PCA of residuals).
# Each figure is 1480 x 660 px so it can be shown 1:1. Prints the summary numbers used in the legends.
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

from lib.iobr_lm22 import read_cibersort
from lib.rule import load

rule = load()
inp, out, p = rule.input, rule.output, rule.params
BLUE, ORANGE, INK2, GRID = "#2a78d6", "#eb6834", "#52514e", "#d9d8d4"
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlelocation": "left", "axes.titleweight": "bold", "axes.titlesize": 10})
SIZE, DPI = (9.87, 4.4), 150
NOT_CELL = re.compile(p.not_cell, re.I)
AGE = p.age_group_cut


def read(path, columns):
    df = pd.read_csv(path, dtype={"participant_id": str, "batch": str}, float_precision="round_trip")
    missing = set(columns) - set(df.columns)
    assert not missing, f"{path} lacks columns {missing}"
    return df


keep = read(inp.keep, ["participant_id", "keep"]).set_index("participant_id")["keep"]
assert keep.dtype == bool, f"{inp.keep}: column keep is not True/False"
P = read(inp.analysable, ["participant_id", "age", "recorded_sex", "batch"]) \
    .set_index("participant_id").loc[keep.index[keep], ["age", "recorded_sex", "batch"]]
P["batch"] = P["batch"].astype(str)
P["chem"] = np.where(P["batch"] >= p.tde1_first_batch, "TDE1", "Nextera")   # batch names are dates, text order = time
P["sex"] = np.where(P["recorded_sex"] == "Female", "F", "M")                  # missing recorded sex counts as M
P["agegrp"] = np.where(P["age"] < AGE, f"<{AGE}", f">={AGE}")


def cells(E):
    E = E[[c for c in E.columns if not NOT_CELL.search(str(c))]].select_dtypes("number")
    return E.loc[E.index.intersection(P.index)]


def group(E, pat):
    cols = [c for c in E.columns if re.search(pat, c) and not re.search(p.group_exclude, c, re.I)]
    return E[cols].sum(axis=1)


def composition(E, ylab):
    order = E.median().sort_values(ascending=False).index
    fig, ax = plt.subplots(figsize=SIZE)
    x = np.arange(len(order))
    for k, (ch, c) in enumerate([("Nextera", BLUE), ("TDE1", ORANGE)]):
        d = E.loc[P.index[P["chem"] == ch].intersection(E.index)]
        b = ax.boxplot([d[o] for o in order], positions=x + (k - 0.5) * 0.36, widths=0.32, showfliers=False,
                       patch_artist=True, medianprops={"color": "black"})
        for box in b["boxes"]: box.set_facecolor(c); box.set_alpha(0.75)
        ax.plot([], [], "s", color=c, label=f"{ch} (n={len(d):,})")
    ax.axhline(0, color=INK2, lw=0.8)
    ax.set_xticks(x, order, rotation=45, ha="right", fontsize=8); ax.set_ylabel(ylab)
    ax.legend(frameon=False); ax.grid(axis="y", color=GRID, lw=0.5)
    return fig, ax


# Composition by cDNA library
L, A = cells(read_cibersort(inp.cibersort, inp.lm22_signature)), cells(read(inp.abis, ["participant_id"]).set_index("participant_id"))
print("people with CIBERSORT (IOBR):", len(L), "| ABIS:", len(A))
fig, ax = composition(L, "estimated fraction of PBMC")
ax.set_title("Estimated immune-cell composition of PBMC: LM22 signature, CIBERSORT (IOBR)")
fig.tight_layout(); fig.savefig(out.lm22_composition, dpi=DPI); plt.close(fig)
print("CIBERSORT (IOBR) median fractions:", L.median().sort_values(ascending=False).round(3).to_dict())
fig, ax = composition(A, "ABIS score (relative, not a fraction)")
ax.set_title("ABIS deconvolution on the same people: relative scores; negative values = model misfit")
fig.tight_layout(); fig.savefig(out.abis_composition, dpi=DPI); plt.close(fig)
print("ABIS medians:", A.median().sort_values(ascending=False).round(2).to_dict())
print("ABIS share negative:", {c: round(float(v), 2) for c, v in (A < 0).mean().items() if v > 0.05})
print("ABIS sum per person 10/50/90:", A.sum(axis=1).quantile([.1, .5, .9]).round(1).tolist())

# CIBERSORT (IOBR) groups by sex and age group
GROUPS = vars(p.sex_age_groups)
fig, axes = plt.subplots(1, len(GROUPS), figsize=SIZE)
cats = [("F", f"<{AGE}"), ("F", f">={AGE}"), ("M", f"<{AGE}"), ("M", f">={AGE}")]
for a, (g, pat) in zip(axes, GROUPS.items()):
    v = group(L, pat)
    d = [v.loc[P.index[(P["sex"] == s) & (P["agegrp"] == ag)].intersection(v.index)] for s, ag in cats]
    b = a.boxplot(d, widths=0.6, showfliers=False, patch_artist=True, medianprops={"color": "black"})
    for box, (s, ag) in zip(b["boxes"], cats): box.set_facecolor(ORANGE if s == "F" else BLUE); box.set_alpha(0.75)
    a.set_xticks([1, 2, 3, 4], [f"F\n<{AGE}", f"F\n{AGE}+", f"M\n<{AGE}", f"M\n{AGE}+"], fontsize=7.5)
    a.set_title(g, fontsize=9.5)
    a.grid(axis="y", color=GRID, lw=0.5)
    print(f"CIBERSORT (IOBR) {g:<13} median F<{AGE} / F{AGE}+ / M<{AGE} / M{AGE}+:", [round(float(x.median()), 3) for x in d])
axes[0].set_ylabel("estimated fraction (CIBERSORT, IOBR)")
fig.suptitle("Estimated cell composition by sex and age group (CIBERSORT (IOBR) fractions; F = women, M = men)",
             x=0.01, ha="left", fontweight="bold", fontsize=10)
fig.tight_layout(); fig.savefig(out.lm22_sex_age, dpi=DPI); plt.close(fig)

# PCA of the most variable genes before and after removing batch means
C = read(inp.counts, ["participant_id"]).set_index("participant_id")
sf = read(inp.size_factors, ["participant_id", "size_factor"]).set_index("participant_id")["size_factor"]
ids = P.index.intersection(C.index).intersection(sf.index)
Y = np.log2(C.loc[ids].to_numpy(float) / sf.loc[ids].to_numpy()[:, None] + 1)
del C
Y = Y[:, np.argsort(Y.var(0))[::-1][:p.n_top_genes]]
Q = P.loc[ids]
B = pd.get_dummies(Q["batch"], dtype=float).to_numpy()


def pca(M):
    M = M - M.mean(0); U, S, Vt = np.linalg.svd(M, full_matrices=False)
    return U[:, :2] * S[:2], S ** 2 / (S ** 2).sum()


R = Y - B @ np.linalg.lstsq(B, Y, rcond=None)[0]
(p0, e0), (p1, e1) = pca(Y), pca(R)


def r2(x, lab):
    f = pd.Series(x).groupby(lab.to_numpy()).transform("mean").to_numpy()
    return 1 - ((x - f) ** 2).sum() / ((x - x.mean()) ** 2).sum()


print(f"PC1 R2 cdna_library_change before {r2(p0[:, 0], Q['chem']):.2f} after {r2(p1[:, 0], Q['chem']):.2f}; "
      f"sex R2 on PC1/PC2 after {r2(p1[:, 0], Q['sex']):.2f}/{r2(p1[:, 1], Q['sex']):.2f}; var expl before {e0[:2].round(3)} after {e1[:2].round(3)}")
fig, axes = plt.subplots(1, 4, figsize=SIZE)
panels = [(p0, e0, "chem", "before: cDNA library"), (p1, e1, "chem", "after: cDNA library"),
          (p1, e1, "sex", "after: sex"), (p1, e1, "age", "after: age")]
for a, (pc, e, by, t) in zip(axes, panels):
    if by == "age":
        sc = a.scatter(pc[:, 0], pc[:, 1], c=Q["age"], s=3, cmap="viridis", alpha=0.6); fig.colorbar(sc, ax=a, shrink=0.7)
    else:
        lv = {"chem": [("Nextera", BLUE), ("TDE1", ORANGE)], "sex": [("F", ORANGE), ("M", BLUE)]}[by]
        for v, c in lv:
            m = (Q[by] == v).to_numpy(); a.scatter(pc[m, 0], pc[m, 1], s=3, color=c, alpha=0.45, label=v)
        a.legend(frameon=False, fontsize=7.5, markerscale=3)
    a.set_title(t, fontsize=9); a.set_xlabel(f"PC1 ({100 * e[0]:.1f} %)", fontsize=8); a.set_ylabel(f"PC2 ({100 * e[1]:.1f} %)", fontsize=8)
fig.suptitle(f"PCA of the {p.n_top_genes:,} most variable genes, before and after removing sequencing batch (cDNA library: Nextera / TDE1)",
             x=0.01, ha="left", fontweight="bold", fontsize=10)
fig.tight_layout(); fig.savefig(out.pca_batch_removed, dpi=DPI); plt.close(fig)

# Estimated vs measured monocyte share, by decile of the measured value
Bc = read(inp.blood_counts, ["participant_id", "mono_share"]).set_index("participant_id")
fig, axes = plt.subplots(1, 2, figsize=SIZE, sharey=True)
LABEL = {"LM22": "CIBERSORT (IOBR)", "ABIS": "ABIS"}   # config keys of monocyte_share -> figure labels
for a, (m, E) in zip(axes, {"LM22": L, "ABIS": A}.items()):
    pats = getattr(p.monocyte_share, m)
    mo, ly = group(E, pats.monocytes).clip(lower=0), group(E, pats.lymphocytes).clip(lower=0)
    est = (mo / (mo + ly)).rename("est")
    D = Q[["chem"]].join(Bc["mono_share"], how="inner").join(est, how="inner").dropna()
    for ch, c in [("Nextera", BLUE), ("TDE1", ORANGE)]:
        d = D[D["chem"] == ch].copy(); d["bin"] = pd.qcut(d["mono_share"], p.n_deciles, labels=False, duplicates="drop")
        g = d.groupby("bin").agg(x=("mono_share", "mean"), y=("est", "mean"), se=("est", "sem"))
        rho = stats.spearmanr(d["mono_share"], d["est"])[0]
        a.errorbar(g["x"], g["y"], yerr=1.96 * g["se"], color=c, marker="o", ms=5, lw=1.5, capsize=2,
                   label=f"{ch}: rho {rho:+.2f} (n={len(d)})")
        print(f"{LABEL[m]} {ch}: rho {rho:+.3f} n {len(d)} | median est {d['est'].median():.3f} measured {d['mono_share'].median():.3f}")
    lim = [0.05, 0.45]; a.plot(lim, lim, color=INK2, ls=":", lw=1); a.set_xlim(lim)
    a.set_title(LABEL[m], fontsize=10)
    a.set_xlabel("measured: monocytes / (monocytes + lymphocytes), blood count"); a.legend(frameon=False, fontsize=8)
    a.grid(color=GRID, lw=0.5)
axes[0].set_ylabel("estimated from PBMC RNA (mean, 95 % CI)")
fig.suptitle("Estimated vs measured monocyte share, by decile of the measured value (dotted line = equality)", x=0.01, ha="left", fontweight="bold", fontsize=10)
fig.tight_layout(); fig.savefig(out.deconv_vs_blood, dpi=DPI); plt.close(fig)

# Agreement of matched CIBERSORT (IOBR) and ABIS groups, Spearman rho averaged over the two cDNA libraries
GL, GA = vars(p.agreement_groups.LM22), vars(p.agreement_groups.ABIS)
idx = L.index.intersection(A.index)
M = np.zeros((len(GL), len(GA)))
for ch in ["Nextera", "TDE1"]:
    i = idx.intersection(P.index[P["chem"] == ch])
    for r, pl in enumerate(GL.values()):
        for c, pa in enumerate(GA.values()):
            M[r, c] += stats.spearmanr(group(L, pl).loc[i], group(A, pa).loc[i])[0] / 2
fig, ax = plt.subplots(figsize=SIZE)
im = ax.imshow(M, cmap="RdBu_r", vmin=-1, vmax=1)
for r in range(M.shape[0]):
    for c in range(M.shape[1]):
        ax.text(c, r, f"{M[r, c]:+.2f}", ha="center", va="center", fontsize=10, color="white" if abs(M[r, c]) > 0.6 else "black")
ax.set_xticks(range(len(GA)), [f"ABIS\n{k}" for k in GA]); ax.set_yticks(range(len(GL)), [f"CIBERSORT {k}" for k in GL])
fig.colorbar(im, ax=ax, shrink=0.8, label="Spearman rho (mean over the two cDNA-library groups)")
fig.suptitle("Do CIBERSORT (IOBR) and ABIS agree? Same cell type on the diagonal", x=0.01, ha="left", fontweight="bold", fontsize=10)
fig.tight_layout(); fig.savefig(out.lm22_vs_abis, dpi=DPI); plt.close(fig)
print("CIBERSORT (IOBR) vs ABIS diagonal:", dict(zip(GL, np.diag(M).round(2))))
