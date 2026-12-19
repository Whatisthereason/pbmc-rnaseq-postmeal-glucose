"""Freeze the single-block reference: one registry row per module (eigengene quality associations, stability over the
participant and whole-batch rebuilds, weakest linked held-out preservation, and the hand-review flags from the config),
the frozen gene table, and the eigengene predictor tables of the primary model (all modules) and the sensitivity
model (without the exploratory modules), as in the co-author's earlier analysis. Values are copied, never recomputed
or re-centred."""
import math
import re
from collections import Counter

import numpy as np
import pandas as pd

from lib.rule import load


def quality_rows(associations, sizes):
    """Compact review row per module: batch / visit / batch x pool R2 and depth / detected-genes correlations."""
    traits = ["batch", "research_stage", "batch_pool_joint_strata", "log10_endogenous_counts", "detected_endogenous_genes"]
    a = associations.set_index(["single_block_module", "trait"])
    if set(a.index) != {(m, t) for m in sizes for t in traits}:
        raise ValueError("associations do not cover every module and trait")
    rows = []
    for module, size in sizes.items():
        t = {trait: a.loc[(module, trait)] for trait in traits}
        statuses = "; ".join(trait + ": " + r.status for trait, r in t.items() if r.status != "ok") or "ok"
        rows.append({"module": module, "genes": size, "batch_r2": t["batch"].r_squared,
                     "visit_r2": t["research_stage"].r_squared, "batch_pool_r2": t["batch_pool_joint_strata"].r_squared,
                     "batch_pool_adjusted_r2": t["batch_pool_joint_strata"].adjusted_r_squared,
                     "log_counts_r": t["log10_endogenous_counts"].pearson_r,
                     "detected_genes_r": t["detected_endogenous_genes"].pearson_r,
                     "minimum_available_n": min(r.n for r in t.values()),
                     "maximum_missing_n": max(r.missing for r in t.values()), "diagnostic_statuses": statuses})
    return rows


def finite(value):
    return float(value) if isinstance(value, (int, float, np.floating)) and math.isfinite(value) else None


def preservation_links(matches, preservation, folds, modules):
    """Per reference module, through the fold's best match: weakest finite Z-summary of the linked training module,
    folds with an unambiguous reciprocal match, folds whose training module is shared with another reference module."""
    by_key = {}
    for r in matches[matches.kind == "batch_group_holdout"].itertuples():
        by_key[int(re.fullmatch(r"batch_fold_([0-9]+)", r.run_id).group(1)), r.reference_module] = r
    pres = {(r.fold, int(r.training_module)): r for r in preservation.itertuples() if r.is_training_module}
    reuse = Counter((fold, r.candidate_module) for (fold, _), r in by_key.items() if r.candidate_module > 0)
    out = {}
    for ref in modules:
        z, unique, shared = [], 0, 0
        for fold in folds:
            m = by_key.get((fold, ref))
            cand = m.candidate_module if m is not None else 0
            if m is not None and m.unique_reciprocal_best_match:
                unique += 1
            if cand and reuse[fold, cand] > 1:
                shared += 1
            row = pres.get((fold, cand)) if cand else None
            if row is not None and finite(getattr(row, "Z_Zsummary_pres")) is not None:
                z.append(float(getattr(row, "Z_Zsummary_pres")))
        out[ref] = {"minimum_z_summary": min(z) if z else None, "unique_reciprocal_folds": unique,
                    "shared_training_module_folds": shared}
    return out


def module_list(value, name, modules):
    if value is None:
        raise ValueError("config coexpression.freeze.%s is not set: it is a hand-review decision on the module registry "
                         "inputs (stability, preservation, quality associations); set it (a list, may be empty) and rerun" % name)
    value = [int(v) for v in value]
    if not set(value) <= set(modules):
        raise ValueError("%s names a module outside this reference: %s" % (name, value))
    return sorted(value)


if __name__ == "__main__":
    rule = load()
    i, o, p = rule.input, rule.output, rule.params
    genes = pd.read_csv(i.gene_modules, dtype={"gene": str})
    eigengenes = pd.read_csv(i.eigengenes, dtype={"participant_id": str}, float_precision="round_trip")
    associations = pd.read_csv(i.associations)
    summary = pd.read_csv(i.module_summary)
    matches = pd.read_csv(i.matches, dtype={"run_id": str})
    preservation = pd.read_csv(i.preservation, dtype={"training_module": str})
    preservation.columns = [c.replace(".", "_") for c in preservation.columns]
    status = pd.read_csv(i.preservation_status)
    sizes = genes.module[genes.module > 0].value_counts().sort_index().to_dict()
    modules = list(sizes)
    if list(eigengenes.columns) != ["participant_id"] + ["ME%d" % m for m in modules]:
        raise ValueError("eigengene columns must be exactly the non-grey modules")
    if not np.isfinite(eigengenes.iloc[:, 1:].to_numpy(dtype=float)).all():
        raise ValueError("an eigengene is not finite")
    exploratory = module_list(p.exploratory_identity_modules, "exploratory_identity_modules", modules)
    quality_review = module_list(p.quality_review_modules, "quality_review_modules", modules)
    sensitivity = [m for m in modules if m not in exploratory]

    stability = summary.set_index(["kind", "reference_module"]).astype(object)  # keep integer counts integer
    links = preservation_links(matches, preservation, sorted(status.fold), modules)
    registry = []
    for row in quality_rows(associations, sizes):
        m = row["module"]
        row.update(primary_model=True, sensitivity_model=m in sensitivity, eigengene_column="ME%d" % m,
                   interpretation_flag="composition_sensitive_exploratory" if m in exploratory else "retain_with_recorded_stability",
                   quality_review_flag=m in quality_review, flag_origin="Manual RNA-only review; not an automatic statistical threshold")
        for kind, prefix in [("participant_subsample", "participant"), ("batch_group_holdout", "batch")]:
            values = stability.loc[(kind, m)]
            for source, target in [("median_best_jaccard", "median_jaccard"), ("minimum_best_jaccard", "minimum_jaccard"),
                                   ("unique_reciprocal_match_fraction", "reciprocal_fraction"), ("runs", "runs")]:
                row[prefix + "_" + target] = values[source]
        row.update(links[m])
        registry.append(row)
    pd.DataFrame(registry).to_csv(o.registry, index=False)
    genes["module_id"] = ["M%d" % m if m else "Grey" for m in genes.module]
    genes["primary_model"] = genes.module > 0
    genes["sensitivity_model"] = genes.module.isin(sensitivity)
    genes.to_csv(o.frozen_gene_modules, index=False)
    eigengenes.to_csv(o.predictors_primary, index=False)
    eigengenes[["participant_id"] + ["ME%d" % m for m in sensitivity]].to_csv(o.predictors_sensitivity, index=False)
    print("modules %d (grey genes %d) | primary %s | sensitivity %s | exploratory %s | quality review %s | people %d"
          % (len(modules), int((genes.module == 0).sum()), modules, sensitivity, exploratory, quality_review, len(eigengenes)))
