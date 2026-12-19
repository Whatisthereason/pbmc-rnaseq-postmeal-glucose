"""Single-block network against the blockwise network and against the alternate-block rebuild: gene transitions,
best matches both ways, module composition; and descriptive associations of each single-block eigengene with batch,
visit, batch x pool and sequencing depth / detected genes, as in the co-author's earlier analysis. No refitting; labels are local, matched by exact gene identity."""
import math
from collections import Counter
from fractions import Fraction

import numpy as np
import pandas as pd

from lib.rule import load


def transition_summary(reference, candidate):
    """reference, candidate: {gene: module label}, 0 = grey. Exact Jaccard (fractions); ties listed."""
    if reference.keys() != candidate.keys():
        raise ValueError("Reference and candidate gene universes differ")
    overlaps = Counter((module, candidate[gene]) for gene, module in reference.items())
    ref_sizes, cand_sizes = Counter(reference.values()), Counter(candidate.values())
    refs = sorted(m for m in ref_sizes if m != 0)
    cands = sorted(m for m in cand_sizes if m != 0)

    def jaccard(ref, cand):
        overlap = overlaps[ref, cand]
        return Fraction(overlap, ref_sizes[ref] + cand_sizes[cand] - overlap)

    def best(options, score):
        positive = [(item, score(item)) for item in options if score(item) > 0]
        if not positive:
            return []
        maximum = max(value for _, value in positive)
        return sorted(item for item, value in positive if value == maximum)

    forward = {ref: best(cands, lambda cand: jaccard(ref, cand)) for ref in refs}
    reverse = {cand: best(refs, lambda ref: jaccard(ref, cand)) for cand in cands}
    transitions = [{"reference_module": ref, "candidate_module": cand, "overlap_genes": overlap,
                    "reference_size": ref_sizes[ref], "candidate_size": cand_sizes[cand],
                    "reference_fraction": overlap / ref_sizes[ref], "candidate_fraction": overlap / cand_sizes[cand],
                    "jaccard": float(jaccard(ref, cand))} for (ref, cand), overlap in sorted(overlaps.items())]
    matches = []
    for ref in refs:
        tied = forward[ref]
        chosen = tied[0] if tied else 0
        overlap = overlaps[ref, chosen] if chosen else 0
        back = reverse.get(chosen, [])
        reciprocal = bool(back and back[0] == ref)
        destinations = sorted(((cand, overlaps[ref, cand]) for cand in cand_sizes if overlaps[ref, cand]),
                              key=lambda item: (-item[1], item[0]))
        matches.append({
            "reference_module": ref, "reference_size": ref_sizes[ref], "best_candidate_module": chosen,
            "best_candidate_size": cand_sizes[chosen] if chosen else 0, "best_overlap_genes": overlap,
            "best_jaccard": float(jaccard(ref, chosen)) if chosen else 0.0,
            "best_recovered_fraction": overlap / ref_sizes[ref],
            "best_candidate_fraction": overlap / cand_sizes[chosen] if chosen else 0.0,
            "tied_best_candidates": tied, "best_match_tie": len(tied) > 1, "reciprocal_best_match": reciprocal,
            "unambiguous_reciprocal_best": reciprocal and len(tied) == 1 and len(back) == 1,
            "candidate_reverse_tied_references": back,
            "grey_genes": overlaps[ref, 0], "grey_fraction": overlaps[ref, 0] / ref_sizes[ref],
            "non_grey_destinations": sum(cand != 0 for cand, _ in destinations),
            "top_destinations": "; ".join(("Grey" if cand == 0 else "C" + str(cand)) + ": " + str(count)
                                          for cand, count in destinations[:3])})
    composition = []
    for cand in cands:
        contributions = sorted(((ref, overlaps[ref, cand]) for ref in refs if overlaps[ref, cand]),
                               key=lambda item: (-item[1], item[0]))
        dominant = contributions[0][0] if contributions else 0
        composition.append({
            "candidate_module": cand, "candidate_size": cand_sizes[cand],
            "non_grey_reference_contributors": len(contributions), "dominant_reference_module": dominant,
            "dominant_reference_ties": [r for r, c in contributions if c == contributions[0][1]] if contributions else [],
            "dominant_reference_fraction": overlaps[dominant, cand] / cand_sizes[cand] if contributions else 0.0,
            "reference_grey_genes": overlaps[0, cand], "reference_grey_fraction": overlaps[0, cand] / cand_sizes[cand],
            "reverse_best_references": reverse[cand],
            "top_reference_contributors": "; ".join("M" + str(r) + ": " + str(c) for r, c in contributions[:3])})
    return {"transitions": transitions, "matches": matches, "composition": composition}


def pearson(x, y):
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    good = np.isfinite(x) & np.isfinite(y)
    n = int(good.sum())
    if n < 3:
        return None, n, "insufficient_finite_values"
    x, y = x[good] - x[good].mean(), y[good] - y[good].mean()
    xx, yy = float(x @ x), float(y @ y)
    if xx <= 0 or yy <= 0:
        return None, n, "constant_values"
    value = float((x @ y) / math.sqrt(xx * yy))
    if not math.isfinite(value):
        return None, n, "nonfinite_correlation"
    return max(-1.0, min(1.0, value)), n, "ok"


def categorical(values, scores):
    """Share of an eigengene's variance between the groups of a categorical trait (R2, adjusted R2)."""
    def valid(value):
        if isinstance(value, tuple):
            return all(valid(part) for part in value)
        return value is not None and bool(str(value).strip()) and not (isinstance(value, float) and not math.isfinite(value))

    groups = {}
    for value, score in zip(values, scores):
        if valid(value) and math.isfinite(float(score)):
            groups.setdefault(value, []).append(float(score))
    n, levels = sum(len(g) for g in groups.values()), len(groups)
    result = {"n": n, "missing": len(scores) - n, "levels": levels,
              "smallest_group": min(map(len, groups.values())) if groups else 0,
              "r_squared": None, "adjusted_r_squared": None, "pearson_r": None, "status": "insufficient_finite_values"}
    if n < 3:
        return result
    mean = sum(sum(g) for g in groups.values()) / n
    total = sum(sum((v - mean) ** 2 for v in g) for g in groups.values())
    if total <= 0:
        result["status"] = "constant_eigengene"
        return result
    between = sum(len(g) * (sum(g) / len(g) - mean) ** 2 for g in groups.values())
    r_squared = max(0.0, min(1.0, between / total))
    result.update(r_squared=r_squared,
                  adjusted_r_squared=1 - (1 - r_squared) * (n - 1) / (n - levels) if n > levels else None,
                  status="single_level" if levels == 1 else "no_residual_degrees_of_freedom" if n <= levels else "ok")
    return result


def frame(rows):
    """Lists (tied labels) as ';'-joined text for CSV."""
    return pd.DataFrame([{k: ";".join(map(str, v)) if isinstance(v, list) else v for k, v in r.items()} for r in rows])


if __name__ == "__main__":
    rule = load()
    i, o = rule.input, rule.output
    blockwise = pd.read_csv(i.gene_modules, dtype={"gene": str})
    single = pd.read_csv(i.single_block_modules, dtype={"gene": str})
    resampled = pd.read_csv(i.resampled_modules, dtype={"gene": str, "run_id": str})
    alternate = resampled[resampled.run_id == rule.params.alternate_run]
    if not (list(single.gene) == list(blockwise.gene) == list(alternate.gene)):
        raise ValueError("single-block, blockwise and alternate gene order must agree")
    if (single.module > 0).any() and not np.isfinite(single.assigned_kME[single.module > 0]).all():
        raise ValueError("an assigned single-block gene lacks a finite kME")
    candidate = dict(zip(single.gene, single.module.astype(int)))
    comparisons = {"blockwise": transition_summary(dict(zip(blockwise.gene, blockwise.batch_adjusted_module.astype(int))), candidate),
                   "alternate": transition_summary(dict(zip(alternate.gene, alternate.module.astype(int))), candidate)}

    ids = {"participant_id": str}
    ref_me = pd.read_csv(i.eigengenes_blockwise, dtype=ids, float_precision="round_trip").set_index("participant_id")
    new_me = pd.read_csv(i.eigengenes_single_block, dtype=ids, float_precision="round_trip").set_index("participant_id")
    people = pd.read_csv(i.analysable, dtype=str, keep_default_na=False).set_index("participant_id")
    if list(ref_me.index) != list(new_me.index) or not set(new_me.index) <= set(people.index):
        raise ValueError("eigengene tables and people do not agree")
    people = people.loc[new_me.index]
    traits = {"batch": list(people.batch), "research_stage": list(people.research_stage),
              "batch_pool_joint_strata": list(zip(people.batch, people.pool))}
    library = pd.to_numeric(people.library_size, errors="coerce").to_numpy(dtype=float)
    numeric = {"log10_endogenous_counts": np.where(library > 0, np.log10(np.where(library > 0, library, 1)), np.nan),
               "detected_endogenous_genes": pd.to_numeric(people.n_genes_detected, errors="coerce").to_numpy(dtype=float)}
    associations = []
    for column in new_me.columns:
        module, scores = int(column[2:]), new_me[column].to_numpy(dtype=float)
        for trait, values in traits.items():
            associations.append({"single_block_module": module, "trait": trait, "trait_type": "categorical",
                                 **categorical(values, scores)})
        for trait, values in numeric.items():
            r, n, status = pearson(values, scores)
            associations.append({"single_block_module": module, "trait": trait, "trait_type": "numeric", "n": n,
                                 "missing": len(scores) - n, "levels": None, "smallest_group": None, "r_squared": None,
                                 "adjusted_r_squared": None, "pearson_r": r, "status": status})
    eigengenes = []
    for row in comparisons["blockwise"]["matches"]:
        ref, chosen = row["reference_module"], row["best_candidate_module"]
        r, n, status = pearson(ref_me["ME%d" % ref], new_me["ME%d" % chosen]) if chosen else (None, 0, "no_non_grey_match")
        eigengenes.append({"reference_module": ref, "single_block_module": chosen, "best_jaccard": row["best_jaccard"],
                           "reference_recovered_fraction": row["best_recovered_fraction"],
                           "reciprocal_best_match": row["reciprocal_best_match"], "best_match_tie": row["best_match_tie"],
                           "n": n, "pearson_r": r, "absolute_pearson_r": abs(r) if r is not None else None, "status": status})

    for name, comparison in comparisons.items():
        m = comparison["matches"]
        print("%s -> single block: reference modules %d, weighted mean best Jaccard %s, reciprocal %d" % (
            name, len(m), round(float(np.average([r["best_jaccard"] for r in m], weights=[r["reference_size"] for r in m])), 4)
            if m else None, sum(r["reciprocal_best_match"] for r in m)))
        for part in ("transitions", "matches", "composition"):
            frame(comparison[part]).to_csv(getattr(o, "%s_%s" % (name, part)), index=False)
    frame(associations).to_csv(o.associations, index=False)
    frame(eigengenes).to_csv(o.eigengene_comparison, index=False)
    print("single-block modules %d | association rows %d" % (len(new_me.columns), len(associations)))
