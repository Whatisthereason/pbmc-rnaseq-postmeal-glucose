"""Clonotypes per person and chain from the TRUST4 reports of the pilot people.

Rule fixed on 2026-11-19, before any run: a chain can be used for diversity (Gini, entropy) only if at
least min_share of the pilot people have >= min_complete clonotypes with a complete CDR3 of that chain.
Output: person x chain: clonotypes, complete, reads, reads_complete. Prints one line per person and a summary by
chemistry. No IDs: people are P01..Pnn.
"""
import pandas as pd

from lib.rule import load

rule = load()
CHAINS = ["TRA", "TRB", "TRG", "TRD", "IGH", "IGK", "IGL"]
MIN_COMPLETE, MIN_SHARE = rule.params.min_complete, rule.params.min_share

paths = pd.read_csv(rule.input.pilot_paths, dtype=str)
analysable = pd.read_csv(rule.input.analysable, dtype={"participant_id": str})
reports = pd.read_csv(rule.input.reports)
for name, df, cols in [("pilot_paths", paths, {"participant_id", "chemistry", "recorded_sex"}),
                       ("analysable", analysable, {"participant_id", "library_size"}),
                       ("reports", reports, {"row", "person", "report"})]:
    if cols - set(df.columns):
        raise SystemExit(f"{name} lacks columns {sorted(cols - set(df.columns))}")
library = analysable.set_index("participant_id")["library_size"]

rows = []
for _, r in reports.iterrows():
    row, code = paths.iloc[r["row"]], r["person"]
    # TRUST4 report columns: count, frequency, CDR3nt, CDR3aa, V, D, J, C, cid, cid_full_length
    rep = pd.read_csv(r["report"], sep="\t")
    count, cdr3aa = rep.iloc[:, 0], rep.iloc[:, 3].astype(str)
    genes = rep.iloc[:, [4, 6, 7]].astype(str)
    chain = genes.apply(lambda g: next((x[:3] for x in g if x[:3] in CHAINS), "other"), axis=1)
    complete = ~cdr3aa.isin(["partial", "out_of_frame"])
    for c in CHAINS + ["other"]:
        rows.append({"person": code, "chemistry": row["chemistry"], "sex": row["recorded_sex"],
                     "library_million": library[row["participant_id"]] / 1e6, "chain": c,
                     "clonotypes": int((chain == c).sum()), "complete": int((complete & (chain == c)).sum()),
                     "reads": int(count[chain == c].sum()), "reads_complete": int(count[complete & (chain == c)].sum())})

T = pd.DataFrame(rows)
T.to_csv(rule.output.pilot, index=False)
print(f"saved trust4_pilot.csv {T.shape}")
people = T.groupby("person").agg(chemistry=("chemistry", "first"), sex=("sex", "first"),
                                 library_million=("library_million", "first"), cdr3_reads=("reads", "sum"))
complete = T.pivot(index="person", columns="chain", values="complete")[CHAINS]
print("\nclonotypes with a complete CDR3, per person and chain (cdr3_reads = all TRUST4 reads of the person):")
print(people.join(complete).round(2).to_string())
print("\nmedian per chemistry:")
print(people.join(complete).groupby("chemistry")[["library_million", "cdr3_reads"] + CHAINS].median().round(1).to_string())
print(f"\npeople with >= {MIN_COMPLETE} complete clonotypes, per chain (rule: usable for diversity if >= {MIN_SHARE:.0%} of people):")
enough = complete >= MIN_COMPLETE
for c in CHAINS:
    by = enough[c].groupby(people["chemistry"]).sum().to_dict()
    print(f"  {c}: {int(enough[c].sum())} of {len(enough)} {by} -> {'usable' if enough[c].mean() >= MIN_SHARE else 'not usable'}")
print("DONE")
