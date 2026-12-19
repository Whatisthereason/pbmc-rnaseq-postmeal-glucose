# Raw counts of a small gene panel (sex genes, purity markers, biology genes) for the analysable people.
# The loader's long format leaves out zeros; genes absent here are filled with 0 by the rules that use this table.
# Runs in env pheno (needs pheno_utils).
from pheno_utils import PhenoLoader

from lib.rule import load
from lib.hpp import as_text, read_csv

rule = load()
KEY = rule.params.key
people = read_csv(rule.input.analysable).reset_index(drop=True)
assert set(KEY) <= set(people.columns), "analysable table lacks key columns"
panel = rule.params.female_genes + rule.params.male_genes + rule.params.purity_genes + rule.params.biology_genes

ids = people["participant_id"].astype(int).tolist()   # the loader wants numbers, not text
long = as_text(PhenoLoader("rna_seq").load_bulk_data(panel, participant_id=ids).reset_index(), KEY)
print("long format columns:", long.columns.tolist(), "| count dtype:", long["count"].dtype)
wide = long.pivot_table(index=KEY, columns="gene", values="count", aggfunc="sum").reset_index()
raw = as_text(people[KEY].copy(), KEY).merge(wide, on=KEY, how="left")
print("genes not in the data:", [g for g in panel if g not in raw.columns])
raw.to_csv(rule.output.panel_counts, index=False)
