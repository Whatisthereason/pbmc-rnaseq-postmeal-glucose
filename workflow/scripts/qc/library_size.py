# Library size and number of detected genes of every sequenced sample, from the full raw-count matrix
# (loaded once). Spike-ins are not counted. Missing values in this matrix mean zero counts.
# Runs in env pheno (needs pheno_utils). The QC flags are rule qc_flags.
import pandas as pd
from pheno_utils import PhenoLoader

from lib.rule import load
from lib.hpp import fix_ids

rule = load()
KEY = rule.params.key
pl = PhenoLoader("rna_seq")
counts = pl.load_bulk_data("full_counts_raw_parquet", pivot="gene")
print("full matrix:", counts.shape, "| index:", counts.index.names)
if "participant_id" in counts.columns:             # make sure only genes are columns
    counts = counts.set_index(KEY)
is_spike = counts.columns.astype(str).str.match(rule.params.spikein_regex)
print("spike-ins removed:", is_spike.sum(), "| genes kept:", (~is_spike).sum())
# (written so that no second copy of the big matrix is made)
lib = pd.DataFrame({
    "library_size": counts.sum(axis=1) - counts.loc[:, is_spike].sum(axis=1),
    "n_genes_detected": (counts > 0).loc[:, ~is_spike].sum(axis=1),
}).reset_index()
del counts
fix_ids(lib).to_csv(rule.output.library_stats, index=False)
