"""Inputs of the glucose-curve cross-validation with module eigengenes: the prediction module's model table and person
folds, plus the frozen eigengenes of each person as extra person-level predictors (as in the co-author's earlier analysis: M1 = M0
plus all frozen eigengenes jointly; the reduced sensitivity model = M0 plus the sensitivity eigengenes). The R fold script
and the aggregation of module prediction run unchanged on these files (family M1, z_columns = the eigengenes)."""
import json

import numpy as np
import pandas as pd

from lib.prediction import _ids, _read_csv, _sha256
from lib.rule import load
from scripts.prediction.cv_inputs import make_config, write_inputs  # module prediction's writer, unchanged

if __name__ == "__main__":
    rule = load()
    i, p = rule.input, rule.params
    df = _read_csv(i.table)
    with open(i.table_provenance) as f:
        tp = json.load(f)
    me = pd.read_csv(i.predictors, dtype={"participant_id": str}, float_precision="round_trip")
    z = [c for c in me.columns if c != "participant_id"]
    if not z or not all(c.startswith("ME") for c in z) or me.participant_id.duplicated().any():
        raise ValueError("predictor table must have participant_id and at least one ME column, one row per person")
    me["participant_id"] = _ids(me.participant_id, "predictors.participant_id")
    missing = set(df.participant_id) - set(me.participant_id)
    if missing:
        raise ValueError("%d people of the model table have no eigengenes" % len(missing))
    values = me.set_index("participant_id").loc[df.participant_id, z].to_numpy(dtype="float64")
    if not np.isfinite(values).all():
        raise ValueError("an eigengene is not finite")
    df[z] = values
    cfg = make_config(df, p.seed, p.folds, ["M0", "M1"], z)
    inputs = dict(tp["inputs"], eigengenes={"path": i.predictors, "sha256": _sha256(i.predictors)})
    write_inputs(vars(rule.output), df, _read_csv(i.folds), cfg, inputs, tp["counts"], tp["cast_columns"],
                 {"coexpression_cv_inputs_py": _sha256(__file__)}, vars(p.real_table))
    print("eigengene predictors %s | people %d | dinners %d" % (z, df.participant_id.nunique(), len(df)))
