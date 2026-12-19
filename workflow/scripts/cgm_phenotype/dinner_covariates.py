"""Rule cgm_dinner_covariates (Python side of the mixed model): nutrients of each dinner summed over
its logged food items, checks of the food log, and the per-dinner table for the mixed model (nutrients capped at
their 99th percentile, then z-scored together with the pre-dinner glucose)."""
import numpy as np
import pandas as pd
from lib.rule import load

rule = load()
p = rule.params
nut = p.nutrients
ID = {"participant_id": str, "episode_id": str}

df1 = pd.read_csv(rule.input.dinners, dtype=ID, float_precision="round_trip")
it = pd.read_parquet(rule.input.items)
mm = pd.read_parquet(rule.input.meals)
for t, cols in ((df1, ["timing_adjusted", p.baseline_column]), (it, ["calories_kcal"] + nut), (mm, ["kcal"])):
    if not {"participant_id", "episode_id", *cols} <= set(t.columns):
        raise ValueError(f"missing columns: {set(cols) - set(t.columns)}")
for t in (it, mm, df1):
    t["_p"] = t["participant_id"].astype(str)
    t["episode_id"] = t["episode_id"].astype(str)  # ids as text in every table, so the merge keys agree

ag = it.groupby(["_p", "episode_id"])[["calories_kcal"] + nut].sum(min_count=1).reset_index()
x = df1[["_p", "episode_id"]].merge(ag, on=["_p", "episode_id"], how="left").merge(mm[["_p", "episode_id", "kcal"]], on=["_p", "episode_id"], how="left")
print("dinners", len(x), "| no items", int(x.calories_kcal.isna().sum()), "| NaN in nutrients", x[nut].isna().sum().to_dict())
print("kcal(items sum) vs meals.kcal: within 1% share",
      float((abs(x.calories_kcal - x.kcal) <= p.kcal_rel_tol * x.kcal.abs() + p.kcal_abs_tol).mean().round(4)))
print(x[nut + ["calories_kcal"]].describe().loc[["min", "50%", "max"]].round(1).to_string())

a = dict(p.atwater)  # kcal per gram
x["atw"] = a["carbohydrate_g"] * x.carbohydrate_g + a["lipid_g"] * x.lipid_g + a["protein_g"] * x.protein_g
r = (x.atw / x.calories_kcal).replace([np.inf, -np.inf], np.nan)
print("atwater/items-kcal ratio quantiles q05 q25 q50 q75 q95:", r.quantile(p.ratio_quantiles).round(2).tolist())
cap = dict(p.implausible_above)
print("n carb>500:", int((x.carbohydrate_g > cap["carbohydrate_g"]).sum()), "| n protein>300:", int((x.protein_g > cap["protein_g"]).sum()),
      "| n lipid>300:", int((x.lipid_g > cap["lipid_g"]).sum()), "| items-kcal>3000:", int((x.calories_kcal > cap["calories_kcal"]).sum()))
print("q99 carb/lipid/protein/fibre/kcal:", x[nut + ["calories_kcal"]].quantile(p.check_quantile).round(0).tolist())

d2 = df1.merge(x[["_p", "episode_id"] + nut], on=["_p", "episode_id"], how="left")
need = [p.baseline_column] + nut
n0 = len(d2)
d2 = d2.dropna(subset=need).copy()
print("dinners", n0, "-> dropped NaN covariates", n0 - len(d2), "| persons", d2["_p"].nunique())
for c in need:
    v = d2[c].to_numpy(float)
    if c in nut: v = np.minimum(v, np.quantile(v, p.winsor_quantile))
    d2["z_" + c] = (v - v.mean()) / v.std()
keep = ["participant_id", "episode_id", "timing_adjusted"] + [c for c in d2.columns if c.startswith(("delta_", "z_"))] + ["iauc_0_120", "late_120_180"]
d2[keep].to_csv(rule.output.model_input, index=False)
print("written model input:", len(d2), "dinners,", len(keep), "columns")
