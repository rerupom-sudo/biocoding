# %% 10_extra_contrasts.py — GAIN-BRCA(δ+DNN) 대비, 상위 모형 간 차이 (환자 단위 짝지은 bootstrap, 기술 비교)
import os, sys
import numpy as np, pandas as pd, yaml
sys.path.insert(0, os.path.dirname(__file__))
import gainx as gx
cfg = yaml.safe_load(open(sys.argv[1]))
OUT = gx.ROOT / "prelim/results" / cfg["run_id"]
P = [f"p_{c}" for c in gx.CLASSES]
oof = pd.concat([pd.read_csv(OUT / f) for f in ["oof_predictions_ann.csv", "oof_predictions_e7.csv", "oof_predictions.csv"]])
oof = oof[oof.shuffle_seed.isna()]
pid = np.sort(oof.patient.unique())
y = oof[(oof.rep == "mrna") & (oof.model == "XGBoost") & (oof.repeat == 0)].set_index("patient").loc[pid].y_true.values

def preds(rep, model):
    g = oof[(oof.rep == rep) & (oof.model == model)]
    return {r: [h.set_index("patient").loc[pid, P].values.argmax(1)] for r, h in g.groupby("repeat")}

pairs = [("XGBoost", "concat", "ANN", "delta"), ("RF", "channels", "ANN", "delta"), ("EN", "channels", "ANN", "delta"),
         ("LR_paper", "channels", "ANN", "delta"), ("ANN", "channels", "ANN", "delta"), ("ANN", "mrna", "ANN", "delta"),
         ("XGBoost", "concat", "EN", "channels"), ("XGBoost", "concat", "RF", "channels"),
         ("XGBoost", "concat", "XGBoost", "delta"), ("XGBoost", "delta", "XGBoost", "mrna")]
rows = []
for ma, ra, mb, rb in pairs:
    d, lo, hi, p = gx.bootstrap_contrast(y, preds(ra, ma), preds(rb, mb), n=2000, seed=2026)
    rows.append(dict(a=f"{ra}·{ma}", b=f"{rb}·{mb}", diff_f1_macro=d, ci_low=lo, ci_high=hi, p_boot=p))
res = pd.DataFrame(rows); res.to_csv(OUT / "contrasts_extra.csv", index=False)
print(res.round(4).to_string(index=False))
