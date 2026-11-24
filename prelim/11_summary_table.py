# %% 11_summary_table.py — 분류기 × 표현 요약표 + 분류기별 최적 표현의 GAIN-BRCA 대비 차이
import os, sys
import numpy as np, pandas as pd, yaml
sys.path.insert(0, os.path.dirname(__file__))
import gainx as gx
cfg = yaml.safe_load(open(sys.argv[1]))
OUT = gx.ROOT / "prelim/results" / cfg["run_id"]
P = [f"p_{c}" for c in gx.CLASSES]
REPS = ["mrna", "concat", "delta", "channels"]
MODELS = ["LR_paper", "KNN_paper", "RF_paper", "ANN", "LR_PCA50", "Ridge", "Lasso", "ElasticNet", "SCAD", "MCP",
          "Bagging", "RF", "AdaBoost", "GBM", "XGBoost"]
s = pd.read_csv(OUT / "metrics_summary.csv")
s = s[s.rep.isin(REPS) & s.model.isin(MODELS)]
wide = s.pivot_table(index="model", columns="rep", values="f1_macro_mean").reindex(MODELS)[REPS]
best_rep = wide.idxmax(axis=1)

oof = pd.concat([pd.read_csv(OUT / f) for f in ["oof_predictions_ann.csv", "oof_predictions_e7.csv"]])
pid = np.sort(oof.patient.unique())
y = oof[(oof.rep == "mrna") & (oof.model == "XGBoost") & (oof.repeat == 0)].set_index("patient").loc[pid].y_true.values
def preds(rep, model):
    g = oof[(oof.rep == rep) & (oof.model == model)]
    return {r: [h.set_index("patient").loc[pid, P].values.argmax(1)] for r, h in g.groupby("repeat")}
ref = preds("delta", "ANN")
rows = []
for m in MODELS:
    r = best_rep[m]; x = s[(s.model == m) & (s.rep == r)].iloc[0]
    d, lo, hi, p = gx.bootstrap_contrast(y, preds(r, m), ref, n=2000, seed=2026) if not (m == "ANN" and r == "delta") else (0, 0, 0, 1)
    rows.append(dict(model=m, best_rep=r, f1=x.f1_macro_mean, f1_sd=x.f1_macro_std, acc=x.accuracy_mean,
                     auroc=x.auroc_macro_mean, brier=x.brier_mean, f1_LumB=x.f1_LumB_mean, f1_HER2E=x.f1_HER2E_mean,
                     vs_gain=d, lo=lo, hi=hi))
best = pd.DataFrame(rows)
wide.round(3).to_csv(OUT / "summary_f1_by_model_rep.csv"); best.round(4).to_csv(OUT / "summary_best_rep.csv", index=False)
print(wide.round(3).to_string()); print(best.round(3).to_string(index=False))
