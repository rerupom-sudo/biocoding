# %% 12_metrics_panel.py — 분류기 × 표현 60개 조합의 종합 지표, 순위, GAIN-BRCA 대비 bootstrap 구간
# 지표는 반복마다 669명 OOF 예측을 모아 계산하고 3개 반복의 평균 ± SD 로 요약한다.
# 사용: .venv/bin/python prelim/12_metrics_panel.py prelim/config_brca.yaml
import os, sys
import numpy as np, pandas as pd, yaml
from sklearn.metrics import roc_auc_score, cohen_kappa_score, matthews_corrcoef, balanced_accuracy_score, log_loss
sys.path.insert(0, os.path.dirname(__file__))
import gainx as gx

cfg = yaml.safe_load(open(sys.argv[1]))
OUT = gx.ROOT / "prelim/results" / cfg["run_id"]
P = [f"p_{c}" for c in gx.CLASSES]
REPS = ["mrna", "concat", "delta", "channels"]
MODELS = ["LR_paper", "KNN_paper", "RF_paper", "ANN", "LR_PCA50", "Ridge", "Lasso", "ElasticNet", "SCAD", "MCP",
          "Bagging", "RF", "AdaBoost", "GBM", "XGBoost"]
HER2 = gx.CLASSES.index("HER2E")


def ap(y01, s):
    from sklearn.metrics import average_precision_score
    return average_precision_score(y01, s)


def ece(y, Pr, bins=10):
    conf, pred = Pr.max(1), Pr.argmax(1)
    e, edges = 0.0, np.linspace(0, 1, bins + 1)
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (conf > lo) & (conf <= hi)
        if m.any():
            e += m.mean() * abs((pred[m] == y[m]).mean() - conf[m].mean())
    return e


def metrics(y, Pr):
    pred = Pr.argmax(1); Y = np.eye(4)[y]
    f1m, f1 = gx.macro_f1(y, pred)
    aps = [ap(Y[:, k], Pr[:, k]) for k in range(4)]
    Pc = np.clip(Pr, 1e-12, 1)
    return dict(f1_macro=f1m, balanced_acc=balanced_accuracy_score(y, pred), accuracy=(pred == y).mean(),
                mcc=matthews_corrcoef(y, pred), kappa=cohen_kappa_score(y, pred),
                auroc_macro=roc_auc_score(y, Pr, multi_class="ovr", average="macro"),
                auprc_macro=np.mean(aps), auprc_HER2E=aps[HER2],
                log_loss=log_loss(y, Pr, labels=range(4)), brier=np.mean(((Pr - Y) ** 2).sum(1)),
                ece=ece(y, Pr), f1_LumB=f1[1], f1_HER2E=f1[2])


oof = pd.concat([pd.read_csv(OUT / f) for f in ["oof_predictions_ann.csv", "oof_predictions_e7.csv"]])
oof = oof[oof.rep.isin(REPS) & oof.model.isin(MODELS)]
pid = np.sort(oof.patient.unique())
y = oof[(oof.rep == "mrna") & (oof.model == "XGBoost") & (oof.repeat == 0)].set_index("patient").loc[pid].y_true.values

PROB = {}
for (rep, model, r), g in oof.groupby(["rep", "model", "repeat"]):
    v = g.set_index("patient").loc[pid, P].values
    PROB[(rep, model, r)] = v / v.sum(1, keepdims=True)          # 저장 단계에서 한 번 정규화
rows = []
for (rep, model, r), Pr in PROB.items():
    rows.append(dict(rep=rep, model=model, repeat=r, **metrics(y, Pr / Pr.sum(1, keepdims=True))))
per = pd.DataFrame(rows)
MET = [c for c in per.columns if c not in ("rep", "model", "repeat")]
summ = per.groupby(["model", "rep"])[MET].agg(["mean", "std"])
summ.columns = [f"{a}_{b}" for a, b in summ.columns]
summ = summ.reset_index()
summ.to_csv(OUT / "metrics_panel_all.csv", index=False)

# %% 분류기마다 macro-F1 기준 최적 표현 (사후 선택이므로 낙관적임에 유의)
best = summ.loc[summ.groupby("model").f1_macro_mean.idxmax()].set_index("model").reindex(MODELS).reset_index()
HIGHER = ["f1_macro", "balanced_acc", "accuracy", "mcc", "kappa", "auroc_macro", "auprc_macro", "auprc_HER2E",
          "f1_LumB", "f1_HER2E"]
LOWER = ["log_loss", "brier", "ece"]
rk = pd.DataFrame({m: best[f"{m}_mean"].rank(ascending=False) for m in HIGHER} |
                  {m: best[f"{m}_mean"].rank(ascending=True) for m in LOWER})
best["rank_class"] = rk[["f1_macro", "balanced_acc", "mcc", "kappa", "f1_LumB", "f1_HER2E"]].mean(1)
best["rank_discrim"] = rk[["auroc_macro", "auprc_macro", "auprc_HER2E"]].mean(1)
best["rank_prob"] = rk[LOWER].mean(1)
best["rank_overall"] = rk.mean(1)
best.to_csv(OUT / "metrics_panel_best.csv", index=False)

# %% GAIN-BRCA(δ + DNN) 대비: 환자 단위 층화 짝지은 bootstrap (같은 환자를 두 모형·세 반복에 함께)
rng = np.random.default_rng(2026)
strata = [np.where(y == c)[0] for c in range(4)]
B = 1000
idxs = [np.concatenate([rng.choice(s, len(s), replace=True) for s in strata]) for _ in range(B)]
BOOT = ["f1_macro", "mcc", "auroc_macro", "auprc_macro", "auprc_HER2E", "log_loss", "brier"]


def fast(y_, Pr):
    pred = Pr.argmax(1); Y = np.eye(4)[y_]; Pc = np.clip(Pr, 1e-12, 1)
    aps = [ap(Y[:, k], Pr[:, k]) for k in range(4)]
    return dict(f1_macro=gx.macro_f1(y_, pred)[0], mcc=matthews_corrcoef(y_, pred),
                auroc_macro=roc_auc_score(y_, Pr, multi_class="ovr", average="macro"),
                auprc_macro=np.mean(aps), auprc_HER2E=aps[HER2],
                log_loss=log_loss(y_, Pr, labels=range(4)), brier=np.mean(((Pr - Y) ** 2).sum(1)))


def avg(rep, model, idx):
    vals = [fast(y[idx], PROB[(rep, model, r)][idx]) for r in range(3)]
    return {k: np.mean([v[k] for v in vals]) for k in BOOT}


ref_full = avg("delta", "ANN", np.arange(len(y)))
ref_boot = [avg("delta", "ANN", ix) for ix in idxs]
crow = []
for _, b in best.iterrows():
    if b.model == "ANN" and b.rep == "delta":
        continue
    full = avg(b.rep, b.model, np.arange(len(y)))
    boots = [avg(b.rep, b.model, ix) for ix in idxs]
    for k in BOOT:
        d = np.array([bb[k] - rr[k] for bb, rr in zip(boots, ref_boot)])
        crow.append(dict(model=b.model, rep=b.rep, metric=k, diff=full[k] - ref_full[k],
                         lo=np.percentile(d, 2.5), hi=np.percentile(d, 97.5)))
    print("bootstrap", b.model, flush=True)
pd.DataFrame(crow).to_csv(OUT / "metrics_panel_vs_gain.csv", index=False)
pd.set_option("display.width", 250)
cols = ["model", "rep"] + [f"{m}_mean" for m in HIGHER + LOWER] + ["rank_class", "rank_discrim", "rank_prob", "rank_overall"]
print(best[cols].round(3).to_string(index=False))
