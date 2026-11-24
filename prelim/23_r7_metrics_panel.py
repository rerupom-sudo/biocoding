# %% 23_r7_metrics_panel.py — R7 확장 모형의 종합 지표, 순위, 핵심 쌍의 지표별 짝지은 bootstrap
# 지표: 반복마다 669명 OOF 로 계산 → 3반복 평균. bootstrap: 환자 단위 층화 1,000회, 3반복 평균의 차이.
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import gainx as gx

R = gx.ROOT / "prelim/results/brca_prelim"; G = R / "glasso"
P = [f"p_{c}" for c in gx.CLASSES]
o1 = pd.read_csv(G / "oof.csv"); o1["key"] = o1.model + "|" + o1.rep
o2 = pd.read_csv(R / "gainl/oof.csv"); o2["key"] = o2.model + "|R7"
o3 = pd.read_csv(G / "oof_xgb.csv"); o3["key"] = "XGB|channels"
oof = pd.concat([o1, o2, o3], ignore_index=True)
oof = oof[~oof.key.str.contains("shuffled") & (oof.key != "linear_expr|R7")]
pid = np.sort(oof.patient.unique())
y = oof[oof.key == "XGB|channels"].drop_duplicates("patient").set_index("patient").loc[pid].y_true.values.astype(int)
PROB = {(k, r): g.set_index("patient").loc[pid, P].values for (k, r), g in oof.groupby(["key", "repeat"])}
PROB = {k: v / v.sum(1, keepdims=True) for k, v in PROB.items()}
KEYS = sorted({k for k, _ in PROB})
NAME = {"XGB|channels": "XGBoost", "EN|channels": "Elastic-net", "GL|channels": "Group lasso",
        "SGL|channels": "Sparse group lasso", "gainl|R7": "GAIN-L"}

per = pd.DataFrame([dict(key=k, repeat=r, **gx.full_metrics(y, Pr)) for (k, r), Pr in PROB.items()])
MET = [c for c in per.columns if c not in ("key", "repeat")]
summ = per.groupby("key")[MET].mean()
HIGH = ["f1_macro", "balanced_acc", "accuracy", "mcc", "kappa", "auroc_macro", "auprc_macro", "auprc_HER2E",
        "f1_LumA", "f1_LumB", "f1_HER2E", "f1_Basal"]
LOW = ["log_loss", "brier", "ece"]
rk = pd.concat([summ[HIGH].rank(ascending=False), summ[LOW].rank()], axis=1)
summ["rank_class"] = rk[["f1_macro", "balanced_acc", "mcc", "kappa", "f1_LumB", "f1_HER2E"]].mean(1)
summ["rank_discrim"] = rk[["auroc_macro", "auprc_macro", "auprc_HER2E"]].mean(1)
summ["rank_prob"] = rk[LOW].mean(1)
summ["rank_overall"] = rk.mean(1)
summ = summ.rename(index=NAME).sort_values("rank_overall")
summ.to_csv(G / "r7_metrics_panel.csv")
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(summ.round(3).T.to_string())

# %% 핵심 쌍: 지표별 차이 (A − B), 95% 구간
from sklearn.metrics import roc_auc_score, matthews_corrcoef, log_loss, average_precision_score
rng = np.random.default_rng(2026); strata = [np.where(y == c)[0] for c in range(4)]
IDX = [np.concatenate([rng.choice(s, len(s), replace=True) for s in strata]) for _ in range(1000)]
def fast(yy, Pr):
    pred = Pr.argmax(1); Y = np.eye(4)[yy]
    return dict(f1_macro=gx.macro_f1(yy, pred)[0], mcc=matthews_corrcoef(yy, pred),
                auroc_macro=roc_auc_score(yy, Pr, multi_class="ovr", average="macro"),
                auprc_macro=np.mean([average_precision_score(Y[:, k], Pr[:, k]) for k in range(4)]),
                log_loss=log_loss(yy, Pr, labels=range(4)), brier=np.mean(((Pr - Y) ** 2).sum(1)), ece=gx.ece_score(yy, Pr))
def avg(k, ix):
    v = [fast(y[ix], PROB[(k, r)][ix]) for r in range(3)]
    return {m: np.mean([d[m] for d in v]) for m in v[0]}
PAIRS = [("SGL|channels", "GL|channels"), ("SGL|channels", "XGB|channels"), ("GL|channels", "XGB|channels"),
         ("SGL|channels", "EN|channels"), ("EN|channels", "XGB|channels")]
need = sorted({k for p in PAIRS for k in p})
full = {k: avg(k, np.arange(len(y))) for k in need}
boot = {k: [avg(k, ix) for ix in IDX] for k in need}
rows = []
for a, b in PAIRS:
    for m in full[a]:
        d = np.array([x[m] - z[m] for x, z in zip(boot[a], boot[b])])
        rows.append(dict(A=NAME[a], B=NAME[b], metric=m, diff=full[a][m] - full[b][m],
                         lo=np.percentile(d, 2.5), hi=np.percentile(d, 97.5)))
bt = pd.DataFrame(rows); bt.to_csv(G / "r7_metrics_pairs.csv", index=False)
bt["ci"] = bt.apply(lambda r: f"{r['diff']:+.3f} [{r.lo:+.3f}, {r.hi:+.3f}]" + (" *" if r.lo > 0 or r.hi < 0 else ""), axis=1)
print(bt.pivot_table(index="metric", columns=["A", "B"], values="ci", aggfunc="first").to_string())
