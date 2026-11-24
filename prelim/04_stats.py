# %% 04_stats.py — OOF 예측 → 반복별 pooled 지표, 겹별 지표, 요약, 확증 대비(H1~H4), 후기 융합
# 사용: .venv/bin/python prelim/04_stats.py prelim/config_brca.yaml
import os, sys
import numpy as np, pandas as pd, yaml
sys.path.insert(0, os.path.dirname(__file__))
import gainx as gx

cfg = yaml.safe_load(open(sys.argv[1]))
OUT = gx.ROOT / "prelim/results" / cfg["run_id"]
P_COLS = [f"p_{c}" for c in gx.CLASSES]

oof = pd.read_csv(OUT / "oof_predictions.csv")
if (OUT / "oof_predictions_e7.csv").exists():        # E2 의 RF·XGB 는 E7 분류기 패널(같은 설정, 표현 4종)로 대체
    oof = oof[~oof.model.isin(["RF", "XGB"])]
for extra in ["oof_predictions_ann.csv", "oof_predictions_e3.csv", "oof_predictions_e5.csv", "oof_predictions_e6.csv", "oof_predictions_e7.csv"]:
    if (OUT / extra).exists():
        oof = pd.concat([oof, pd.read_csv(OUT / extra)], ignore_index=True)
oof["shuffle_seed"] = oof["shuffle_seed"].fillna(-1).astype(int)

# %% 후기 융합: 같은 환자·반복의 R1·R2·R3 EN 확률 평균
base = oof[(oof.model == "EN") & oof.rep.isin(["mrna", "mirna", "cpg"])]
lf = base.groupby(["patient", "repeat", "fold", "y_true"], as_index=False)[P_COLS].mean()
lf["rep"], lf["model"], lf["shuffle_seed"] = "late_fusion", "LF", -1
oof = pd.concat([oof, lf[oof.columns]], ignore_index=True)

# %% 무결성: 조합·반복마다 환자 669명이 정확히 한 번, 확률 합 1
n_pat = oof.patient.nunique()
chk = oof.groupby(["rep", "model", "shuffle_seed", "repeat"]).patient.agg(["count", "nunique"])
assert (chk["count"] == n_pat).all() and (chk["nunique"] == n_pat).all(), "OOF 무결성 실패"
assert np.allclose(oof[P_COLS].sum(1), 1, atol=1e-4)

KEY = ["rep", "model", "shuffle_seed"]
# %% 반복별 pooled 지표 / 겹별 macro-F1
rep_rows, fold_rows = [], []
for key, g in oof.groupby(KEY + ["repeat"]):
    rep_rows.append(dict(zip(KEY + ["repeat"], key), **gx.all_metrics(g.y_true.values, g[P_COLS].values)))
    for fk, h in g.groupby("fold"):
        fold_rows.append(dict(zip(KEY + ["repeat"], key), fold=fk,
                              f1_macro=gx.macro_f1(h.y_true.values, h[P_COLS].values.argmax(1))[0]))
mrep, mfold = pd.DataFrame(rep_rows), pd.DataFrame(fold_rows)
mrep.to_csv(OUT / "metrics_repeat.csv", index=False)
mfold.to_csv(OUT / "metrics_fold.csv", index=False)

# %% 요약: 반복 3개의 평균 ± SD. 셔플은 시드별 점(반복 평균) + 시드 평균
mcols = [c for c in mrep.columns if c not in KEY + ["repeat"]]
per_seed = mrep.groupby(KEY)[mcols].mean().reset_index()
per_seed[per_seed.rep == "delta_shuffled"].to_csv(OUT / "shuffle_points.csv", index=False)
agg = mrep.copy()
agg.loc[agg.rep == "delta_shuffled", "shuffle_seed"] = -1     # 셔플: 반복마다 5시드 점수 평균 후 요약
agg = agg.groupby(KEY + ["repeat"])[mcols].mean().reset_index()
summ = agg.groupby(["rep", "model"])[mcols].agg(["mean", "std"])
summ.columns = [f"{a}_{b}" for a, b in summ.columns]
summ = summ.reset_index()
summ.to_csv(OUT / "metrics_summary.csv", index=False)

# %% 확증 대비 H1~H4 (EN): 환자 단위 층화 짝지은 bootstrap (1차) + Nadeau–Bengio 보정 t (보조)
y = oof[(oof.rep == "mrna") & (oof.model == "EN") & (oof.repeat == 0)].sort_values("patient").y_true.values
pid = np.sort(oof.patient.unique())

def preds(rep):
    g = oof[(oof.rep == rep) & (oof.model == "EN")]
    out = {}
    for r, h in g.groupby("repeat"):
        out[r] = [s.set_index("patient").loc[pid, P_COLS].values.argmax(1) for _, s in h.groupby("shuffle_seed")]
    return out

def fold_f1(rep):
    g = mfold[(mfold.rep == rep) & (mfold.model == "EN")]
    return g.groupby(["repeat", "fold"]).f1_macro.mean().sort_index().values   # 셔플: 겹마다 5시드 평균

n_test = oof[(oof.rep == "mrna") & (oof.model == "EN")].groupby(["repeat", "fold"]).size()
ratio = float(np.mean(n_test / (n_pat - n_test)))
B = cfg["bootstrap"]
rows = []
for h, (a, b) in cfg["contrasts"].items():
    obs, lo, hi, p = gx.bootstrap_contrast(y, preds(a), preds(b), n=B["n"], seed=B["seed"])
    t, pt = gx.nb_corrected_t(fold_f1(a) - fold_f1(b), ratio)
    rows.append(dict(hypothesis=h, contrast=f"{a} - {b}", diff_f1_macro=obs, ci_low=lo, ci_high=hi,
                     p_boot=p, nb_t=t, nb_p=pt))
con = pd.DataFrame(rows)
con["p_holm"] = gx.holm(con.p_boot)
con["nb_p_holm"] = gx.holm(con.nb_p)
con["test_train_ratio"] = ratio
con.to_csv(OUT / "contrasts.csv", index=False)

# %% 유전자 범주별 δ (miRNA 이름 정리 후, 전체 유전자)
D = gx.load(gx.ROOT / cfg["data_dir"]); dl = gx.delta_matrix(D["MI"], D["CG"], D["A_mi"], D["A_cg"])
has_mi = np.asarray(D["A_mi"].sum(1)).ravel() > 0; has_cg = np.asarray(D["A_cg"].sum(1)).ravel() > 0
cat = np.select([has_mi & has_cg, has_mi, has_cg], ["both", "miRNA_only", "CpG_only"], "none")
pd.DataFrame([dict(category=c, n_genes=int((cat == c).sum()), delta_mean=dl[:, cat == c].mean(),
                   delta_between_patient_sd=dl[:, cat == c].std(axis=0).mean())
              for c in ["both", "miRNA_only", "CpG_only", "none"]]).to_csv(OUT / "delta_by_category.csv", index=False)

pd.set_option("display.width", 200)
print(summ[["rep", "model", "f1_macro_mean", "f1_macro_std", "balanced_acc_mean", "auroc_macro_mean",
            "brier_mean", "f1_HER2E_mean"]].round(3).to_string(index=False))
print(con.round(4).to_string(index=False))
