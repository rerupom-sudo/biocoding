# %% 18_xgb_shap.py — 해석 비교용: R7(유전자 5,000) + XGBoost, 외부 시험 겹의 TreeSHAP(pred_contribs)
# 유전자 중요도 = 아형별로 세 채널 |SHAP| 평균의 합. 출력: glasso/shap_gene_importance.csv (split·아형·유전자·중요도·채널 몫)
import os
os.environ["OMP_NUM_THREADS"] = "2"
import sys, time
import numpy as np, pandas as pd, xgboost as xgb
from sklearn.utils.class_weight import compute_sample_weight
sys.path.insert(0, os.path.dirname(__file__))
import gainx as gx

TOP = 5000
OUT = gx.ROOT / "prelim/results/brca_prelim/glasso"
D = gx.load(gx.ROOT / "data/brca"); PRE = gx.precompute(D, [1]); Y = D["y"]; GENES = np.array(D["genes"])
pidx = {p: i for i, p in enumerate(D["pid"])}
spl = pd.read_csv(gx.ROOT / "compare/20261028_nested_cv/splits_outer.csv")
SPLITS = [(r, f, np.setdiff1d(np.arange(len(Y)), np.sort(g.patient.map(pidx).values)), np.sort(g.patient.map(pidx).values))
          for (r, f), g in spl.groupby(["repeat", "fold"])]
CH = np.array(["expression", "miRNA", "CpG"])
rows, oof, t0 = [], [], time.time()
for k, (r, f, tr, te) in enumerate(SPLITS):
    rp = gx.Rep("channels", D, PRE, top_genes=TOP).fit(tr)
    Xtr, Xte = rp.transform(tr), rp.transform(te)
    nG = len(rp.G); kept = np.where(rp.keep)[0]; gene_of, ch_of = kept % nG, kept // nG
    m = xgb.XGBClassifier(n_estimators=300, max_depth=4, learning_rate=0.1, subsample=0.8, colsample_bytree=0.5,
                          n_jobs=2, random_state=0, eval_metric="mlogloss")
    m.fit(Xtr, Y[tr], sample_weight=compute_sample_weight("balanced", Y[tr]))
    P = m.predict_proba(Xte)
    oof += [dict(patient=D["pid"][i], repeat=r, fold=f, model="XGB_R7_5000", y_true=int(Y[i]),
                 **{f"p_{c}": P[j, n] for n, c in enumerate(gx.CLASSES)}) for j, i in enumerate(te)]
    contrib = m.get_booster().predict(xgb.DMatrix(Xte), pred_contribs=True)      # (n, 4, p+1)
    mabs = np.abs(contrib[:, :, :-1]).mean(0)                                       # (4, p)
    for c in range(4):
        df = pd.DataFrame(dict(gene=GENES[rp.G[gene_of]], channel=CH[ch_of], imp=mabs[c]))
        g = df.groupby("gene").imp.sum()
        share = df.pivot_table(index="gene", columns="channel", values="imp", aggfunc="sum").fillna(0)
        share = share.div(share.sum(1), axis=0)
        top = g[g > 0].sort_values(ascending=False)
        for gene, v in top.items():
            rows.append(dict(split=k, cls=gx.CLASSES[c], gene=gene, importance=v,
                             **{f"share_{ch}": share.loc[gene].get(ch, 0.0) for ch in CH}))
    print(f"split {k} F1 {gx.macro_f1(Y[te], P.argmax(1))[0]:.3f} 경과 {(time.time() - t0) / 60:.1f}분", flush=True)
pd.DataFrame(rows).to_csv(OUT / "shap_gene_importance.csv", index=False)
pd.DataFrame(oof).to_csv(OUT / "oof_xgb.csv", index=False)
