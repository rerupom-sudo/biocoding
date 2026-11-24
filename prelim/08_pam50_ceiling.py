# %% 08_pam50_ceiling.py — 성능 상한 가늠: PAM50 정의 유전자 50개만 쓴 EN (같은 외부 분할 5×3, 내부 3겹 C 선택)
import os
for v in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"]:
    os.environ[v] = "2"
import sys, numpy as np, pandas as pd, yaml
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import RepeatedStratifiedKFold, GridSearchCV, StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
sys.path.insert(0, os.path.dirname(__file__))
import gainx as gx

cfg = yaml.safe_load(open(sys.argv[1]))
PAM50 = """ACTR3B ANLN BAG1 BCL2 BIRC5 BLVRA CCNB1 CCNE1 CDC20 CDC6 CDH3 CENPF CEP55 CXXC5 EGFR ERBB2 ESR1 EXO1
FGFR4 FOXA1 FOXC1 GPR160 GRB7 KIF2C KRT14 KRT17 KRT5 MAPT MDM2 MELK MIA MKI67 MLPH MMP11 MYBL2 MYC NAT1 NDC80
NUF2 ORC6 PGR PHGDH PTTG1 RRM2 SFRP1 SLC39A6 TMEM45B TYMS UBE2C UBE2T""".split()
D = gx.load(gx.ROOT / cfg["data_dir"])
idx = [D["genes"].index(g) for g in PAM50 if g in D["genes"]]
print("PAM50 유전자 중 자료에 있는 수:", len(idx))
X, y = D["logE"][:, idx], D["y"]
cv = cfg["cv"]
splits = RepeatedStratifiedKFold(n_splits=cv["folds"], n_repeats=cv["repeats"], random_state=cv["seed"])
oof = {r: np.zeros((len(y), 4)) for r in range(cv["repeats"])}
for k, (tr, te) in enumerate(splits.split(X, y)):
    m = GridSearchCV(make_pipeline(StandardScaler(), LogisticRegression(
        penalty="elasticnet", solver="saga", l1_ratio=0.5, tol=1e-3, max_iter=5000, class_weight="balanced")),
        {"logisticregression__C": [0.01, 0.1, 1.0, 10.0]}, scoring="f1_macro",
        cv=StratifiedKFold(3, shuffle=True, random_state=cv["seed"] + k)).fit(X[tr], y[tr])
    oof[k // cv["folds"]][te] = m.predict_proba(X[te])
res = pd.DataFrame([gx.all_metrics(y, P) for P in oof.values()])
print(res[["f1_macro", "balanced_acc", "auroc_macro", "f1_LumA", "f1_LumB", "f1_HER2E", "f1_Basal"]].agg(["mean", "std"]).round(3))
res.to_csv(gx.ROOT / "prelim/results" / cfg["run_id"] / "pam50_ceiling.csv", index=False)
