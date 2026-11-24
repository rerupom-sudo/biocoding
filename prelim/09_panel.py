# %% 09_panel.py — E7 분류기 패널: 논문 기준선 + 회귀 계열(벌점) + 앙상블(bagging·boosting)
# 사용: .venv/bin/python prelim/09_panel.py prelim/config_brca.yaml
# 표현(cfg.e7_reps) × 분류기(아래 PANEL) × 외부 5겹 × 3반복 (E1 과 같은 분할). 튜닝이 있는 분류기는 내부 3겹 macro-F1.
# 표현의 유전자·CpG 선택·표준화는 외부·내부 훈련 겹마다 다시 적합한다 (gainx.Rep).
# DNN(논문 ANN 300-100-25)은 TensorFlow 라 03_ann.py 에서 같은 분할로 따로 돌린다.
import os
for v in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"]:
    os.environ[v] = "1"
import sys, time, warnings, multiprocessing as mp
import numpy as np, pandas as pd, yaml
from sklearn.base import clone
from sklearn.linear_model import LogisticRegression
from sklearn.multiclass import OneVsRestClassifier
from sklearn.decomposition import PCA
from sklearn.neighbors import KNeighborsClassifier
from sklearn.ensemble import (RandomForestClassifier, BaggingClassifier, AdaBoostClassifier,
                              HistGradientBoostingClassifier)
from sklearn.tree import DecisionTreeClassifier
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedKFold
from sklearn.utils.class_weight import compute_sample_weight
from sklearn.exceptions import ConvergenceWarning
from xgboost import XGBClassifier
sys.path.insert(0, os.path.dirname(__file__))
import gainx as gx

cfg = yaml.safe_load(open(sys.argv[1]))
OUT = gx.ROOT / "prelim/results" / cfg["run_id"]
D = gx.load(gx.ROOT / cfg["data_dir"])
R = cfg["representation"]
PRE = gx.precompute(D, R["shuffle_seeds"])
Y = D["y"]
cv = cfg["cv"]
SPLITS = list(RepeatedStratifiedKFold(n_splits=cv["folds"], n_repeats=cv["repeats"],
                                      random_state=cv["seed"]).split(Y, Y))


class SkglmOvR:
    """SCAD / MCP 벌점 로지스틱 (skglm, 이진) 을 one-vs-rest 로 묶고 확률을 정규화. alpha 는 alpha_max 의 비율."""
    def __init__(self, penalty="scad", ratio=0.1, gamma=3.7):
        self.penalty, self.ratio, self.gamma = penalty, ratio, gamma

    def fit(self, X, y):
        from skglm import GeneralizedLinearEstimator
        from skglm.datafits import Logistic
        from skglm.penalties import SCAD, MCPenalty
        from skglm.solvers import AndersonCD
        self.classes_ = np.unique(y)
        self.W, self.b = [], []
        for c in self.classes_:
            yy = np.where(y == c, 1.0, -1.0)
            amax = np.max(np.abs(X.T @ yy)) / (2 * len(yy))
            pen = (SCAD if self.penalty == "scad" else MCPenalty)(alpha=self.ratio * amax, gamma=self.gamma)
            m = GeneralizedLinearEstimator(Logistic(), pen, AndersonCD(fit_intercept=True, max_iter=200)).fit(X, yy)
            self.W.append(np.ravel(m.coef_)); self.b.append(float(np.ravel(getattr(m, "intercept_", 0.0))[0]))
        self.W, self.b = np.array(self.W), np.array(self.b)
        return self

    def predict_proba(self, X):
        p = 1 / (1 + np.exp(-(X @ self.W.T + self.b)))
        return p / p.sum(1, keepdims=True)

    def predict(self, X):
        return self.classes_[self.predict_proba(X).argmax(1)]


def lr(**kw):
    return LogisticRegression(max_iter=3000, tol=1e-3, **kw)


# 이름: (만드는 함수(파라미터) , 튜닝 격자, 클래스 가중 방식, 군)
PANEL = {
    # 논문 기준선 (논문 설정 그대로: 기본값, 클래스 가중 없음)
    "LR_paper":   (lambda p: OneVsRestClassifier(lr()), [{}], None, "논문 기준선"),
    "KNN_paper":  (lambda p: KNeighborsClassifier(n_neighbors=4), [{}], None, "논문 기준선"),
    "RF_paper":   (lambda p: RandomForestClassifier(n_jobs=1, random_state=0), [{}], None, "논문 기준선"),
    # 회귀 계열
    "LR_PCA50":   (lambda p: "pca_lr", [{}], "balanced", "회귀"),          # 고전적(벌점 없는) 로지스틱: 주성분 50개
    "Ridge":      (lambda p: lr(penalty="l2", C=p["C"], class_weight="balanced"),
                   [{"C": c} for c in [0.001, 0.01, 0.1, 1.0]], None, "회귀"),
    "Lasso":      (lambda p: lr(penalty="l1", solver="saga", C=p["C"], class_weight="balanced"),
                   [{"C": c} for c in [0.01, 0.1, 1.0, 10.0]], None, "회귀"),
    "ElasticNet": (lambda p: lr(penalty="elasticnet", solver="saga", l1_ratio=0.5, C=p["C"], class_weight="balanced"),
                   [{"C": c} for c in [0.01, 0.1, 1.0, 10.0]], None, "회귀"),
    "SCAD":       (lambda p: SkglmOvR("scad", p["r"]), [{"r": r} for r in [0.5, 0.2, 0.1, 0.05]], None, "회귀"),
    "MCP":        (lambda p: SkglmOvR("mcp", p["r"]), [{"r": r} for r in [0.5, 0.2, 0.1, 0.05]], None, "회귀"),
    # 앙상블 — bagging
    "Bagging":    (lambda p: BaggingClassifier(DecisionTreeClassifier(class_weight="balanced"), n_estimators=300,
                                               n_jobs=1, random_state=0), [{}], None, "Bagging"),
    "RF":         (lambda p: RandomForestClassifier(n_estimators=500, max_features="sqrt", class_weight="balanced",
                                                    n_jobs=1, random_state=0), [{}], None, "Bagging"),
    # 앙상블 — boosting
    "AdaBoost":   (lambda p: AdaBoostClassifier(DecisionTreeClassifier(max_depth=2), n_estimators=300,
                                                learning_rate=0.5, random_state=0), [{}], "sample", "Boosting"),
    "GBM":        (lambda p: HistGradientBoostingClassifier(max_iter=300, learning_rate=0.1, max_depth=4,
                                                            class_weight="balanced", random_state=0), [{}], None, "Boosting"),
    "XGBoost":    (lambda p: XGBClassifier(**cfg["xgb"], n_jobs=1, random_state=0, eval_metric="mlogloss"),
                   [{}], "sample", "Boosting"),
}


def make_fit(name, p, X, y):
    build, _, wmode, _ = PANEL[name]
    m = build(p)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always", ConvergenceWarning)
        if m == "pca_lr":
            pca = PCA(n_components=min(50, X.shape[1], len(y) - 1), random_state=0).fit(X)
            clf = lr(penalty=None, class_weight="balanced").fit(pca.transform(X), y)
            m = (pca, clf)
        elif wmode == "sample":
            m.fit(X, y, sample_weight=compute_sample_weight("balanced", y))
        else:
            m.fit(X, y)
    return m, not any(issubclass(x.category, ConvergenceWarning) for x in w)


def proba(m, X):
    if isinstance(m, tuple):
        return m[1].predict_proba(m[0].transform(X))
    return m.predict_proba(X)


def job(args):
    kind, name, k = args
    tr, te = SPLITS[k]
    t0 = time.time()
    grid = PANEL[name][1]
    best, inner_scores, noconv = grid[0], {}, 0
    if len(grid) > 1:
        inner = StratifiedKFold(3, shuffle=True, random_state=cv["seed"] + k)
        sc = {i: [] for i in range(len(grid))}
        for itr, iva in inner.split(tr, Y[tr]):
            a, b = tr[itr], tr[iva]
            rp = gx.Rep(kind, D, PRE, R["top_genes"], R["top_cpg"]).fit(a)
            Xa, Xb = rp.transform(a), rp.transform(b)
            for i, p in enumerate(grid):
                m, ok = make_fit(name, p, Xa, Y[a]); noconv += not ok
                sc[i].append(gx.macro_f1(Y[b], proba(m, Xb).argmax(1))[0])
        inner_scores = {i: np.mean(v) for i, v in sc.items()}
        best = grid[max(inner_scores, key=lambda i: (round(inner_scores[i], 10), -i))]   # 동점: 격자 앞쪽(강한 벌점)
    rp = gx.Rep(kind, D, PRE, R["top_genes"], R["top_cpg"]).fit(tr)
    m, ok = make_fit(name, best, rp.transform(tr), Y[tr])
    P = proba(m, rp.transform(te))
    log = dict(rep=kind, model=name, group=PANEL[name][3], split=k, best=str(best), converged=ok,
               inner_noconv=noconv, n_features=int(rp.keep.sum()), seconds=round(time.time() - t0, 1))
    return log, (kind, name, k, te, P)


if __name__ == "__main__":
    t_start = time.time()
    jobs = [(kind, name, k) for kind in cfg["e7_reps"] for name in PANEL for k in range(len(SPLITS))]
    # 오래 걸리는 작업부터 (벌점 회귀 튜닝)
    jobs.sort(key=lambda j: -len(PANEL[j[1]][1]))
    print(f"E7 작업 {len(jobs)}개 (표현 {len(cfg['e7_reps'])} × 분류기 {len(PANEL)} × 분할 {len(SPLITS)})", flush=True)
    logs, rows = [], []
    with mp.get_context("fork").Pool(cfg["n_jobs"]) as pool:
        for i, (lg, (kind, name, k, te, P)) in enumerate(pool.imap_unordered(job, jobs)):
            logs.append(lg)
            r_i, f_i = divmod(k, cv["folds"])
            rows += [[D["pid"][j], r_i, f_i, kind, None, name, int(Y[j]), *P[n]] for n, j in enumerate(te)]
            if (i + 1) % 40 == 0:
                print(f"  {i + 1}/{len(jobs)}  경과 {(time.time() - t_start) / 60:.1f}분", flush=True)
    cols = ["patient", "repeat", "fold", "rep", "shuffle_seed", "model", "y_true"] + [f"p_{c}" for c in gx.CLASSES]
    pd.DataFrame(rows, columns=cols).to_csv(OUT / "oof_predictions_e7.csv", index=False)
    pd.DataFrame(logs).sort_values(["rep", "model", "split"]).to_csv(OUT / "fit_log_e7.csv", index=False)
    print(f"완료 {(time.time() - t_start) / 60:.1f}분", flush=True)
