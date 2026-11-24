# %% run_brief.py — 공통 브리프(../brief.md) 구현 (Claude). DNN 을 뺀 분류기의 설계 A(고정 표현)·설계 B(중첩).
# 사용: .venv/bin/python compare/20261028_nested_cv/claude/run_brief.py [n_jobs] [classifiers…]
#   분류기 생략 시 브리프의 5개(LR_paper Ridge ElasticNet RF XGBoost). 확장 분류기도 이름으로 지정 가능.
# 출력: claude/parts/<분류기>_{fixed,nested}.csv(OOF) · <분류기>_selection.csv
import os
for v in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"]:
    os.environ[v] = "1"
import sys, time, warnings, pathlib, multiprocessing as mp
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.multiclass import OneVsRestClassifier
from sklearn.ensemble import RandomForestClassifier, BaggingClassifier, AdaBoostClassifier, HistGradientBoostingClassifier
from sklearn.neighbors import KNeighborsClassifier
from sklearn.tree import DecisionTreeClassifier
from sklearn.decomposition import PCA
from sklearn.model_selection import StratifiedKFold
from sklearn.utils.class_weight import compute_sample_weight
from sklearn.exceptions import ConvergenceWarning
from xgboost import XGBClassifier

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "prelim"))
import gainx as gx

REPS = ["mrna", "concat", "delta", "channels"]
D = gx.load(ROOT / "data/brca")
PRE = gx.precompute(D, [1])
Y = D["y"]
pid_index = {p: i for i, p in enumerate(D["pid"])}
spl = pd.read_csv(HERE.parent / "splits_outer.csv")
SPLITS = []
for (r, k), g in spl.groupby(["repeat", "fold"]):
    te = np.sort(g.patient.map(pid_index).values)
    SPLITS.append((r, k, np.setdiff1d(np.arange(len(Y)), te), te))


def lr(**kw):
    return LogisticRegression(max_iter=3000, tol=1e-3, **kw)


class SkglmOvR:
    def __init__(self, penalty, ratio, gamma=3.7):
        self.penalty, self.ratio, self.gamma = penalty, ratio, gamma

    def fit(self, X, y, sample_weight=None):
        from skglm import GeneralizedLinearEstimator
        from skglm.datafits import Logistic
        from skglm.penalties import SCAD, MCPenalty
        from skglm.solvers import AndersonCD
        self.W, self.b = [], []
        for c in range(4):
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


class PCALogit:
    def fit(self, X, y, sample_weight=None):
        self.pca = PCA(n_components=min(50, X.shape[1], len(y) - 1), random_state=0).fit(X)
        self.m = lr(penalty=None, class_weight="balanced").fit(self.pca.transform(X), y)
        return self

    def predict_proba(self, X):
        return self.m.predict_proba(self.pca.transform(X))


# 이름: (생성자(파라미터), 격자, 표본 가중 사용 여부)
CLF = {
    "LR_paper":   (lambda p: OneVsRestClassifier(lr()), [{}], False),
    "Ridge":      (lambda p: lr(penalty="l2", C=p["C"], class_weight="balanced"), [{"C": c} for c in [0.001, 0.01, 0.1, 1]], False),
    "ElasticNet": (lambda p: lr(penalty="elasticnet", solver="saga", l1_ratio=0.5, C=p["C"], class_weight="balanced"),
                   [{"C": c} for c in [0.01, 0.1, 1, 10, 100]], False),
    "RF":         (lambda p: RandomForestClassifier(n_estimators=500, max_features="sqrt", class_weight="balanced",
                                                    n_jobs=1, random_state=0), [{}], False),
    "XGBoost":    (lambda p: XGBClassifier(n_estimators=300, max_depth=4, learning_rate=0.1, subsample=0.8,
                                           colsample_bytree=0.5, n_jobs=1, random_state=0, eval_metric="mlogloss"), [{}], True),
    # 확장 분류기 (브리프 밖, 중첩 교차검증 전체 패널용)
    "KNN_paper":  (lambda p: KNeighborsClassifier(n_neighbors=4), [{}], False),
    "RF_paper":   (lambda p: RandomForestClassifier(n_jobs=1, random_state=0), [{}], False),
    "LR_PCA50":   (lambda p: PCALogit(), [{}], False),
    "Lasso":      (lambda p: lr(penalty="l1", solver="saga", C=p["C"], class_weight="balanced"),
                   [{"C": c} for c in [0.01, 0.1, 1, 10, 100]], False),
    "SCAD":       (lambda p: SkglmOvR("scad", p["r"]), [{"r": r} for r in [0.5, 0.2, 0.1, 0.05]], False),
    "MCP":        (lambda p: SkglmOvR("mcp", p["r"]), [{"r": r} for r in [0.5, 0.2, 0.1, 0.05]], False),
    "Bagging":    (lambda p: BaggingClassifier(DecisionTreeClassifier(class_weight="balanced"), n_estimators=300,
                                               n_jobs=1, random_state=0), [{}], False),
    "AdaBoost":   (lambda p: AdaBoostClassifier(DecisionTreeClassifier(max_depth=2), n_estimators=300,
                                                learning_rate=0.5, random_state=0), [{}], True),
    "GBM":        (lambda p: HistGradientBoostingClassifier(max_iter=300, learning_rate=0.1, max_depth=4,
                                                            class_weight="balanced", random_state=0), [{}], False),
}


def fit(name, p, X, y):
    build, _, sw = CLF[name]
    m = build(p)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always", ConvergenceWarning)
        m.fit(X, y, sample_weight=compute_sample_weight("balanced", y)) if sw else m.fit(X, y)
    return m, not any(issubclass(x.category, ConvergenceWarning) for x in w)


def inner_select(name, tr, reps, k):
    """내부 층화 3겹에서 (표현, 하이퍼파라미터) 조합의 평균 macro-F1. 표현 적합도 내부 훈련 겹에서."""
    grid = CLF[name][1]
    cand = [(r, i) for r in reps for i in range(len(grid))]
    if len(cand) == 1:
        return cand[0], {}, 0
    sc = {c: [] for c in cand}; noconv = 0
    for itr, iva in StratifiedKFold(3, shuffle=True, random_state=1000 + k).split(tr, Y[tr]):
        a, b = tr[itr], tr[iva]
        for r in reps:
            rp = gx.Rep(r, D, PRE).fit(a); Xa, Xb = rp.transform(a), rp.transform(b)
            for i, p in enumerate(grid):
                m, ok = fit(name, p, Xa, Y[a]); noconv += not ok
                sc[(r, i)].append(gx.macro_f1(Y[b], m.predict_proba(Xb).argmax(1))[0])
    mean = {c: np.mean(v) for c, v in sc.items()}
    best = max(cand, key=lambda c: (round(mean[c], 10), -REPS.index(c[0]), -c[1]))   # 동점: 표현 순서, 강한 벌점
    return best, mean, noconv


def job(args):
    design, name, rep, k = args
    r_i, f_i, tr, te = SPLITS[k]
    t0 = time.time()
    reps = REPS if design == "nested" else [rep]
    (rsel, gi), mean, noconv = inner_select(name, tr, reps, k)
    p = CLF[name][1][gi]
    rp = gx.Rep(rsel, D, PRE).fit(tr)
    m, ok = fit(name, p, rp.transform(tr), Y[tr])
    P = m.predict_proba(rp.transform(te))
    sel = dict(design=design, classifier=name, outer_split=k, repeat=r_i, fold=f_i, representation=rsel,
               hyperparameter=str(p), converged=ok, inner_noconv=noconv, seconds=round(time.time() - t0, 1))
    return sel, (design, name, "nested" if design == "nested" else rep, r_i, f_i, te, P)


if __name__ == "__main__":
    n_jobs = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    names = sys.argv[2:] or ["LR_paper", "Ridge", "ElasticNet", "RF", "XGBoost"]
    (HERE / "parts").mkdir(exist_ok=True)
    jobs = [("fixed", n, r, k) for n in names for r in REPS for k in range(15)] + \
           [("nested", n, None, k) for n in names for k in range(15)]
    jobs.sort(key=lambda j: -(len(CLF[j[1]][1]) * (4 if j[0] == "nested" else 1)))
    t0 = time.time(); print(f"작업 {len(jobs)}개, 분류기 {names}", flush=True)
    sels, rows = [], []
    with mp.get_context("fork").Pool(n_jobs) as pool:
        for i, (s, (des, name, rep, r_i, f_i, te, P)) in enumerate(pool.imap_unordered(job, jobs)):
            sels.append(s)
            rows += [[des, D["pid"][j], r_i, f_i, rep, name, int(Y[j]), *P[n]] for n, j in enumerate(te)]
            if (i + 1) % 20 == 0:
                print(f"  {i + 1}/{len(jobs)} 경과 {(time.time() - t0) / 60:.1f}분", flush=True)
    cols = ["design", "patient", "repeat", "fold", "representation", "classifier", "y_true"] + [f"p_{c}" for c in gx.CLASSES]
    oof = pd.DataFrame(rows, columns=cols); sel = pd.DataFrame(sels)
    tag = "_".join(names) if sys.argv[2:] else "brief"
    oof.to_csv(HERE / "parts" / f"oof_{tag}.csv", index=False)
    sel.to_csv(HERE / "parts" / f"selection_{tag}.csv", index=False)
    print(f"완료 {(time.time() - t0) / 60:.1f}분", flush=True)
