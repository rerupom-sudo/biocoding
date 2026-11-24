# %% 02_run.py — E1(통합 표현 비교, EN) + E2(학습 절차 비교, RF·XGB) 실행
# 사용: .venv/bin/python prelim/02_run.py prelim/config_brca.yaml
# 출력: prelim/results/<run_id>/oof_predictions.csv, fit_log.csv, splits.csv, manifest.json
import os
for v in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"]:
    os.environ[v] = "1"
import sys, json, time, hashlib, platform, warnings, multiprocessing as mp
import numpy as np, pandas as pd, yaml, sklearn, xgboost
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedKFold
from sklearn.utils.class_weight import compute_sample_weight
from sklearn.exceptions import ConvergenceWarning
from xgboost import XGBClassifier
sys.path.insert(0, os.path.dirname(__file__))
import gainx as gx

cfg = yaml.safe_load(open(sys.argv[1]))
OUT = gx.ROOT / "prelim/results" / cfg["run_id"]
OUT.mkdir(parents=True, exist_ok=True)

# %% 자료·사전 계산 (fork 로 자식 프로세스와 공유)
D = gx.load(gx.ROOT / cfg["data_dir"])
R = cfg["representation"]
PRE = gx.precompute(D, R["shuffle_seeds"])
Y = D["y"]
cv = cfg["cv"]
SPLITS = list(RepeatedStratifiedKFold(n_splits=cv["folds"], n_repeats=cv["repeats"],
                                      random_state=cv["seed"]).split(Y, Y))


def rep_of(kind, seed, w=0.5):
    return gx.Rep(kind, D, PRE, R["top_genes"], R["top_cpg"], shuffle_seed=seed, w=w)


def en_fit(X, y, C, en, imb="class_weight", seed=0):
    """imb: class_weight(가중, 재표본화 없음) | adasyn(훈련 부분만 재표본화, 가중 없음) | none — 서로 배타."""
    if imb == "adasyn":
        from imblearn.over_sampling import ADASYN
        X, y = ADASYN(sampling_strategy="not majority", random_state=seed).fit_resample(X, y)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always", ConvergenceWarning)
        m = LogisticRegression(penalty="elasticnet", solver="saga", l1_ratio=en["l1_ratio"], C=C,
                               tol=en["tol"], max_iter=en["max_iter"],
                               class_weight="balanced" if imb == "class_weight" else None).fit(X, y)
    return m, not any(issubclass(x.category, ConvergenceWarning) for x in w)


def job_en(args):
    kind, seed, k, imb = (*args, "class_weight") if len(args) == 3 else args
    tr, te = SPLITS[k]
    en, t0 = cfg["en"], time.time()
    inner = StratifiedKFold(en["inner_folds"], shuffle=True, random_state=cv["seed"] + k)
    ws = cfg.get("delta_w_grid", [0.5]) if kind == "delta_w" else [0.5]
    grid = [(w, C) for w in ws for C in en["C"]]
    scores = {g: [] for g in grid}
    n_noconv = 0
    for itr, iva in inner.split(tr, Y[tr]):
        a, b = tr[itr], tr[iva]
        for w in ws:
            rp = rep_of(kind, seed, w).fit(a)          # 내부 훈련 겹에서 다시 적합
            Xa, Xb = rp.transform(a), rp.transform(b)
            for C in en["C"]:
                m, ok = en_fit(Xa, Y[a], C, en, imb, k)
                n_noconv += not ok
                scores[(w, C)].append(gx.macro_f1(Y[b], m.predict(Xb))[0])
    mean_s = {g: np.mean(v) for g, v in scores.items()}
    best_w, best = max(grid, key=lambda g: (round(mean_s[g], 10), -g[1], -abs(g[0] - 0.5)))  # 동점: 강한 정규화, 1:1 쪽
    rp = rep_of(kind, seed, best_w).fit(tr)
    m, ok = en_fit(rp.transform(tr), Y[tr], best, en, imb, k)
    P = m.predict_proba(rp.transform(te))
    name = "EN" if imb == "class_weight" else f"EN-{imb}"
    log = dict(rep=kind, shuffle_seed=seed, model=name, split=k, best_C=best, best_w=best_w, converged=ok,
               inner_noconv=n_noconv, n_features=int(rp.keep.sum()), n_iter=int(np.max(m.n_iter_)),
               seconds=round(time.time() - t0, 1),
               **{f"inner_f1_w{w}_C{C}": round(s, 4) for (w, C), s in mean_s.items()})
    return log, (kind, seed, name, k, te, P)


def job_tree(args):
    kind, model, k = args
    tr, te = SPLITS[k]
    t0 = time.time()
    rp = rep_of(kind, None).fit(tr)
    Xtr, Xte = rp.transform(tr), rp.transform(te)
    if model == "RF":
        m = RandomForestClassifier(**cfg["rf"], class_weight="balanced", n_jobs=1, random_state=k).fit(Xtr, Y[tr])
    else:
        m = XGBClassifier(**cfg["xgb"], n_jobs=1, random_state=k, eval_metric="mlogloss").fit(
            Xtr, Y[tr], sample_weight=compute_sample_weight("balanced", Y[tr]))
    P = m.predict_proba(Xte)
    log = dict(rep=kind, shuffle_seed=None, model=model, split=k, best_C=None, converged=True,
               inner_noconv=0, n_features=int(rp.keep.sum()), n_iter=None, seconds=round(time.time() - t0, 1))
    return log, (kind, None, model, k, te, P)


# %% 실행
if __name__ == "__main__":
    t_start = time.time()
    STAGE = sys.argv[2] if len(sys.argv) > 2 else "e1e2"
    sfx = "" if STAGE == "e1e2" else f"_{STAGE}"
    jobs_en = [(kind, None, k, imb) for kind in cfg["e3_reps"] for imb in ["adasyn", "none"]
               for k in range(len(SPLITS))] if STAGE == "e3" else \
              [(kind, None, k) for kind in cfg[f"{STAGE}_reps"] for k in range(len(SPLITS))] if STAGE in ("e5", "e6") else [(kind, s, k) for kind in cfg["e1_reps"]
               for s in (R["shuffle_seeds"] if kind == "delta_shuffled" else [None])
               for k in range(len(SPLITS))]
    jobs_tree = [] if STAGE in ("e3", "e5", "e6") else [(kind, m, k) for kind in cfg["e2_reps"] for m in ["RF", "XGB"]
                                          for k in range(len(SPLITS))]
    print(f"EN 작업 {len(jobs_en)}개 (적합 {len(jobs_en) * 10}회), 트리 작업 {len(jobs_tree)}개", flush=True)
    logs, oof = [], []
    with mp.get_context("fork").Pool(cfg["n_jobs"]) as pool:
        for i, (lg, res) in enumerate(pool.imap_unordered(job_en, jobs_en)):
            logs.append(lg); oof.append(res)
            if (i + 1) % 20 == 0:
                print(f"  EN {i + 1}/{len(jobs_en)}  경과 {(time.time() - t_start) / 60:.1f}분", flush=True)
        for lg, res in pool.imap_unordered(job_tree, jobs_tree):
            logs.append(lg); oof.append(res)
    print(f"완료 {(time.time() - t_start) / 60:.1f}분", flush=True)

    # %% 저장
    rows = []
    for kind, seed, model, k, te, P in oof:
        rep_i, fold_i = divmod(k, cv["folds"])
        for j, i in enumerate(te):
            rows.append([D["pid"][i], rep_i, fold_i, kind, seed, model, int(Y[i]), *P[j]])
    cols = ["patient", "repeat", "fold", "rep", "shuffle_seed", "model", "y_true"] + [f"p_{c}" for c in gx.CLASSES]
    pd.DataFrame(rows, columns=cols).to_csv(OUT / f"oof_predictions{sfx}.csv", index=False)
    pd.DataFrame(logs).sort_values(["model", "rep", "shuffle_seed", "split"]).to_csv(OUT / f"fit_log{sfx}.csv", index=False)
    if STAGE in ("e3", "e5", "e6"):
        sys.exit(0)
    pd.DataFrame([(D["pid"][i], k // cv["folds"], k % cv["folds"]) for k, (_, te) in enumerate(SPLITS) for i in te],
                 columns=["patient", "repeat", "fold"]).to_csv(OUT / "splits.csv", index=False)
    sha = {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
           for p in sorted((gx.ROOT / cfg["data_dir"]).glob("*.csv"))}
    json.dump(dict(config=cfg, input_sha256=sha, python=platform.python_version(), sklearn=sklearn.__version__,
                   xgboost=xgboost.__version__, numpy=np.__version__, pandas=pd.__version__,
                   machine=platform.platform(), n_jobs=cfg["n_jobs"], threads_per_job=1,
                   n_pairs_used=D["n_pairs"], minutes=round((time.time() - t_start) / 60, 1)),
              open(OUT / "manifest.json", "w"), ensure_ascii=False, indent=1)
