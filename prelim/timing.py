# 시간 실측: 가장 큰 표현(channels)에서 가장 약한 정규화(C=1) EN 1회
import os; os.environ["OMP_NUM_THREADS"]="1"; os.environ["OPENBLAS_NUM_THREADS"]="1"; os.environ["VECLIB_MAXIMUM_THREADS"]="1"
import time, warnings, numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.exceptions import ConvergenceWarning
import gainx as gx
t0=time.time(); d=gx.load(); pre=gx.precompute(d); print(f"load+precompute {time.time()-t0:.1f}s, pairs {d['n_pairs']}")
tr, te = next(StratifiedKFold(5, shuffle=True, random_state=1).split(d["y"], d["y"]))
for kind in ["mrna", "concat", "channels"]:
    for C in [0.01, 1.0]:
        r = gx.Rep(kind, d, pre).fit(tr); X = r.transform(tr)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always", ConvergenceWarning)
            t0=time.time()
            m = LogisticRegression(l1_ratio=0.5, C=C, solver="saga", tol=1e-3, max_iter=500, class_weight="balanced", penalty="elasticnet").fit(X, d["y"][tr])
            dt=time.time()-t0
        conv = not any(issubclass(x.category, ConvergenceWarning) for x in w)
        print(f"{kind:9s} dim={X.shape[1]:5d} C={C:<5} {dt:6.1f}s  n_iter={int(np.max(m.n_iter_))}  converged={conv}")
