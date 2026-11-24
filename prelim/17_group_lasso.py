# %% 17_group_lasso.py — R7(채널 분리) + 유전자 단위 (sparse) group lasso 본 분석
# 표현: channels(실제 조절 관계) · channels_shuffled(조절자–프로필 대응을 섞은 대조), 유전자 후보 = 훈련 겹 분산 상위 5,000
# 모형(one-vs-rest, 확률 정규화): GL = group lasso, SGL = sparse group lasso(τ = 0.5), EN = 다항 Elastic-net(비교용)
# 외부 5겹 × 3반복(compare/…/splits_outer.csv), 벌점은 내부 층화 3겹 macro-F1 로 선택
# 풀이기: 재시작 FISTA + 활성 집합·KKT 검사, 벌점 경로 이어 풀기 (2026-10-29 교체: 반복 상한 3,000회 고정 FISTA 는 지지 집합이 수렴하지 않았다)
# 출력: results/brca_prelim/glasso/oof.csv · selection.csv · coef.csv(외부 겹마다 0 아닌 계수: 아형·유전자·채널·값)
import os
for v in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"]:
    os.environ[v] = "1"
import sys, time, warnings, multiprocessing as mp
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
sys.path.insert(0, os.path.dirname(__file__))
import gainx as gx

TOP = 5000
TAU = 0.5
GRID = {"GL": [0.1, 0.05, 0.02, 0.01, 0.005], "SGL": [0.1, 0.05, 0.02, 0.01, 0.005], "EN": [0.01, 0.1, 1.0, 10.0]}
OUT = gx.ROOT / "prelim/results/brca_prelim/glasso"
D = gx.load(gx.ROOT / "data/brca"); PRE = gx.precompute(D, [1]); Y = D["y"]; GENES = np.array(D["genes"])
pidx = {p: i for i, p in enumerate(D["pid"])}
spl = pd.read_csv(gx.ROOT / "compare/20261028_nested_cv/splits_outer.csv")
SPLITS = [(r, f, np.setdiff1d(np.arange(len(Y)), np.sort(g.patient.map(pidx).values)), np.sort(g.patient.map(pidx).values))
          for (r, f), g in spl.groupby(["repeat", "fold"])]
CH = np.array(["expression", "miRNA", "CpG"])


def design(kind, a, b):
    """표현 적합(훈련 a) → 열을 유전자 순으로 정렬한 Xa, Xb 와 그룹 정보."""
    rp = gx.Rep(kind, D, PRE, top_genes=TOP).fit(a)
    nG = len(rp.G); kept = np.where(rp.keep)[0]
    gene_loc, ch = kept % nG, kept // nG
    order = np.lexsort((ch, gene_loc))
    gl = gene_loc[order]
    ptr = np.r_[0, np.flatnonzero(np.diff(gl)) + 1, len(order)].astype(np.int32)
    Xa, Xb = rp.transform(a)[:, order], rp.transform(b)[:, order]
    return Xa, Xb, ptr, GENES[rp.G[gl]], CH[ch[order]]


def _bias0(yy):
    p = (yy > 0).mean()
    return np.log(p / (1 - p))


def amax_sgl(grad, ptr, wg, wf):
    """모든 계수를 0으로 만드는 최소 α (그룹별 조건을 전역 이분법으로)."""
    def ok(a):
        st = np.sign(grad) * np.maximum(np.abs(grad) - a * wf, 0)
        return np.all(np.sqrt(np.add.reduceat(st ** 2, ptr[:-1])) <= a * wg + 1e-12)
    lo, hi = 0.0, np.max(np.abs(grad)) / max(wf.min(), 1e-12) + np.max(np.abs(grad)) / max(wg.min(), 1e-12) + 1.0
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if ok(mid) else (mid, hi)
    return hi


def _lip(X):
    n, p = X.shape
    v = np.random.default_rng(0).normal(size=p)
    for _ in range(30):
        v = X.T @ (X @ v); v /= max(np.linalg.norm(v), 1e-300)
    return (np.linalg.norm(X @ v) ** 2 + n) / (4 * n)

def _fista(X, yy, lam, tau, ptr, wg, w, b, max_iter=20000, tol=1e-8):
    """재시작 FISTA (이진 로지스틱 + SGL). 상대 목적함수 변화 < tol 이면 종료."""
    n = len(yy); L = _lip(X); gsz = np.repeat(wg, np.diff(ptr)); cnt = np.diff(ptr)
    def obj(w, b):
        g = np.sqrt(np.add.reduceat(w ** 2, ptr[:-1]))
        return np.mean(np.logaddexp(0, -yy * (X @ w + b))) + lam * (tau * np.abs(w).sum() + (1 - tau) * (wg * g).sum())
    zw, zb, tk, f_old = w.copy(), b, 1.0, obj(w, b)
    for it in range(max_iter):
        m = -yy / (1 + np.exp(yy * (X @ zw + zb)))
        u = zw - (X.T @ m / n) / L
        u = np.sign(u) * np.maximum(np.abs(u) - lam * tau / L, 0)
        nrm = np.repeat(np.sqrt(np.add.reduceat(u ** 2, ptr[:-1])), cnt)
        wn = u * np.maximum(0, 1 - lam * (1 - tau) * gsz / L / np.maximum(nrm, 1e-12)); bn = zb - m.mean() / L
        if np.dot(zw - wn, wn - w) + (zb - bn) * (bn - b) > 0:
            tk = 1.0
        tn = (1 + np.sqrt(1 + 4 * tk ** 2)) / 2
        zw = wn + (tk - 1) / tn * (wn - w); zb = bn + (tk - 1) / tn * (bn - b); w, b, tk = wn, bn, tn
        if it % 20 == 19:
            f = obj(w, b)
            if abs(f_old - f) < tol * max(f, 1e-12):
                break
            f_old = f
    return w, b

def sgl_ws(X, yy, lam, tau, ptr, wg, w0, b0, kkt_tol=1e-4, max_outer=50):
    """활성 집합 + KKT 검사. 0인 그룹 g 의 KKT: ‖S(∇_g, λτ)‖₂ ≤ λ(1−τ)w_g."""
    n, p = X.shape; G = len(ptr) - 1; gid = np.repeat(np.arange(G), np.diff(ptr))
    w, b = w0.copy(), b0
    def viol(w, b):
        m = -yy / (1 + np.exp(yy * (X @ w + b))); g = X.T @ m / n
        st = np.sign(g) * np.maximum(np.abs(g) - lam * tau, 0)
        return np.sqrt(np.add.reduceat(st ** 2, ptr[:-1])) - lam * (1 - tau) * wg
    act = np.add.reduceat(np.abs(w), ptr[:-1]) > 0
    v = viol(w, b); act |= v > kkt_tol * lam
    for _ in range(max_outer):
        gs = np.flatnonzero(act); cols = np.flatnonzero(act[gid])
        sub_ptr = np.r_[0, np.cumsum(np.diff(ptr)[gs])].astype(np.int64)
        ws, b = _fista(X[:, cols], yy, lam, tau, sub_ptr, wg[gs], w[cols], b)
        w = np.zeros(p); w[cols] = ws
        v = viol(w, b); new = (~act) & (v > kkt_tol * lam)
        if not new.any():
            break
        act |= new
    return w, b

def fit_ovr_path(kind_model, ratios, X, y, ptr):
    """GL(τ = 0)·SGL(τ = TAU), 아형마다 α = ratio × α_max 를 큰 값부터 이어 풀기. {ratio: (W, B)}"""
    tau = 0.0 if kind_model == "GL" else TAU
    wg = np.sqrt(np.diff(ptr)).astype(float); p = X.shape[1]
    out = {r: (np.zeros((4, p)), np.zeros(4)) for r in ratios}
    for c in range(4):
        yy = np.where(y == c, 1.0, -1.0)
        m0 = -yy / (1 + np.exp(yy * _bias0(yy)))
        amax = amax_sgl(X.T @ m0 / len(yy), ptr, (1 - tau) * wg, np.full(p, max(tau, 1e-12)))
        w, b = np.zeros(p), _bias0(yy)
        for r in sorted(ratios, reverse=True):
            w, b = sgl_ws(X, yy, r * amax, tau, ptr, wg, w, b)
            out[r][0][c], out[r][1][c] = w, b
    return out


def fit_ovr(kind_model, ratio, X, y, ptr):
    """선택된 ratio 하나: 격자의 큰 값부터 ratio 까지 경로를 따라 이어 풀기 (내부 겹과 같은 경로)."""
    return fit_ovr_path(kind_model, sorted({r for r in GRID[kind_model] if r >= ratio} | {ratio}), X, y, ptr)[ratio]


def predict(W, B, X):
    P = 1 / (1 + np.exp(-(X @ W.T + B)))
    return P / P.sum(1, keepdims=True)


def fit_en(C, X, y):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return LogisticRegression(penalty="elasticnet", solver="saga", l1_ratio=0.5, C=C, tol=1e-3, max_iter=3000,
                                  class_weight="balanced", random_state=0).fit(X, y)


def job(args):
    model, kind, k = args
    r, f, tr, te = SPLITS[k]; t0 = time.time()
    sc = {g: [] for g in GRID[model]}
    for itr, iva in StratifiedKFold(3, shuffle=True, random_state=1000 + k).split(tr, Y[tr]):
        a, b = tr[itr], tr[iva]
        Xa, Xb, ptr, _, _ = design(kind, a, b)
        path = fit_ovr_path(model, GRID[model], Xa, Y[a], ptr) if model != "EN" else None
        for g in GRID[model]:
            if model == "EN":
                pr = fit_en(g, Xa, Y[a]).predict_proba(Xb)
            else:
                pr = predict(*path[g], Xb)
            sc[g].append(gx.macro_f1(Y[b], pr.argmax(1))[0])
    best = max(GRID[model], key=lambda g: (round(np.mean(sc[g]), 10), g if model != "EN" else -g))   # 동점: 강한 벌점
    Xa, Xb, ptr, gname, chname = design(kind, tr, te)
    coef_rows = []
    if model == "EN":
        m = fit_en(best, Xa, Y[tr]); P = m.predict_proba(Xb); W = m.coef_
    else:
        W, B = fit_ovr(model, best, Xa, Y[tr], ptr); P = predict(W, B, Xb)
    for c in range(4):
        nz = np.flatnonzero(W[c])
        coef_rows += [dict(model=model, rep=kind, split=k, cls=gx.CLASSES[c], gene=gname[j], channel=chname[j], coef=W[c, j])
                      for j in nz]
    sel = dict(model=model, rep=kind, split=k, repeat=r, fold=f, best=best, n_features=Xa.shape[1],
               n_nonzero=int((W != 0).sum()), seconds=round(time.time() - t0, 1),
               **{f"inner_{g}": round(np.mean(v), 4) for g, v in sc.items()})
    oof = [dict(patient=D["pid"][i], repeat=r, fold=f, model=model, rep=kind, y_true=int(Y[i]),
                **{f"p_{c}": P[j, n] for n, c in enumerate(gx.CLASSES)}) for j, i in enumerate(te)]
    return sel, oof, coef_rows


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    n_jobs = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    if len(sys.argv) > 2 and sys.argv[2] == "test":
        t = time.time(); s, o, c = job(("SGL", "channels", 0)); print(s, len(c), f"{time.time() - t:.0f}s"); sys.exit()
    jobs = [(m, kind, k) for m in ["SGL", "GL", "EN"] for kind in ["channels", "channels_shuffled"] for k in range(15)]
    sels, oofs, coefs, t0 = [], [], [], time.time()
    print(f"작업 {len(jobs)}개", flush=True)
    with mp.get_context("fork").Pool(n_jobs) as pool:
        for i, (s, o, c) in enumerate(pool.imap_unordered(job, jobs)):
            sels.append(s); oofs += o; coefs += c
            if (i + 1) % 10 == 0:
                print(f"  {i + 1}/{len(jobs)} 경과 {(time.time() - t0) / 60:.1f}분", flush=True)
    pd.DataFrame(sels).sort_values(["model", "rep", "split"]).to_csv(OUT / "selection.csv", index=False)
    pd.DataFrame(oofs).to_csv(OUT / "oof.csv", index=False)
    pd.DataFrame(coefs).to_csv(OUT / "coef.csv", index=False)
    print(f"완료 {(time.time() - t0) / 60:.1f}분", flush=True)
