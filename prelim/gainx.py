"""gainx.py — GAIN-BRCA 확장 예비 분석 공통 함수 (연구 설계서 v1.0 기준)

자료 읽기 → 조절자 행렬 → δ·셔플 δ·3채널 사전 계산 → 표현 적합(훈련 행만) →
Elastic-net 내부 CV → 외부 반복 CV → 지표·bootstrap 대비.
행 = 환자, 열 = 특징. 모든 학습 의존 단계(유전자 선택·표준화·고정 δ 평균·상수 열 제거)는
fit(train_idx) 안에서만 일어난다.
"""
import re, pathlib
import numpy as np, pandas as pd
from scipy import sparse

ROOT = pathlib.Path(__file__).resolve().parents[1]
CLASSES = ["LumA", "LumB", "HER2E", "Basal"]   # 코드 0~3, 표본 수(393/124/38/114)로 논문 표 2와 대응 확인


# ---------------------------------------------------------------- 자료
def mirna_key(name):
    """miRNA 이름 정규화: 소문자, 끝의 5p/3p 제거 (hsa-miR-1 ↔ hsa-mir-1, hsa-let-7i5p ↔ hsa-let-7i)."""
    return re.sub(r"-?[35]p$", "", name.lower())


def f_paper(x):
    """논문·공개 코드 변환 f(x) = exp(-1.5·log2(1+x))."""
    return np.exp(-1.5 * np.log2(1.0 + x))


def load(data_dir=ROOT / "data/brca"):
    d = pathlib.Path(data_dir)
    mrna = pd.read_csv(d / "mRNA_NormCount.csv", index_col=0)
    mirna = pd.read_csv(d / "miRNA_NormCount.csv", index_col=0)
    meth = pd.read_csv(d / "methyl_NormBeta.csv", index_col=0)
    lab = pd.read_csv(d / "dependent_variables.csv", index_col=0)["Label"]
    pid = list(mrna.columns)
    for name, blk in [("miRNA", mirna), ("methyl", meth)]:
        if list(blk.columns) != pid:
            raise ValueError(f"{name} 환자 순서가 mRNA와 다름")
    if list(lab.index) != pid:
        raise ValueError("라벨 환자 순서가 mRNA와 다름")

    mi_map = pd.read_csv(d / "miRNA_mRNA_interaction.csv")
    cg_map = pd.read_csv(d / "CpG_mRNA_interaction.csv")
    key2mi = {mirna_key(n): n for n in mirna.index}
    mi_map["mirna_expr"] = mi_map["Mirna"].map(lambda s: key2mi.get(mirna_key(s)))
    mi_map = mi_map.dropna(subset=["mirna_expr"])
    mi_map = mi_map[mi_map.Gene.isin(mrna.index)].drop_duplicates(["Gene", "mirna_expr"])
    cg_map = cg_map[cg_map.Gene.isin(mrna.index) & cg_map.CpG.isin(meth.index)].drop_duplicates()

    genes, mis, cgs = list(mrna.index), list(mirna.index), list(meth.index)
    return dict(
        pid=pid, genes=genes, mirnas=mis, cpgs=cgs,
        E=mrna.T.values.astype(np.float64), logE=np.log1p(mrna.T.values.astype(np.float64)),
        MI=mirna.T.values.astype(np.float64),
        CG=meth.T.values.astype(np.float64), y=lab.values.astype(int),
        A_mi=adjacency(mi_map.Gene, mi_map.mirna_expr, genes, mis),
        A_cg=adjacency(cg_map.Gene, cg_map.CpG, genes, cgs),
        n_pairs=dict(mirna=len(mi_map), cpg=len(cg_map)),
    )


def adjacency(gene_col, reg_col, genes, regs):
    """유전자 × 조절자 0/1 희소 행렬."""
    gi = {g: i for i, g in enumerate(genes)}
    ri = {r: i for i, r in enumerate(regs)}
    rows = np.array([gi[g] for g in gene_col])
    cols = np.array([ri[r] for r in reg_col])
    return sparse.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(genes), len(regs)))


def row_mean(A, F, empty):
    """유전자별 연결 조절자의 f 평균. F: 환자 × 조절자. 연결 없는 유전자는 empty."""
    deg = np.asarray(A.sum(axis=1)).ravel()
    S = (A @ F.T).T                               # 환자 × 유전자 합
    out = np.full(S.shape, float(empty))
    has = deg > 0
    out[:, has] = S[:, has] / deg[has]
    return out


def delta_matrix(MI, CG, A_mi, A_cg, perm_mi=None, perm_cg=None):
    """δ = (δ1 + δ2)/2, 조절자 없음 → 1. perm_*: 조절자 슬롯 → 프로필 순열(셔플 대조)."""
    F_mi, F_cg = f_paper(MI), f_paper(CG)
    if perm_mi is not None:
        F_mi = F_mi[:, perm_mi]
    if perm_cg is not None:
        F_cg = F_cg[:, perm_cg]
    return (row_mean(A_mi, F_mi, 1.0) + row_mean(A_cg, F_cg, 1.0)) / 2


def channel_matrices(MI, CG, A_mi, A_cg):
    """3채널용 u(연결 miRNA log1p 평균), v(연결 CpG β 중앙값). 연결 없음 → 0."""
    U = row_mean(A_mi, np.log1p(MI), 0.0)
    V = np.zeros((CG.shape[0], A_cg.shape[0]))
    A = A_cg.tocsr()
    for g in np.where(np.diff(A.indptr) > 0)[0]:
        V[:, g] = np.median(CG[:, A.indices[A.indptr[g]:A.indptr[g + 1]]], axis=1)
    return U, V


def precompute(data, shuffle_seeds=(1, 2, 3, 4, 5)):
    """라벨과 무관한 환자별 변환(δ, 셔플 δ, u, v)을 한 번 계산. 학습 의존 단계 없음."""
    MI, CG, A_mi, A_cg = data["MI"], data["CG"], data["A_mi"], data["A_cg"]
    pre = dict(delta=delta_matrix(MI, CG, A_mi, A_cg), shuffled={},
               d1=row_mean(A_mi, f_paper(MI), 1.0), d2=row_mean(A_cg, f_paper(CG), 1.0))
    for s in shuffle_seeds:
        rng = np.random.default_rng(s)
        pre["shuffled"][s] = delta_matrix(MI, CG, A_mi, A_cg,
                                          rng.permutation(MI.shape[1]), rng.permutation(CG.shape[1]))
    pre["U"], pre["V"] = channel_matrices(MI, CG, A_mi, A_cg)
    rng = np.random.default_rng(shuffle_seeds[0] if len(shuffle_seeds) else 1)   # 채널 표현의 무작위 지식 대조
    pre["U_s"], pre["V_s"] = channel_matrices(MI[:, rng.permutation(MI.shape[1])], CG[:, rng.permutation(CG.shape[1])], A_mi, A_cg)
    return pre


# ---------------------------------------------------------------- 표현
def top_var(X, idx, k):
    v = X[idx].var(axis=0)
    return np.sort(np.argsort(v)[::-1][:k])


class Rep:
    """표현 R1~R7. fit(train_idx)에서 유전자·CpG 선택, 고정 δ 평균, 상수 열, 표준화 기준을 정한다."""

    def __init__(self, kind, data, pre, top_genes=2000, top_cpg=2000, shuffle_seed=None, w=0.5):
        self.kind, self.d, self.p = kind, data, pre
        self.kg, self.kc, self.seed, self.w = top_genes, top_cpg, shuffle_seed, w

    def _raw(self, idx):
        d, p, G = self.d, self.p, self.G
        logE = d["logE"][np.ix_(idx, G)]
        k = self.kind
        if k == "mrna":
            return logE
        if k == "mirna":
            return np.log1p(d["MI"][idx])
        if k == "cpg":
            return d["CG"][np.ix_(idx, self.C)]
        if k == "concat":
            return np.hstack([logE, np.log1p(d["MI"][idx]), d["CG"][np.ix_(idx, self.C)]])
        if k == "delta":
            return np.log1p(p["delta"][np.ix_(idx, G)] * d["E"][np.ix_(idx, G)])
        if k == "delta_fixed":
            return np.log1p(self.dbar * d["E"][np.ix_(idx, G)])
        if k == "delta_shuffled":
            return np.log1p(p["shuffled"][self.seed][np.ix_(idx, G)] * d["E"][np.ix_(idx, G)])
        if k == "channels":
            return np.hstack([logE, p["U"][np.ix_(idx, G)], p["V"][np.ix_(idx, G)]])
        if k == "delta_w":                       # δ = w·δ1 + (1−w)·δ2, w 는 내부 CV 로 선택 (A4 직접 검증)
            dw = self.w * p["d1"][np.ix_(idx, G)] + (1 - self.w) * p["d2"][np.ix_(idx, G)]
            return np.log1p(dw * d["E"][np.ix_(idx, G)])
        if k == "mrna_cpg":
            return np.hstack([logE, d["CG"][np.ix_(idx, self.C)]])
        if k == "mrna_mirna":
            return np.hstack([logE, np.log1p(d["MI"][idx])])
        if k == "channels_shuffled":             # 조절자–프로필 대응을 섞은 u, v
            return np.hstack([logE, p["U_s"][np.ix_(idx, G)], p["V_s"][np.ix_(idx, G)]])
        if k == "residual":                      # 발현 − 조절 요약(u, v)으로 예측한 부분 (계수는 훈련 행에서)
            U, V = p["U"][np.ix_(idx, G)], p["V"][np.ix_(idx, G)]
            return logE - (self.b[0] + self.b[1] * U + self.b[2] * V)
        raise ValueError(k)

    def _fit_residual(self, idx):
        """유전자마다 logE ~ 1 + u + v 최소제곱 (작은 ridge). 조절자가 없으면 기울기 0."""
        G = self.G
        Y, U, V = self.d["logE"][np.ix_(idx, G)], self.p["U"][np.ix_(idx, G)], self.p["V"][np.ix_(idx, G)]
        b = np.zeros((3, len(G)))
        for j in range(len(G)):
            X = np.column_stack([np.ones(len(idx)), U[:, j], V[:, j]])
            keep = [0] + [c for c in (1, 2) if X[:, c].std() > 1e-12]
            Xk = X[:, keep]
            b[keep, j] = np.linalg.solve(Xk.T @ Xk + 1e-6 * np.eye(len(keep)), Xk.T @ Y[:, j])
        self.b = b

    def fit(self, idx):
        self.G = top_var(self.d["logE"], idx, self.kg)
        self.C = top_var(self.d["CG"], idx, self.kc)
        if self.kind == "delta_fixed":
            self.dbar = self.p["delta"][np.ix_(idx, self.G)].mean(axis=0)
        if self.kind == "residual":
            self._fit_residual(idx)
        X = self._raw(idx)
        sd = X.std(axis=0)
        self.keep = sd > 1e-12
        self.mu, self.sd = X[:, self.keep].mean(axis=0), sd[self.keep]
        return self

    def transform(self, idx):
        return (self._raw(idx)[:, self.keep] - self.mu) / self.sd


# ---------------------------------------------------------------- 지표
def macro_f1(y, pred, k=4):
    cm = np.bincount(y * k + pred, minlength=k * k).reshape(k, k)
    tp = np.diag(cm).astype(float)
    denom = cm.sum(0) + cm.sum(1)
    f1 = np.divide(2 * tp, denom, out=np.zeros(k), where=denom > 0)
    return f1.mean(), f1


def all_metrics(y, P):
    from sklearn.metrics import roc_auc_score, balanced_accuracy_score
    pred = P.argmax(1)
    mf1, f1 = macro_f1(y, pred)
    Y = np.eye(4)[y]
    out = dict(f1_macro=mf1, balanced_acc=balanced_accuracy_score(y, pred),
               auroc_macro=roc_auc_score(y, P, multi_class="ovr", average="macro"),
               brier=np.mean(((P - Y) ** 2).sum(1)), accuracy=np.mean(pred == y))
    out.update({f"f1_{c}": v for c, v in zip(CLASSES, f1)})
    return out


def nb_corrected_t(diff, test_train_ratio):
    """Nadeau–Bengio 보정 반복 CV t검정 (양측)."""
    from scipy import stats
    J = len(diff)
    var = np.var(diff, ddof=1) * (1 / J + test_train_ratio)
    t = np.mean(diff) / np.sqrt(var) if var > 0 else 0.0
    return t, 2 * stats.t.sf(abs(t), J - 1)


def bootstrap_contrast(y, preds_a, preds_b, n=2000, seed=2026):
    """환자 단위 층화 짝지은 bootstrap.
    preds_a / preds_b: {repeat: [예측 클래스 배열, ...]} (리스트 안 여러 개면 점수 평균 — 셔플 5시드용).
    같은 환자 표본을 모든 반복·모든 모형에 함께 적용한다."""
    rng = np.random.default_rng(seed)
    strata = [np.where(y == c)[0] for c in range(4)]
    reps = sorted(preds_a)

    def score(preds, idx):
        return np.mean([np.mean([macro_f1(y[idx], p[idx])[0] for p in preds[r]]) for r in reps])

    full = np.arange(len(y))
    obs = score(preds_a, full) - score(preds_b, full)
    d = np.empty(n)
    for b in range(n):
        idx = np.concatenate([rng.choice(s, len(s), replace=True) for s in strata])
        d[b] = score(preds_a, idx) - score(preds_b, idx)
    lo, hi = np.percentile(d, [2.5, 97.5])
    p = min(1.0, 2 * min((d <= 0).mean(), (d >= 0).mean()))
    return obs, lo, hi, max(p, 1 / (n + 1))


def holm(p):
    p = np.asarray(p, float)
    order = np.argsort(p)
    adj = np.empty_like(p)
    running = 0.0
    for i, j in enumerate(order):
        running = max(running, (len(p) - i) * p[j])
        adj[j] = min(1.0, running)
    return adj


# ---------------------------------------------------------------- 종합 지표 (12_metrics_panel 과 같은 정의)
def ap_score(y01, s):
    """average precision — scikit-learn 구현 사용 (동점 점수를 하나의 임계값으로 묶음; Codex 검토 반영)."""
    from sklearn.metrics import average_precision_score
    return average_precision_score(y01, s)


def ece_score(y, Pr, bins=10):
    conf, pred = Pr.max(1), Pr.argmax(1)
    e, edges = 0.0, np.linspace(0, 1, bins + 1)
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (conf > lo) & (conf <= hi)
        if m.any():
            e += m.mean() * abs((pred[m] == y[m]).mean() - conf[m].mean())
    return e


def full_metrics(y, Pr):
    from sklearn.metrics import roc_auc_score, cohen_kappa_score, matthews_corrcoef, balanced_accuracy_score
    from sklearn.metrics import log_loss
    Pr = Pr / Pr.sum(1, keepdims=True)
    pred = Pr.argmax(1); Y = np.eye(4)[y]
    f1m, f1 = macro_f1(y, pred)
    aps = [ap_score(Y[:, k], Pr[:, k]) for k in range(4)]
    out = dict(f1_macro=f1m, balanced_acc=balanced_accuracy_score(y, pred), accuracy=(pred == y).mean(),
               mcc=matthews_corrcoef(y, pred), kappa=cohen_kappa_score(y, pred),
               auroc_macro=roc_auc_score(y, Pr, multi_class="ovr", average="macro"),
               auprc_macro=np.mean(aps), auprc_HER2E=aps[2],
               log_loss=log_loss(y, Pr, labels=range(4)), brier=np.mean(((Pr - Y) ** 2).sum(1)),
               ece=ece_score(y, Pr))
    out.update({f"f1_{c}": v for c, v in zip(CLASSES, f1)})
    return out
