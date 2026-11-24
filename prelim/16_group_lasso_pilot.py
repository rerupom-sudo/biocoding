# %% 16_group_lasso_pilot.py — R7(채널 분리) + 유전자 단위 group lasso 시제품 (반복 1의 5겹, one-vs-rest)
# 그룹 = 한 유전자의 [log E, 연결 miRNA 평균, 연결 CpG 중앙값] 중 훈련 겹에서 상수가 아닌 열 (1~3개), 가중치 √(그룹 크기)
import os
for v in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMBA_NUM_THREADS"]:
    os.environ[v] = "1"
import sys, time, itertools
import numpy as np, pandas as pd
from skglm import GeneralizedLinearEstimator
from skglm.datafits import LogisticGroup
from skglm.penalties import WeightedGroupL2
from skglm.solvers import GroupProxNewton
sys.path.insert(0, os.path.dirname(__file__))
import gainx as gx

PAM50 = set("""ACTR3B ANLN BAG1 BCL2 BIRC5 BLVRA CCNB1 CCNE1 CDC20 CDC6 CDH3 CENPF CEP55 CXXC5 EGFR ERBB2 ESR1 EXO1
FGFR4 FOXA1 FOXC1 GPR160 GRB7 KIF2C KRT14 KRT17 KRT5 MAPT MDM2 MELK MIA MKI67 MLPH MMP11 MYBL2 MYC NAT1 NDC80
NUF2 ORC6 PGR PHGDH PTTG1 RRM2 SFRP1 SLC39A6 TMEM45B TYMS UBE2C UBE2T""".split())
D = gx.load(gx.ROOT / "data/brca"); PRE = gx.precompute(D, [1]); Y = D["y"]; genes = np.array(D["genes"])
spl = pd.read_csv(gx.ROOT / "compare/20261028_nested_cv/splits_outer.csv")
pidx = {p: i for i, p in enumerate(D["pid"])}
RATIO = float(sys.argv[1]) if len(sys.argv) > 1 else 0.1


def groups_of(rp):
    """유지된 열 → (유전자, 채널). hstack 순서: [logE(G), U(G), V(G)]."""
    nG = len(rp.G); kept = np.where(rp.keep)[0]
    gene_of, ch_of = kept % nG, kept // nG
    order = np.lexsort((ch_of, gene_of))
    gene_sorted = gene_of[order]
    ptr = np.r_[0, np.flatnonzero(np.diff(gene_sorted)) + 1, len(order)].astype(np.int32)
    return order.astype(np.int32), ptr, gene_of, ch_of


rows, sel = [], {}
t0 = time.time()
for f, g in spl[spl.repeat == 0].groupby("fold"):
    te = np.sort(g.patient.map(pidx).values); tr = np.setdiff1d(np.arange(len(Y)), te)
    rp = gx.Rep("channels", D, PRE).fit(tr); Xtr, Xte = rp.transform(tr), rp.transform(te)
    order, ptr, gene_of, ch_of = groups_of(rp)
    Xtr_o, Xte_o = Xtr[:, order], Xte[:, order]
    sizes = np.diff(ptr); w = np.sqrt(sizes).astype(float)
    S = np.zeros((len(te), 4))
    for c in range(4):
        yy = np.where(Y[tr] == c, 1.0, -1.0)
        grad = Xtr_o.T @ yy / (2 * len(yy))
        amax = max(np.linalg.norm(grad[ptr[k]:ptr[k + 1]]) / w[k] for k in range(len(w)))
        m = GeneralizedLinearEstimator(LogisticGroup(ptr, np.arange(Xtr_o.shape[1], dtype=np.int32)),
                                       WeightedGroupL2(RATIO * amax, w, ptr, np.arange(Xtr_o.shape[1], dtype=np.int32)),
                                       GroupProxNewton(fit_intercept=True, max_iter=50)).fit(Xtr_o, yy)
        coef = np.ravel(m.coef_); b = float(np.ravel(getattr(m, "intercept_", 0.0))[0])
        S[:, c] = Xte_o @ coef + b
        nz = [k for k in range(len(w)) if np.any(coef[ptr[k]:ptr[k + 1]] != 0)]
        gsel = genes[rp.G[gene_of[order][ptr[nz]]]] if nz else np.array([])
        sel[(f, c)] = set(gsel)
        # 선택된 그룹 안에서 채널별 계수가 0이 아닌 비율 (miRNA·CpG 채널이 있는 그룹만)
        ch_sorted = ch_of[order]
        has_reg = [k for k in nz if sizes[k] > 1]
        reg_nz = sum(np.any(coef[ptr[k]:ptr[k + 1]][ch_sorted[ptr[k]:ptr[k + 1]] > 0] != 0) for k in has_reg)
        rows.append(dict(fold=f, cls=gx.CLASSES[c], n_genes=len(nz), n_with_regulator_channels=len(has_reg),
                         pam50_in_selected=len(set(gsel) & PAM50), n_features=Xtr_o.shape[1]))
    P = 1 / (1 + np.exp(-S)); P /= P.sum(1, keepdims=True)
    rows[-1]["fold_macroF1"] = gx.macro_f1(Y[te], P.argmax(1))[0]
    print(f"fold {f} 완료 {time.time() - t0:.0f}s, macro-F1 {rows[-1]['fold_macroF1']:.3f}", flush=True)
r = pd.DataFrame(rows)
print(r.groupby("cls")[["n_genes", "n_with_regulator_channels", "pam50_in_selected"]].mean().round(1))
for c in gx.CLASSES:
    ci = gx.CLASSES.index(c)
    sets = [sel[(f, ci)] for f in range(5)]
    jac = np.mean([len(a & b) / max(len(a | b), 1) for a, b in itertools.combinations(sets, 2)])
    always = set.intersection(*sets)
    print(f"{c}: 겹 간 Jaccard {jac:.2f}, 5겹 모두 선택 {len(always)}개, 그중 PAM50 {len(always & PAM50)}개: {sorted(always & PAM50)[:12]}")
print("fold macro-F1 평균", round(r.fold_macroF1.dropna().mean(), 3))
