# test_gainx.py — 가짜 자료 회귀 테스트 (설계서 §9.3). 실행: .venv/bin/python prelim/test_gainx.py
import numpy as np
from sklearn.metrics import f1_score
import gainx as gx

rng = np.random.default_rng(0)
n, g, nm, nc = 40, 6, 4, 5
E, MI, CG = rng.gamma(2, 50, (n, g)), rng.gamma(2, 5, (n, nm)), rng.uniform(0, 1, (n, nc))
mi_pairs = [(0, 0), (0, 1), (2, 1), (3, 3)]          # (유전자, miRNA); 유전자 1·4·5 는 miRNA 없음
cg_pairs = [(0, 0), (1, 1), (1, 2), (4, 4)]          # 유전자 2·3·5 는 CpG 없음
A_mi = gx.adjacency([a for a, _ in mi_pairs], [b for _, b in mi_pairs], range(g), range(nm))
A_cg = gx.adjacency([a for a, _ in cg_pairs], [b for _, b in cg_pairs], range(g), range(nc))

def loop_delta(MI, CG):                               # 논문 식을 유전자마다 따로 계산한 기준값
    out = np.ones((n, g))
    for j in range(g):
        m = [b for a, b in mi_pairs if a == j]; c = [b for a, b in cg_pairs if a == j]
        d1 = gx.f_paper(MI[:, m]).mean(1) if m else np.ones(n)
        d2 = gx.f_paper(CG[:, c]).mean(1) if c else np.ones(n)
        out[:, j] = (d1 + d2) / 2
    return out

# 1. 벡터화 = 반복문, 유전자 간 값이 섞이지 않음
D = gx.delta_matrix(MI, CG, A_mi, A_cg)
assert np.allclose(D, loop_delta(MI, CG)), "δ 벡터화 불일치"
assert np.allclose(D[:, 5], 1.0), "조절자 없는 유전자 δ ≠ 1"

# 2. 유전자 순서를 바꿔도 같은 결과
perm = rng.permutation(g); inv = np.argsort(perm)
A_mi_p = gx.adjacency([inv[a] for a, _ in mi_pairs], [b for _, b in mi_pairs], range(g), range(nm))
A_cg_p = gx.adjacency([inv[a] for a, _ in cg_pairs], [b for _, b in cg_pairs], range(g), range(nc))
assert np.allclose(gx.delta_matrix(MI, CG, A_mi_p, A_cg_p)[:, inv], D), "유전자 순서 의존"

# 3. 셔플: 차수·빈 집합 보존, 대응은 바뀜
Ds = gx.delta_matrix(MI, CG, A_mi, A_cg, rng.permutation(nm), rng.permutation(nc))
assert np.allclose(Ds[:, 5], 1.0) and not np.allclose(Ds, D), "셔플 대조 이상"

# 4. 표현 적합은 훈련 행만 사용: 테스트 행 값을 바꿔도 적합 결과·훈련 변환 불변
data = dict(E=E.copy(), logE=np.log1p(E), MI=MI.copy(), CG=CG.copy())
pre = dict(delta=D, shuffled={1: Ds}, U=gx.row_mean(A_mi, np.log1p(MI), 0.0), V=np.zeros((n, g)),
           d1=gx.row_mean(A_mi, gx.f_paper(MI), 1.0), d2=gx.row_mean(A_cg, gx.f_paper(CG), 1.0))
# 4-0. w = 0.5 인 가중치 δ 는 원래 δ 와 같다
assert np.allclose(0.5 * pre["d1"] + 0.5 * pre["d2"], D)
tr, te = np.arange(30), np.arange(30, 40)
for kind in ["mrna", "mirna", "cpg", "concat", "delta", "delta_fixed", "delta_shuffled", "channels", "residual", "delta_w", "mrna_cpg", "mrna_mirna"]:
    a = gx.Rep(kind, data, pre, top_genes=4, top_cpg=3, shuffle_seed=1).fit(tr).transform(tr)
    data2 = dict(data); data2["E"] = data["E"].copy(); data2["E"][te] *= 100
    data2["logE"] = np.log1p(data2["E"]); data2["CG"] = data["CG"].copy(); data2["CG"][te] = 0.5
    b = gx.Rep(kind, data2, pre, top_genes=4, top_cpg=3, shuffle_seed=1).fit(tr).transform(tr)
    assert np.allclose(a, b), f"{kind}: 테스트 행이 적합에 영향"

# 5. macro-F1 = sklearn
y, p = rng.integers(0, 4, 200), rng.integers(0, 4, 200)
assert np.isclose(gx.macro_f1(y, p)[0], f1_score(y, p, average="macro"))

# 6. miRNA 이름 정규화
assert gx.mirna_key("hsa-miR-1") == gx.mirna_key("hsa-mir-1") and gx.mirna_key("hsa-let-7i5p") == "hsa-let-7i"

# 7. Holm
assert np.allclose(gx.holm([0.01, 0.04, 0.03, 0.2]), [0.04, 0.09, 0.09, 0.2])
print("모든 테스트 통과")
