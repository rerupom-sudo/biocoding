# %% 07b_assumptions_null.py — A1·A2 보강 (Codex 검토 반영)
# 보정 상관(순위를 아형·조직 공급 기관에 회귀한 잔차의 상관)에 대해
#  ① 발현 수준 10분위를 맞춘 무작위 유전자 짝 200회 → 중앙 ρ 귀무분포, 경험적 p
#  ② 환자 재표집 200회 → 관측 중앙 ρ 의 95% 구간
# 짝들이 유전자·조절자를 공유하므로 짝 수를 독립 표본으로 쓰는 검정(Mann–Whitney 등)은 보고하지 않는다.
import os, sys
import numpy as np, pandas as pd, yaml
from scipy import stats
sys.path.insert(0, os.path.dirname(__file__))
import gainx as gx
cfg = yaml.safe_load(open(sys.argv[1]))
OUT = gx.ROOT / "prelim/results" / cfg["run_id"]
D = gx.load(gx.ROOT / cfg["data_dir"]); y = D["y"]; logE = D["logE"]
rng = np.random.default_rng(2026)
tss = pd.Series([p.split(".")[1] for p in D["pid"]]); tss = tss.where(tss.map(tss.value_counts()) >= 5, "other")
C = np.column_stack([np.ones(len(y)), np.eye(4)[y][:, 1:], pd.get_dummies(tss, drop_first=True).values.astype(float)])

def adj(X):
    Z = stats.rankdata(X, axis=0); Z = (Z - Z.mean(0)) / Z.std(0).clip(1e-12)
    R = Z - C @ np.linalg.lstsq(C, Z, rcond=None)[0]
    return (R - R.mean(0)) / R.std(0).clip(1e-12)

RE = adj(logE)
bins = pd.qcut(logE.mean(0), 10, labels=False, duplicates="drop"); pools = {b: np.where(bins == b)[0] for b in np.unique(bins)}
rows = []
for name, A, X in [("miRNA", D["A_mi"], D["MI"]), ("CpG", D["A_cg"], D["CG"])]:
    RR = adj(X); g, r = A.nonzero()
    obs = np.median((RE[:, g] * RR[:, r]).mean(0))
    null = np.array([np.median((RE[:, np.array([rng.choice(pools[bins[j]]) for j in g])] * RR[:, r]).mean(0)) for _ in range(200)])
    boot = []
    for _ in range(200):
        i = rng.integers(0, len(y), len(y)); a, b = RE[i][:, g], RR[i][:, r]
        a = (a - a.mean(0)) / a.std(0).clip(1e-12); b = (b - b.mean(0)) / b.std(0).clip(1e-12)
        boot.append(np.median((a * b).mean(0)))
    rows.append(dict(regulator=name, n_pairs=len(g), adj_median_rho=obs, boot_lo=np.percentile(boot, 2.5), boot_hi=np.percentile(boot, 97.5),
                     null_mean=null.mean(), null_lo=np.percentile(null, 2.5), null_hi=np.percentile(null, 97.5),
                     empirical_p_less=(1 + (null <= obs).sum()) / (1 + len(null)), effect_vs_null=obs - null.mean()))
    print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(OUT / "assump_A1A2_v2.csv", index=False)
