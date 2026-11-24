# %% 07_assumptions.py — GAIN-BRCA 핵심 가정 검증 (A1~A4)
# A1 miRNA 는 표적 mRNA 를 억제한다      → 짝 Spearman ρ 가 무작위 짝보다 음(−)으로 치우치는가, Score 가 강할수록 더 음인가
# A2 프로모터 CpG 메틸화는 발현을 억제한다 → 같은 검정
# A3 억제 크기는 f(x) = (1+x)^(−1.5/ln2) 를 따른다 → 짝별 탄력성 d ln(1+E) / d ln(1+x) 의 분포 vs −2.16
# A4 miRNA·CpG 를 같은 무게(1:1)로 합친다 → 유전자별 조절 요약(u, v)이 설명하는 발현 분산 비교
# 사용: .venv/bin/python prelim/07_assumptions.py prelim/config_brca.yaml
import os, sys
import numpy as np, pandas as pd, yaml
from scipy import stats
sys.path.insert(0, os.path.dirname(__file__))
import gainx as gx

cfg = yaml.safe_load(open(sys.argv[1]))
OUT = gx.ROOT / "prelim/results" / cfg["run_id"]
D = gx.load(gx.ROOT / cfg["data_dir"])
logE, y = D["logE"], D["y"]
rng = np.random.default_rng(2026)
ALPHA_ELASTICITY = -1.5 / np.log(2)          # 논문 식이 가정하는 ln(1+E) 대 ln(1+x) 기울기 = −2.164


def zrank(X):
    """열별 순위를 표준화 (Spearman = 표준화 순위의 평균 곱)."""
    R = stats.rankdata(X, axis=0)
    return (R - R.mean(0)) / R.std(0)


def pair_rho(A, ZR, ZE):
    g, r = A.nonzero()
    return g, r, (ZE[:, g] * ZR[:, r]).mean(0)


def rho_p(rho, n):
    t = rho * np.sqrt((n - 2) / (1 - rho ** 2 + 1e-12))
    return 2 * stats.t.sf(np.abs(t), n - 2)


def slope(X, Y):
    """열별 단순회귀 기울기 Y ~ X."""
    Xc, Yc = X - X.mean(0), Y - Y.mean(0)
    return (Xc * Yc).sum(0) / (Xc ** 2).sum(0)


expressed = np.where((D["E"] > 0).mean(0) >= 0.8)[0]      # 무작위 짝 대조용 유전자 풀
tss = pd.Series([p.split(".")[1] for p in D["pid"]])        # TCGA 바코드 두 번째 필드 = 조직 공급 기관(배치 대리 변수)
tss = tss.where(tss.map(tss.value_counts()) >= 5, "other")
COV = np.column_stack([np.ones(len(y)), np.eye(4)[y][:, 1:], pd.get_dummies(tss, drop_first=True).values.astype(float)])

def resid(Z, idx):
    """Z(표준화 순위)를 절편 + 아형 + 조직 공급 기관에 회귀한 잔차, 다시 표준화."""
    C = COV[idx]
    C = np.column_stack([np.ones(len(idx)), C[:, 1:][:, C[:, 1:].std(0) > 0]])
    B = np.linalg.lstsq(C, Z, rcond=None)[0]
    R = Z - C @ B
    return R / R.std(0).clip(1e-12)

mean_bin = pd.qcut(logE.mean(0), 10, labels=False, duplicates="drop")   # 발현 수준 10분위
rows, pairs_out = [], {}
for name, A, X, xlog in [("miRNA", D["A_mi"], D["MI"], True), ("CpG", D["A_cg"], D["CG"], False)]:
    for subset, idx in [("all", np.arange(len(y))), ("LumA_only", np.where(y == 0)[0])]:
        ZE, ZR = zrank(logE[idx]), zrank(X[idx])
        g, r, rho = pair_rho(A, ZR, ZE)
        # 무작위 대조: 같은 조절자, 무작위 발현 유전자 (짝 수 동일)
        g0 = rng.choice(expressed, size=len(r))
        rho0 = (ZE[:, g0] * ZR[:, r]).mean(0)
        # 대조 2: 같은 유전자, 무작위 조절자 (유전자 쪽 특성 보존)
        r0 = rng.integers(0, X.shape[1], size=len(g))
        rho0g = (ZE[:, g] * ZR[:, r0]).mean(0)
        # 보정 상관: 순위를 아형·조직 공급 기관에 회귀한 잔차끼리의 상관 (partial Spearman)
        RE, RR = resid(ZE, idx), resid(ZR, idx)
        rho_adj = (RE[:, g] * RR[:, r]).mean(0)
        # 발현 수준 맞춘 반복 셔플: 짝마다 같은 10분위의 무작위 유전자로 바꿔 20번 → 중앙 ρ 의 귀무분포
        null_med = []
        for b in range(20):
            pools = {k: np.where(mean_bin == k)[0] for k in np.unique(mean_bin)}
            gb = np.array([rng.choice(pools[mean_bin[j]]) for j in g])
            null_med.append(np.median((ZE[:, gb] * ZR[:, r]).mean(0)))
        p = rho_p(rho, len(idx))
        q = stats.false_discovery_control(p)
        rows.append(dict(regulator=name, subset=subset, n_patients=len(idx), n_pairs=len(rho),
                         median_rho=np.median(rho), frac_neg=np.mean(rho < 0),
                         frac_sig_neg=np.mean((q < 0.05) & (rho < 0)), frac_sig_pos=np.mean((q < 0.05) & (rho > 0)),
                         random_median_rho=np.median(rho0), random_frac_neg=np.mean(rho0 < 0),
                         random_gene_kept_median_rho=np.median(rho0g),
                         adj_median_rho=np.median(rho_adj), adj_frac_neg=np.mean(rho_adj < 0),
                         matched_null_median_rho_mean=np.mean(null_med), matched_null_median_rho_min=np.min(null_med),
                         matched_null_median_rho_max=np.max(null_med),
                         mannwhitney_p_less=stats.mannwhitneyu(rho, rho0, alternative="less").pvalue))
        if subset == "all":
            xr = np.log1p(X) if xlog else np.log1p(X)          # ln(1+x): miRNA count, CpG β 모두 같은 식
            el = slope(xr[:, r], logE[:, g])
            # 측정 오차 경계: 역회귀(x ~ y)의 역수. 참 기울기 크기는 OLS 와 역회귀 사이에 있다
            el_rev = 1.0 / slope(logE[:, g], xr[:, r])
            pairs_out[name] = pd.DataFrame(dict(gene=np.array(D["genes"])[g], regulator=np.array(
                D["mirnas"] if name == "miRNA" else D["cpgs"])[r], rho=rho, q=q, rho_random=rho0, elasticity=el, elasticity_rev=el_rev,
                gene_median_E=np.median(D["E"][:, g], axis=0), rho_adj=rho_adj))
assump = pd.DataFrame(rows)

# A1 보조: TargetScan Score 가 더 음(강한 예측)일수록 ρ 가 더 음인가
mi_map = pd.read_csv(gx.ROOT / cfg["data_dir"] / "miRNA_mRNA_interaction.csv")
key2mi = {gx.mirna_key(n): n for n in D["mirnas"]}
mi_map["regulator"] = mi_map.Mirna.map(lambda s: key2mi.get(gx.mirna_key(s)))
sc = pairs_out["miRNA"].merge(mi_map.groupby(["Gene", "regulator"], as_index=False).Score.min(),
                              left_on=["gene", "regulator"], right_on=["Gene", "regulator"])
score_rho = stats.spearmanr(sc.Score, sc.rho)

# A3: 탄력성 분포 (유의하게 음인 짝에서 가장 엄격하게 비교)
el_rows = []
for name, df in pairs_out.items():
    for sub, m in [("all_pairs", np.ones(len(df), bool)), ("sig_negative", (df.q < 0.05) & (df.rho < 0))]:
        m = m & (df.gene_median_E >= 10)                  # 발현이 충분한 유전자: E/(1+E) > 0.9
        e = df.elasticity[m]
        expected = ALPHA_ELASTICITY * np.median(df.gene_median_E[m] / (1 + df.gene_median_E[m]))
        el_rows.append(dict(regulator=name, pairs=sub, n=int(m.sum()), expected_slope_at_median_E=expected,
                            slope_if_reliability_0_8=np.median(e) / 0.8, slope_if_reliability_0_5=np.median(e) / 0.5,
                            median_elasticity=np.median(e),
                            median_reverse_bound=np.median(df.elasticity_rev[m]),
                            frac_rev_bound_steeper=np.mean(df.elasticity_rev[m] <= ALPHA_ELASTICITY),
                            q25=np.quantile(e, .25), q75=np.quantile(e, .75), assumed=ALPHA_ELASTICITY,
                            frac_steeper_than_assumed=np.mean(e <= ALPHA_ELASTICITY)))
elast = pd.DataFrame(el_rows)

# A4: 유전자별 R² — 발현 ~ u(연결 miRNA log 평균), 발현 ~ v(연결 CpG β 중앙값)
U, V = gx.channel_matrices(D["MI"], D["CG"], D["A_mi"], D["A_cg"])
has_mi = np.asarray(D["A_mi"].sum(1)).ravel() > 0
has_cg = np.asarray(D["A_cg"].sum(1)).ravel() > 0
def r2(Xg, Yg):
    return np.array([np.corrcoef(Xg[:, j], Yg[:, j])[0, 1] ** 2 if Xg[:, j].std() > 0 else np.nan
                     for j in range(Xg.shape[1])])
both = np.where(has_mi & has_cg)[0]
r2u, r2v = r2(U[:, both], logE[:, both]), r2(V[:, both], logE[:, both])
perm = rng.permutation(len(both))                       # 대조: 다른 유전자의 요약값
r2u0, r2v0 = r2(U[:, both[perm]], logE[:, both]), r2(V[:, both[perm]], logE[:, both])
a4_wilcoxon = stats.wilcoxon(r2v, r2u, nan_policy="omit")
lA = np.where(y == 0)[0]                                 # 아형 구조 영향 점검: LumA 안에서 다시
r2u_l, r2v_l = r2(U[np.ix_(lA, both)], logE[np.ix_(lA, both)]), r2(V[np.ix_(lA, both)], logE[np.ix_(lA, both)])
a4 = pd.DataFrame([dict(summary=s, n_genes=len(both), median_r2=np.nanmedian(a), mean_r2=np.nanmean(a),
                        random_median_r2=np.nanmedian(b), LumA_only_median_r2=np.nanmedian(c))
                   for s, a, b, c in [("u_miRNA", r2u, r2u0, r2u_l), ("v_CpG", r2v, r2v0, r2v_l)]])

# %% 저장·출력 (집계만; 짝별 ρ 는 그림용 분위 요약만)
assump.to_csv(OUT / "assump_A1A2_correlation.csv", index=False)
elast.to_csv(OUT / "assump_A3_elasticity.csv", index=False)
a4.to_csv(OUT / "assump_A4_r2.csv", index=False)
for name, df in pairs_out.items():
    df[["rho", "rho_random", "elasticity", "elasticity_rev"]].to_csv(OUT / f"assump_pairs_{name}.csv.gz", index=False)
pd.Series(dict(score_vs_rho_spearman=score_rho.statistic, score_vs_rho_p=score_rho.pvalue,
               n_pairs_with_score=len(sc), a4_wilcoxon_v_minus_u_p=a4_wilcoxon.pvalue,
               a4_frac_v_gt_u=np.nanmean(r2v > r2u))).to_csv(OUT / "assump_misc.csv")
pd.set_option("display.width", 220)
print(assump.round(4).to_string(index=False)); print(elast.round(3).to_string(index=False))
print(a4.round(4).to_string(index=False))
print(f"Score vs ρ: Spearman {score_rho.statistic:.3f} (p={score_rho.pvalue:.2e}, n={len(sc)}) | "
      f"A4 R²(v) > R²(u) 비율 {np.nanmean(r2v > r2u):.3f}, Wilcoxon p={a4_wilcoxon.pvalue:.2e}")
