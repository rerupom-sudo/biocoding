# %% 01_data_check.py — 주차 1 자료 점검 (설계서 v1.0 §3.1)
# 입력: data/brca/*.csv (Zenodo 15175435)  출력: prelim/results/01_*.csv
import numpy as np, pandas as pd, pathlib
ROOT = pathlib.Path(__file__).resolve().parents[1]
D, OUT = ROOT / "data/brca", ROOT / "prelim/results"

# %% 읽기 (행 = 특징, 열 = 환자)
mrna  = pd.read_csv(D / "mRNA_NormCount.csv", index_col=0)
mirna = pd.read_csv(D / "miRNA_NormCount.csv", index_col=0)
meth  = pd.read_csv(D / "methyl_NormBeta.csv", index_col=0)
lab   = pd.read_csv(D / "dependent_variables.csv", index_col=0)["Label"]
mi_map = pd.read_csv(D / "miRNA_mRNA_interaction.csv")
cg_map = pd.read_csv(D / "CpG_mRNA_interaction.csv")

# %% 1. 환자 ID 정렬
ids = {k: list(v.columns) for k, v in {"mrna": mrna, "mirna": mirna, "meth": meth}.items()}
ids["label"] = list(lab.index)
same_order = all(v == ids["mrna"] for v in ids.values())
print("[1] 환자 수", {k: len(v) for k, v in ids.items()}, "| 순서까지 동일:", same_order,
      "| 중복 ID:", {k: len(v) - len(set(v)) for k, v in ids.items()})
na = {k: int(v.isna().sum().sum()) for k, v in {"mrna": mrna, "mirna": mirna, "meth": meth}.items()}
print("    결측 수", na)

# %% 2. 라벨 코드
cnt = lab.value_counts().sort_index()
print("[2] 라벨 코드별 n", cnt.to_dict())   # 논문 표 2: LumA 393, LumB 124, HER2+ 38, Basal 114

# %% 3. 입력 단위
def desc(x, name):
    v = x.values.ravel()
    return dict(block=name, min=v.min(), median=np.median(v), max=v.max(),
                frac_zero=(v == 0).mean(), frac_integer=np.mean(np.isclose(v, np.round(v))))
units = pd.DataFrame([desc(mrna, "mRNA"), desc(mirna, "miRNA"), desc(meth, "CpG beta")])
print("[3] 값 범위\n", units.round(3).to_string(index=False))

# %% 4. 상호작용 점수
print("[4] miRNA–mRNA 쌍", len(mi_map), "| 유전자", mi_map.Gene.nunique(), "| miRNA", mi_map.Mirna.nunique(),
      "| Score 범위", mi_map.Score.min(), "~", mi_map.Score.max(), "| Score 결측", mi_map.Score.isna().sum())
print("    CpG–mRNA 쌍", len(cg_map), "| 유전자", cg_map.Gene.nunique(), "| CpG", cg_map.CpG.nunique())
print("    miRNA 맵 중 발현 자료에 있는 miRNA 비율", mi_map.Mirna.isin(mirna.index).mean().round(3),
      "| 유전자 비율", mi_map.Gene.isin(mrna.index).mean().round(3))
print("    CpG 맵 중 메틸화 자료에 있는 CpG 비율", cg_map.CpG.isin(meth.index).mean().round(3),
      "| 유전자 비율", cg_map.Gene.isin(mrna.index).mean().round(3))

# %% 5. 유전자 범주별 δ (논문 식 정리판, 전체 유전자 기준 기술 통계)
f = lambda x: np.exp(-1.5 * np.log2(1 + x))
mi_ok = mi_map[mi_map.Mirna.isin(mirna.index) & mi_map.Gene.isin(mrna.index)]
cg_ok = cg_map[cg_map.CpG.isin(meth.index) & cg_map.Gene.isin(mrna.index)]
F_mi, F_cg = f(mirna), f(meth)                                  # 조절자 × 환자
d1 = F_mi.loc[mi_ok.Mirna].set_axis(mi_ok.Gene.values).groupby(level=0).mean()
d2 = F_cg.loc[cg_ok.CpG].set_axis(cg_ok.Gene.values).groupby(level=0).mean()
genes = mrna.index
D1 = d1.reindex(genes).fillna(1.0); D2 = d2.reindex(genes).fillna(1.0)
delta = (D1 + D2) / 2
has_mi, has_cg = genes.isin(d1.index), genes.isin(d2.index)
cat = np.select([has_mi & has_cg, has_mi, has_cg], ["both", "miRNA_only", "CpG_only"], "none")
rows = []
for c in ["both", "miRNA_only", "CpG_only", "none"]:
    m = cat == c
    rows.append(dict(category=c, n_genes=int(m.sum()),
                     delta1_mean=D1[m].values.mean(), delta2_mean=D2[m].values.mean(),
                     delta_mean=delta[m].values.mean(),
                     delta_between_patient_sd=delta[m].std(axis=1).mean()))
cats = pd.DataFrame(rows)
print("[5] 유전자 범주별 δ\n", cats.round(4).to_string(index=False))
print("    δ1 분위수(miRNA 연결 유전자):", np.quantile(d1.values, [0, .25, .5, .75, 1]).round(6))

# %% 저장 (집계만)
pd.Series({**{f"n_{k}": len(v) for k, v in ids.items()}, "same_order": same_order}).to_csv(OUT / "01_ids.csv")
cnt.rename("n").to_csv(OUT / "01_label_counts.csv")
units.to_csv(OUT / "01_units.csv", index=False)
cats.to_csv(OUT / "01_delta_by_category.csv", index=False)
