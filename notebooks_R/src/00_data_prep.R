# %% [markdown]
# # 00 · 자료 준비 — 읽기, 점검, miRNA 이름 정규화, δ·채널 계산
#
# > 이 노트북 묶음은 GAIN-BRCA(Patel 외, *Bioinformatics Advances* 2025, vbaf116)를 재현·점검하고 확장한 학술제 예비 분석을 **R 로 다시 실행**한 것이다. 같은 분석을 먼저 Python 으로 했고, 노트북마다 끝에 Python 결과와 대조한다.
# >
# > 보안: TCGA-BRCA 공개 자료지만 개인 단위 행렬과 환자 ID 는 출력하지 않는다. 표·그림은 집계값만 남긴다.
#
# ## 노트북 구성
#
# | 번호 | 내용 | 주요 산출물 |
# |---|---|---|
# | **00** | 자료 읽기·점검, miRNA 이름 정규화, δ·채널 계산, 분할 | `cache/00_D.rds`, `cache/00_PRE.rds` |
# | 01 | GAIN-BRCA 재현: 공개 코드 문제점과 같은 조건 재평가 | 재현 표 |
# | 02 | 가정 점검 A1~A4: 조절자–발현 관계 | 보정 상관, 귀무분포 |
# | 03 | 표현 비교와 사전 지정 가설 H1~H4, A5·A6 | Elastic-net 표현 12종 |
# | 04 | 분류기 15종 중첩 교차검증 | 표현·하이퍼파라미터 안쪽 선택 |
# | 05 | R7 확장: XGBoost · group lasso · sparse group lasso | 유전자 5,000 · 섞은 대조 |
# | 06 | 해석: 계수·안정성 선택·SHAP 비교 | sparse group lasso vs SHAP |
# | 07 | 종합 지표와 그림 | 15개 지표 순위, 그림 |
# | 08 | 최종 모형과 가상 환자 | 대시보드 모형 점검 |
# | A1 | (Python 부록) 신경망: GAIN-BRCA DNN, GAIN-L | 저장 결과 |
#
# ## 이 노트북의 핵심
# - 자료는 Zenodo 15175435 에 공개된 CSV 6개다. 669명, 세 오믹스(mRNA·miRNA·CpG 메틸화), PAM50 아형 라벨.
# - 공개 코드는 miRNA 이름 대소문자가 달라 **miRNA 연결을 7개만** 썼다. 이름을 정규화하면 214개 miRNA, 28,089쌍이 연결된다.
# - 이후 모든 노트북이 쓰는 δ(GAIN-BRCA 변환)와 R7 채널(u, v)을 여기서 한 번 계산해 저장한다. 라벨을 쓰지 않는 변환이라 교차검증 밖에서 계산해도 누수가 없다.

# %%
# ==========================================================================
# 0. 환경 설정
# ==========================================================================
invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))
source("R/brca_utils.R")
P <- setup_paths(".")
setup_plot()
RUN <- FALSE        # TRUE 로 바꾸면 캐시를 무시하고 다시 계산한다
cat("R", R.version$major, ".", R.version$minor, " · data.table", as.character(packageVersion("data.table")),
	" · glmnet", as.character(packageVersion("glmnet")), " · xgboost", as.character(packageVersion("xgboost")),
	" · sparsegl", as.character(packageVersion("sparsegl")), "\n", sep = "")

# %% [markdown]
# ## 1. 자료 파일
#
# | 파일 | 내용 | 단위 |
# |---|---|---|
# | `mRNA_NormCount.csv` | 유전자 × 환자 발현 | DESeq2 정규화 count (로그 아님) |
# | `miRNA_NormCount.csv` | miRNA × 환자 발현 | DESeq2 정규화 count |
# | `methyl_NormBeta.csv` | CpG × 환자 메틸화 | β 값 (0~1) |
# | `miRNA_mRNA_interaction.csv` | miRNA–표적 유전자 짝 + TargetScan Score | |
# | `CpG_mRNA_interaction.csv` | CpG–유전자 짝 | |
# | `dependent_variables.csv` | PAM50 라벨 0~3 | 0 LumA · 1 LumB · 2 HER2-enriched · 3 Basal |

# %%
# ==========================================================================
# 1-1. 읽기와 환자 순서 확인 — load_brca() 안에서 세 오믹스·라벨의 환자 순서가 같은지 stopifnot 으로 확인한다
# ==========================================================================
D <- run_cached("00_D", load_brca(P$DATA), RUN)
dims <- data.frame(
	block = c("mRNA", "miRNA", "CpG", "label"),
	patients = c(nrow(D$E), nrow(D$MI), nrow(D$CG), length(D$y)),
	features = c(ncol(D$E), ncol(D$MI), ncol(D$CG), 1)
)
tab(dims, "00_dims.csv", caption = "자료 크기")
# 해석: 세 오믹스 모두 669명, 순서가 같다. 유전자 24,117 · miRNA 328 · CpG 17,694.

# %%
# ==========================================================================
# 1-2. 라벨 분포 — 논문 표 2 의 표본 수(393/124/38/114)와 같아야 한다
# ==========================================================================
lab <- data.frame(code = 0:3, subtype = CLASSES, n = as.integer(table(factor(D$y, 0:3))))
lab$pct <- round(100 * lab$n / sum(lab$n), 1)
tab(lab, "00_labels.csv", caption = "PAM50 아형 분포")

p <- ggplot(lab, aes(factor(subtype, CLASSES), n, fill = subtype)) +
	geom_col(width = 0.6) +
	geom_text(aes(label = paste0(n, " (", pct, "%)")), vjust = -0.3, size = 3.5) +
	scale_fill_manual(values = c(LumA = "#2f5d9e", LumB = "#6f9fd8", HER2E = "#b8357f", Basal = "#cf4636"), guide = "none") +
	labs(x = NULL, y = "Patients", title = "PAM50 subtype distribution (n = 669)")
fig(p, "00_labels.png", w = 6, h = 3.5)
# 해석: HER2-enriched 가 38명(6%)으로 적다. 그래서 정확도보다 macro-F1(아형별 F1 평균)을 1차 지표로 쓴다.

# %% [markdown]
# ## 2. 입력 단위 점검
#
# GAIN-BRCA 변환 f(x) = (1+x)^(−2.16) 은 **x 가 0~1 근처**일 때 의미가 있다. CpG β 는 0~1 이지만 miRNA 는 정규화 count 라 수백~수만이다. count 에 f 를 그대로 쓰면 값이 0 으로 무너진다.

# %%
# ==========================================================================
# 2-1. 블록별 값 범위
# ==========================================================================
rng <- data.frame(
	block = c("mRNA count", "miRNA count", "CpG beta"),
	min = c(min(D$E), min(D$MI), min(D$CG)),
	median = c(median(D$E), median(D$MI), median(D$CG)),
	max = c(max(D$E), max(D$MI), max(D$CG)),
	zero_frac = c(mean(D$E == 0), mean(D$MI == 0), mean(D$CG == 0))
)
tab(rng, "00_ranges.csv", digits = 4, caption = "값 범위")

fm <- f_paper(D$MI)
fc <- f_paper(D$CG)
fx <- data.frame(
	input = c("f(miRNA count)", "f(CpG beta)"),
	median = c(median(fm), median(fc)),
	q90 = c(quantile(fm, 0.9), quantile(fc, 0.9)),
	frac_below_0.01 = c(mean(fm < 0.01), mean(fc < 0.01))
)
tab(fx, "00_f_values.csv", digits = 4, caption = "변환 f 를 그대로 적용한 값")
# 해석: miRNA count 에 f 를 쓰면 대부분 0.01 아래로 무너진다 → δ1(miRNA 쪽)은 사실상 0, δ 는 "CpG 쪽 절반"만 남는다.

# %%
# ==========================================================================
# 2-2. 분포 그림 (log1p 척도)
# ==========================================================================
set.seed(1)
smp <- function(M, n = 20000) {
	sample(as.numeric(M), n)
}
dd <- rbind(
	data.frame(block = "mRNA log(1+count)", v = log1p(smp(D$E))),
	data.frame(block = "miRNA log(1+count)", v = log1p(smp(D$MI))),
	data.frame(block = "CpG beta", v = smp(D$CG))
)
p <- ggplot(dd, aes(v)) +
	geom_histogram(bins = 60, fill = "#0e6b70") +
	facet_wrap(~block, scales = "free") +
	labs(x = NULL, y = "Count (random 20,000 values)", title = "Input scales")
fig(p, "00_scales.png", w = 10, h = 3.2)

# %% [markdown]
# ## 3. miRNA 이름 정규화
#
# 발현 파일은 `hsa-mir-21`, 상호작용 파일은 `hsa-miR-21-5p` 처럼 대소문자와 끝(5p/3p)이 다르다. 공개 코드는 이름을 그대로 맞춰 **let-7 계열 7개만** 연결됐다. 소문자로 바꾸고 끝의 5p/3p 를 떼면 대부분 연결된다.

# %%
# ==========================================================================
# 3-1. 정규화 전·후 연결 수
# ==========================================================================
mi_raw <- fread(file.path(P$DATA, "miRNA_mRNA_interaction.csv"), data.table = FALSE)
exact <- unique(mi_raw$Mirna[mi_raw$Mirna %in% D$mirnas])
norm_n <- length(unique(D$mi_map$mirna_expr))
nm <- data.frame(
	method = c("공개 코드 (이름 그대로)", "정규화 (소문자, 5p/3p 제거)"),
	mirnas_linked = c(length(exact), norm_n),
	pairs = c(sum(mi_raw$Mirna %in% D$mirnas & mi_raw$Gene %in% D$genes), nrow(D$mi_map))
)
tab(nm, "00_mirna_names.csv", caption = "miRNA 이름 맞추기")
cat("그대로 맞는 miRNA:", paste(exact, collapse = ", "), "\n")
ex <- head(unique(mi_raw$Mirna[!mi_raw$Mirna %in% D$mirnas]), 6)
print(data.frame(interaction_file = ex, normalized_key = mirna_key(ex), expression_file = D$mirnas[match(mirna_key(ex), mirna_key(D$mirnas))]))
# 해석: 그대로는 7개, 정규화하면 214개 miRNA · 28,089쌍. 이후 분석은 정규화한 연결을 쓴다.

# %% [markdown]
# ## 4. 조절 연결 범주와 δ
#
# δ = (δ1 + δ2)/2, δ1 = 연결 miRNA 의 f 평균, δ2 = 연결 CpG 의 f 평균, 조절자가 없으면 δ = 1. 변환된 발현은 log(1 + δ·E) 다.
#
# R7 채널은 유전자마다 세 값을 옆에 놓는다: **[ log(1+E), u = 연결 miRNA log(1+count) 평균, v = 연결 CpG β 중앙값 ]**. 곱하지 않고 모형이 쓸지 정하게 한다.

# %%
# ==========================================================================
# 4-1. δ·채널 계산 (라벨 미사용) — 섞은 δ(시드 1~5)와 섞은 채널 대조도 함께
# ==========================================================================
PRE <- run_cached("00_PRE", precompute(D, 1:5), RUN)
has_mi <- rowSums(D$A_mi) > 0
has_cg <- rowSums(D$A_cg) > 0
cat_g <- ifelse(has_mi & has_cg, "both", ifelse(has_mi, "miRNA only", ifelse(has_cg, "CpG only", "none")))
dc <- do.call(rbind, lapply(c("both", "miRNA only", "CpG only", "none"), function(k) {
	j <- which(cat_g == k)
	data.frame(
		category = k,
		genes = length(j),
		delta_mean = mean(PRE$delta[, j]),
		delta_between_patient_sd = mean(apply(PRE$delta[, j, drop = FALSE], 2, sd))
	)
}))
tab(dc, "00_delta_by_category.csv", caption = "연결 범주별 δ")

p <- ggplot(dc, aes(category, delta_mean)) +
	geom_col(fill = "#0e6b70", width = 0.6) +
	geom_errorbar(aes(ymin = delta_mean - delta_between_patient_sd, ymax = delta_mean + delta_between_patient_sd), width = 0.2) +
	geom_text(aes(label = paste0(genes, " genes")), y = 0.05, colour = "white", size = 3.2) +
	labs(x = "Regulator links", y = "Mean delta (+/- between-patient SD)", title = "Delta by regulator category")
fig(p, "00_delta_by_category.png", w = 7, h = 3.5)
# 해석: miRNA 만 연결된 유전자의 δ 는 환자와 무관하게 거의 0.5 (환자 간 SD 0.02) → 발현에 상수 0.5 를 곱하는 것과 같다.

# %%
# ==========================================================================
# 4-2. 채널 행렬 요약
# ==========================================================================
ch <- data.frame(
	channel = c("u (miRNA)", "v (CpG)"),
	genes_with_value = c(sum(has_mi), sum(has_cg)),
	median_value = c(median(PRE$U[, has_mi]), median(PRE$V[, has_cg])),
	between_patient_sd = c(median(apply(PRE$U[, has_mi], 2, sd)), median(apply(PRE$V[, has_cg], 2, sd)))
)
tab(ch, "00_channels.csv", caption = "R7 채널 요약")

# %% [markdown]
# ## 5. 교차검증 분할
#
# 모든 노트북은 **같은 분할**을 쓴다. 외부: 층화 5겹 × 3반복(시드 2026) = 15개 적합. 내부: 외부 훈련 집합마다 층화 3겹(시드 1000+k). Python 결과와 같은 겹으로 비교하려고, 분할은 Python(scikit-learn)에서 한 번 뽑아 행 번호로 저장한 파일(`input/*_rows.csv`, `tools/export_splits.py`)을 읽는다.

# %%
# ==========================================================================
# 5-1. 분할 읽기와 아형 균형 점검
# ==========================================================================
S <- read_splits()
sz <- do.call(rbind, lapply(S, function(s) {
	data.frame(split = s$split, rep = s$rep, fold = s$fold, train = length(s$tr), test = length(s$te),
		test_LumA = sum(D$y[s$te] == 0), test_LumB = sum(D$y[s$te] == 1), test_HER2E = sum(D$y[s$te] == 2), test_Basal = sum(D$y[s$te] == 3),
		inner_sizes = paste(sapply(s$inner, function(x) length(x$b)), collapse = "/"))
}))
tab(sz, "00_splits.csv", caption = "외부 15겹과 내부 3겹 크기")
stopifnot(all(table(unlist(lapply(S, function(s) s$te))) == 3))   # 반복마다 모든 환자가 시험 겹에 한 번
cat("반복마다 669명이 시험 겹에 정확히 한 번씩 들어간다.\n")

# %% [markdown]
# ## 6. Python 결과와 대조

# %%
# ==========================================================================
# 6-1. 연결 범주별 δ: Python(prelim/07, delta_by_category.csv) vs R
# ==========================================================================
py <- fread(file.path(P$PY, "delta_by_category.csv"), data.table = FALSE)
print(py)
cat("R: 연결 쌍 miRNA", nrow(D$mi_map), "· CpG", nrow(D$cg_map), "(Python 28,089 · 10,513)\n")

# %% [markdown]
# ## 정리
# - 자료는 669명, 아형 비율이 크게 다르다(HER2E 6%) → 1차 지표 macro-F1.
# - miRNA 이름을 정규화하지 않으면 연결이 7개뿐이다. 정규화 후 214개 miRNA, 28,089쌍.
# - miRNA count 에 변환 f 를 그대로 쓰면 값이 0 으로 무너져, δ 는 사실상 CpG 정보의 절반과 상수 곱이 된다. 01·03 에서 이것이 예측에 이득을 주는지 본다.
# - δ·채널은 라벨을 쓰지 않아 한 번만 계산해 저장했다. 유전자 선택·표준화처럼 학습이 필요한 단계는 이후 노트북에서 훈련 겹 안에서만 한다.
