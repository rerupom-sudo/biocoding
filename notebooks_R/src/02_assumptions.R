# %% [markdown]
# # 02 · 가정 점검 A1~A4 — 조절자와 발현의 관계
#
# ## 핵심 아이디어
# GAIN-BRCA 의 δ 변환은 네 가지 가정 위에 서 있다. 이 노트북은 자료가 그 가정을 지지하는지 **관측 자료의 연관**으로 점검한다(인과 검정이 아니다).
#
# | 가정 | 내용 | 점검 방법 |
# |---|---|---|
# | A1 | miRNA 는 표적 유전자 발현을 낮춘다 | 짝마다 Spearman ρ, 아형·조직 공급 기관 보정, 무작위 짝 귀무분포 |
# | A2 | CpG 메틸화는 발현을 낮춘다 | 같은 방법 |
# | A3 | 억제 크기는 f(x) = (1+x)^(−2.16) 을 따른다 | 짝별 기울기 d log(1+E) / d log(1+x) (기술 통계만) |
# | A4 | miRNA·CpG 를 1:1 무게로 합친다 | 유전자별 R²: 발현 ~ u(miRNA), 발현 ~ v(CpG) |
#
# A5(δ 가 분류를 개선)·A6(ADASYN)은 모형 비교라 03 에서 본다.
#
# **방법 메모**
# - Spearman ρ = 열별 순위를 표준화한 값끼리의 평균 곱.
# - 보정 상관(partial Spearman): 순위를 [절편 + 아형 + 조직 공급 기관]에 회귀한 잔차끼리의 상관. 조직 공급 기관은 TCGA 바코드 두 번째 필드(5명 미만은 "other")로, 배치 효과의 대리 변수다.
# - 짝들이 유전자·조절자를 공유해 독립이 아니다. 그래서 짝 수로 하는 검정(Mann–Whitney 등) 대신 **무작위 짝 귀무분포**(발현 수준 10분위를 맞춘 무작위 유전자로 바꿔 200회)와 **환자 재표집 구간**(200회)을 쓴다.
#
# | 절 | 내용 |
# |---|---|
# | 1 | A1·A2 상관 분포 |
# | 2 | 보정 상관, 귀무분포, 환자 재표집 |
# | 3 | A1 보조: TargetScan Score |
# | 4 | A3 억제 크기 (기술 통계) |
# | 5 | A4 채널별 설명력 |
# | 6 | Python 결과와 대조 |

# %%
# ==========================================================================
# 0. 환경 설정
# ==========================================================================
invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))
source("R/brca_utils.R")
P <- setup_paths(".")
setup_plot()
D <- readRDS(file.path(P$CACHE, "00_D.rds"))
PRE <- readRDS(file.path(P$CACHE, "00_PRE.rds"))
RUN <- FALSE
set.seed(2026)

# %%
# ==========================================================================
# 0-1. 공변량 행렬: 절편 + 아형(3열) + 조직 공급 기관(TSS) — 환자 ID 는 이 셀 안에서만 쓰고 출력하지 않는다
# ==========================================================================
tss <- sapply(strsplit(D$pid, ".", fixed = TRUE), `[`, 2)
small <- names(which(table(tss) < 5))
tss[tss %in% small] <- "other"
COV <- model.matrix(~ factor(D$y) + factor(tss))
cat("공변량 열:", ncol(COV), "(절편 1 + 아형 3 + 조직 공급 기관", ncol(COV) - 4, ")\n")

# 열별 순위 표준화 (모집단 SD)
zrank <- function(X) {
	R <- apply(X, 2, rank)
	m <- colMeans(R)
	s <- sqrt(colMeans(R^2) - m^2)
	sweep(sweep(R, 2, m, "-"), 2, pmax(s, 1e-12), "/")
}
# 공변량에 회귀한 잔차를 다시 표준화
resid_std <- function(Z, C = COV) {
	R <- qr.resid(qr(C), Z)
	m <- colMeans(R)
	s <- sqrt(colMeans(R^2) - m^2)
	sweep(sweep(R, 2, m, "-"), 2, pmax(s, 1e-12), "/")
}
# 짝별 상관 (열 표준화된 두 행렬의 같은 위치 열끼리)
pair_cor <- function(A, B) {
	colMeans(A * B)
}

# %% [markdown]
# ## 1. A1·A2 상관 분포

# %%
# ==========================================================================
# 1-1. 짝별 ρ (보정 전), 무작위 대조 두 가지
# ==========================================================================
ZE <- run_cached("02_ZE", zrank(D$logE), RUN)
ZM <- zrank(D$MI)
ZC <- zrank(D$CG)
expressed <- which(colMeans(D$E > 0) >= 0.8)
pairs <- list(
	miRNA = summary(as(D$A_mi, "TsparseMatrix"))[, 1:2],
	CpG = summary(as(D$A_cg, "TsparseMatrix"))[, 1:2]
)
Zreg <- list(miRNA = ZM, CpG = ZC)
n <- length(D$y)
rho_p <- function(rho) {
	t <- rho * sqrt((n - 2) / (1 - rho^2 + 1e-12))
	2 * pt(-abs(t), n - 2)
}
A12 <- list()
for (nm in names(pairs)) {
	g <- pairs[[nm]][, 1]
	r <- pairs[[nm]][, 2]
	rho <- pair_cor(ZE[, g], Zreg[[nm]][, r])
	rho0 <- pair_cor(ZE[, sample(expressed, length(r), replace = TRUE)], Zreg[[nm]][, r])       # 같은 조절자, 무작위 유전자
	rho0g <- pair_cor(ZE[, g], Zreg[[nm]][, sample(ncol(Zreg[[nm]]), length(g), replace = TRUE)])   # 같은 유전자, 무작위 조절자
	q <- p.adjust(rho_p(rho), "BH")
	A12[[nm]] <- list(g = g, r = r, rho = rho, rho0 = rho0, q = q)
	cat(nm, ": 짝", length(rho), "· ρ 중앙값", round(median(rho), 4), "· 무작위 유전자", round(median(rho0), 4),
		"· 무작위 조절자", round(median(rho0g), 4), "· 음 비율", round(mean(rho < 0), 3),
		"· 유의(FDR 5%) 음", round(mean(q < 0.05 & rho < 0), 3), "/ 양", round(mean(q < 0.05 & rho > 0), 3), "\n")
}

# %%
# ==========================================================================
# 1-2. 그림: 주석된 짝 vs 무작위 짝
# ==========================================================================
dd <- do.call(rbind, lapply(names(A12), function(nm) {
	rbind(data.frame(reg = nm, set = "Annotated pairs", rho = A12[[nm]]$rho), data.frame(reg = nm, set = "Random pairs", rho = A12[[nm]]$rho0))
}))
p <- ggplot(dd, aes(rho, colour = set)) +
	geom_density(linewidth = 0.8) +
	geom_vline(xintercept = 0, linetype = 2) +
	facet_wrap(~reg, scales = "free_y") +
	scale_colour_manual(values = c("Annotated pairs" = "#0e6b70", "Random pairs" = "#8a96a3")) +
	labs(x = "Spearman rho (regulator vs target expression)", y = "Density", colour = NULL, title = "A1/A2: regulator-target correlations") +
	theme(legend.position = "bottom")
fig(p, "02_rho_density.png", w = 9, h = 3.8)
# 해석: CpG 짝은 무작위보다 뚜렷이 음으로 치우치고, miRNA 짝은 무작위와 거의 겹친다.

# %% [markdown]
# ## 2. 보정 상관과 귀무분포
#
# 아형이 다르면 발현과 조절자가 함께 달라져 상관이 생길 수 있다(교란). 아형과 조직 공급 기관을 보정한 상관으로 다시 보고, 그 중앙값이 무작위 짝보다 음인지 본다.

# %%
# ==========================================================================
# 2-1. 보정 상관 + 발현 10분위 맞춘 무작위 짝 200회 + 환자 재표집 200회 (8코어)
# ==========================================================================
RE <- run_cached("02_RE", resid_std(ZE), RUN)
mean_bin <- cut(colMeans(D$logE), quantile(colMeans(D$logE), 0:10 / 10), include.lowest = TRUE, labels = FALSE)
pools <- split(seq_along(mean_bin), mean_bin)
adj <- run_cached("02_adj", {
	out <- list()
	for (nm in names(pairs)) {
		g <- pairs[[nm]][, 1]
		r <- pairs[[nm]][, 2]
		RR <- resid_std(Zreg[[nm]])
		obs <- median(pair_cor(RE[, g], RR[, r]))
		null <- unlist(mclapply(1:200, function(b) {
			set.seed(10000 + b)
			gb <- sapply(mean_bin[g], function(k) pools[[k]][sample.int(length(pools[[k]]), 1)])
			median(pair_cor(RE[, gb], RR[, r]))
		}, mc.cores = 8))
		# 환자 재표집: 표본마다 순위 → 공변량 잔차 → 표준화를 다시 해 보정 상관 전체 절차를 반복한다
		ug <- sort(unique(g))
		ur <- sort(unique(r))
		Xg <- D$logE[, ug]
		Xr <- (if (nm == "miRNA") D$MI else D$CG)[, ur]
		boot <- unlist(mclapply(1:200, function(b) {
			set.seed(20000 + b)
			i <- sample.int(n, n, replace = TRUE)
			Ci <- COV[i, ]
			Ci <- Ci[, c(TRUE, apply(Ci[, -1, drop = FALSE], 2, sd) > 0), drop = FALSE]
			Eb <- resid_std(zrank(Xg[i, ]), Ci)
			Rb <- resid_std(zrank(Xr[i, ]), Ci)
			median(pair_cor(Eb[, match(g, ug)], Rb[, match(r, ur)]), na.rm = TRUE)
		}, mc.cores = 8))
		out[[nm]] <- data.frame(regulator = nm, n_pairs = length(g), adj_median_rho = obs,
			boot_lo = quantile(boot, 0.025), boot_hi = quantile(boot, 0.975),
			null_mean = mean(null), null_lo = quantile(null, 0.025), null_hi = quantile(null, 0.975),
			empirical_p_less = (1 + sum(null <= obs)) / (1 + length(null)), effect_vs_null = obs - mean(null))
	}
	do.call(rbind, out)
}, RUN)
tab(adj, "02_A1A2_adjusted.csv", digits = 4, caption = "보정 상관 중앙값, 환자 재표집 95% 구간, 무작위 짝 귀무분포")
# 해석: 두 조절자 모두 무작위 짝보다 음(경험적 p = 1/201)이지만, miRNA 는 차이가 매우 작고 CpG 는 크다.

# %% [markdown]
# ## 3. A1 보조: 예측 강도(TargetScan Score)와 상관
#
# Score 가 더 음(강한 결합 예측)일수록 ρ 가 더 음이어야 A1 이 지지된다.

# %%
# ==========================================================================
# 3-1. Score vs ρ (짝마다 가장 강한 Score)
# ==========================================================================
mi_raw <- fread(file.path(P$DATA, "miRNA_mRNA_interaction.csv"), data.table = FALSE)
mi_raw$reg <- D$mirnas[match(mirna_key(mi_raw$Mirna), mirna_key(D$mirnas))]
best_score <- aggregate(Score ~ Gene + reg, data = mi_raw[!is.na(mi_raw$reg), ], FUN = min)
pm <- data.frame(Gene = D$genes[A12$miRNA$g], reg = D$mirnas[A12$miRNA$r], rho = A12$miRNA$rho)
pm <- merge(pm, best_score, by = c("Gene", "reg"))
# 짝들이 유전자·조절자를 공유해 독립이 아니므로 p 값은 내지 않고 상관계수만 기술한다
st <- cor(pm$Score, pm$rho, method = "spearman")
cat("Score vs ρ: Spearman", round(st, 4), "· 짝", nrow(pm), "(짝 간 의존 때문에 p 값은 보고하지 않음)\n")
# 해석: 상관이 거의 0 → 예측 강도가 실제 발현 관계를 설명하지 못한다(A1 지지 약함).

# %% [markdown]
# ## 4. A3 억제 크기 (기술 통계)
#
# 논문 식 f 는 발현을 (1+x)^(−2.16) 배로 줄인다. E 가 클 때 log(1+E) 의 log(1+x) 에 대한 기울기는 −2.16 에 가까워진다(점근적 참고값, 유한한 E 에서는 정확히 −2.16 이 아니다). 발현이 충분한 유전자(중앙값 E ≥ 10)에서 짝별 단순회귀 기울기를 본다.
#
# **판정 보류**: 관측 발현의 회귀 기울기는 변환식 지수의 직접 검정이 아니다(교란·측정 오차·비선형). 여기서는 크기의 대략적 위치만 기술한다.

# %%
# ==========================================================================
# 4-1. 짝별 기울기 분포
# ==========================================================================
ALPHA <- -1.5 / log(2)
slope_cols <- function(X, Y) {
	Xc <- sweep(X, 2, colMeans(X))
	Yc <- sweep(Y, 2, colMeans(Y))
	colSums(Xc * Yc) / colSums(Xc^2)
}
gmed <- apply(D$E, 2, median)
a3 <- do.call(rbind, lapply(names(A12), function(nm) {
	g <- A12[[nm]]$g
	r <- A12[[nm]]$r
	X <- if (nm == "miRNA") log1p(D$MI) else log1p(D$CG)
	el <- slope_cols(X[, r], D$logE[, g])
	keep <- gmed[g] >= 10
	sig <- keep & A12[[nm]]$q < 0.05 & A12[[nm]]$rho < 0
	rbind(
		data.frame(regulator = nm, pairs = "all (median E >= 10)", n = sum(keep), median_slope = median(el[keep]),
			q25 = quantile(el[keep], 0.25), q75 = quantile(el[keep], 0.75), assumed = ALPHA, frac_steeper = mean(el[keep] <= ALPHA)),
		data.frame(regulator = nm, pairs = "significant negative", n = sum(sig), median_slope = median(el[sig]),
			q25 = quantile(el[sig], 0.25), q75 = quantile(el[sig], 0.75), assumed = ALPHA, frac_steeper = mean(el[sig] <= ALPHA))
	)
}))
tab(a3, "02_A3_slopes.csv", caption = "짝별 기울기 d log(1+E) / d log(1+x)")
# 해석: miRNA 짝의 기울기는 0 근처로 가정(−2.16)과 크게 다르다. 다만 위 이유로 판정은 보류한다.

# %% [markdown]
# ## 5. A4 채널별 설명력
#
# 두 조절자가 모두 연결된 유전자에서, 발현을 u(miRNA 요약)와 v(CpG 요약) 하나로 각각 설명하는 R² 를 비교한다. 1:1 무게가 타당하려면 둘이 비슷해야 한다. 대조: 다른 유전자의 u·v.

# %%
# ==========================================================================
# 5-1. 유전자별 R²
# ==========================================================================
both <- which(rowSums(D$A_mi) > 0 & rowSums(D$A_cg) > 0)
r2 <- function(Xg, Yg) {
	sapply(seq_len(ncol(Xg)), function(j) if (sd(Xg[, j]) > 0) cor(Xg[, j], Yg[, j])^2 else NA)
}
perm <- sample(length(both))
lA <- which(D$y == 0)
a4 <- data.frame(
	summary = c("u (miRNA)", "v (CpG)"),
	n_genes = length(both),
	median_r2 = c(median(r2(PRE$U[, both], D$logE[, both]), na.rm = TRUE), median(r2(PRE$V[, both], D$logE[, both]), na.rm = TRUE)),
	random_median_r2 = c(median(r2(PRE$U[, both[perm]], D$logE[, both]), na.rm = TRUE), median(r2(PRE$V[, both[perm]], D$logE[, both]), na.rm = TRUE)),
	LumA_only_median_r2 = c(median(r2(PRE$U[lA, both], D$logE[lA, both]), na.rm = TRUE), median(r2(PRE$V[lA, both], D$logE[lA, both]), na.rm = TRUE))
)
tab(a4, "02_A4_r2.csv", digits = 4, caption = "유전자별 R² 중앙값")
# 해석: CpG 요약(v)의 주변 설명력이 miRNA 요약(u)보다 크고, u 는 무작위 대조와 비슷하다. 단변량 R² 는 입력 분산·잡음에도 좌우되므로 이것만으로 1:1 무게를 부정할 수는 없다. 무게의 예측적 타당성은 03 의 무게 학습 δ(외부 겹 평가)로 판단한다.

# %% [markdown]
# ## 6. Python 결과와 대조

# %%
# ==========================================================================
# 6-1. 보정 상관 (prelim/07b) 과 R²(prelim/07)
# ==========================================================================
py <- fread(file.path(P$PY, "assump_A1A2_v2.csv"), data.table = FALSE)
cmp <- data.frame(regulator = adj$regulator, R_adj_median = adj$adj_median_rho, Python_adj_median = py$adj_median_rho[match(adj$regulator, py$regulator)],
	R_null_mean = adj$null_mean, Python_null_mean = py$null_mean[match(adj$regulator, py$regulator)])
tab(cmp, "02_vs_python.csv", digits = 4, caption = "보정 상관: R vs Python")
py4 <- fread(file.path(P$PY, "assump_A4_r2.csv"), data.table = FALSE)
print(py4[, c("summary", "median_r2", "random_median_r2", "LumA_only_median_r2")])
# 관측 통계량(보정 상관 중앙값)은 결정적이라 같아야 하고, 무작위 짝·재표집은 난수가 달라 조금 다를 수 있다.

# %% [markdown]
# ## 정리
#
# | 가정 | 핵심 수치 (R) | 판정 |
# |---|---|---|
# | A1 miRNA → 발현 ↓ | 보정 ρ 중앙값 −0.013 [환자 재표집 −0.015, −0.011], 무작위 짝 −0.003 (경험적 p = 0.005). 유의한 음 29% vs 양 23%. Score 와의 순위상관 0.005 | **지지 약함**: 무작위보다 음이지만 크기가 매우 작다 |
# | A2 CpG → 발현 ↓ | 보정 ρ 중앙값 −0.080 [−0.094, −0.072], 무작위 −0.003. 72% 가 음, 유의한 음 54% vs 양 15% | **지지** (관측 연관) |
# | A3 억제 크기 −2.16 | 기울기 중앙값 miRNA −0.011, CpG −0.645 (유의한 음 짝 −1.58) | **판정 보류**: 관측 기울기는 변환식 지수의 직접 검정이 아니다 |
# | A4 1:1 무게 | 유전자별 R² 중앙값 u 0.007 (무작위 0.007), v 0.020 | 주변 연관은 CpG 쪽이 크다. 무게의 타당성은 03 에서 |
#
# - 관측 통계량(보정 상관 중앙값, R²)은 Python 과 소수 넷째 자리까지 같다.
# - 환자 재표집 구간은 Codex 리뷰를 반영해 **표본마다 순위·보정을 다시 계산**했다(Python 은 고정된 잔차를 재표집). 그래도 구간은 거의 같았다.
# - GAIN-BRCA 의 δ 는 miRNA 억제를 CpG 와 같은 무게로 가정했지만, 자료에서 miRNA–표적 연관은 매우 약하다.
