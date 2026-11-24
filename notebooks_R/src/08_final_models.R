# %% [markdown]
# # 08 · 최종 모형과 가상 환자 — 대시보드 모형 점검
#
# ## 핵심 아이디어
# - 결론 구도는 **예측 = XGBoost, 해석 = sparse group lasso**다(05~07). 대시보드는 이 두 모형과 group lasso 를 **669명 전체로 다시 적합한 최종 모형**으로 계산한다.
# - 이 노트북은 같은 최종 모형을 R 로 적합하고, 대시보드(Python)에 들어 있는 **가상 환자 6명**의 원자료를 그대로 넣어 예측이 같은 방향인지 확인한다.
# - 가상 환자 = 같은 아형 환자 5명 원자료의 평균(경계 사례는 두 아형 각 3명). 실제 환자가 아니다.
#
# | 절 | 내용 |
# |---|---|
# | 1 | 최종 모형 적합 (유전자 5,000, R7 채널) |
# | 2 | 원자료 → 모형 입력 열 계산 |
# | 3 | 가상 환자 예측: R vs 대시보드(Python) |
# | 4 | 최종 SGL 계수 요약과 내보내기 |
# | 5 | 대시보드와의 관계 |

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
R5 <- readRDS(file.path(P$CACHE, "05_results.rds"))
RUN <- FALSE
dir.create(file.path(P$NB, "output", "models"), showWarnings = FALSE)

# %% [markdown]
# ## 1. 최종 모형 적합
#
# - 표현: R7 채널, 유전자 = 669명 전체에서 분산 상위 5,000, 표준화 기준도 전체.
# - XGBoost: 05 와 같은 설정(깊이 4, 300회, 학습률 0.1, 표본 0.8, 특징 0.5, 클래스 균형 가중).
# - SGL·GL: 벌점 = 05 의 외부 15겹이 고른 값의 중앙값.

# %%
# ==========================================================================
# 1-1. 적합
# ==========================================================================
ALL <- seq_along(D$y)
LAM <- sapply(c(SGL = "SGL", GL = "GL"), function(m) median(sapply(Filter(function(r) r$model == m && r$kind == "channels", R5$res), `[[`, "best")))
print(LAM)
FINAL <- run_cached("08_final", {
	rp <- make_rep("channels", D, PRE, ALL, top_genes = 5000)
	cg <- channel_groups(rp)
	X <- rep_transform(rp, D, PRE, ALL)
	set.seed(0)
	bst <- xgb.train(c(list(objective = "multi:softprob", num_class = 4, eval_metric = "mlogloss", nthread = 8), XGB_PAR),
		xgb.DMatrix(X, label = D$y, weight = balanced_w(D$y)), nrounds = 300, verbose = 0)
	grid <- c(0.1, 0.05, 0.02, 0.01, 0.005)
	Xo <- X[, cg$order]
	sgl <- sgl_ovr_path(Xo, D$y, cg$group, grid[grid >= LAM["SGL"]], tau = 0.5)[[as.character(LAM["SGL"])]]
	gl <- sgl_ovr_path(Xo, D$y, cg$group, grid[grid >= LAM["GL"]], tau = 0)[[as.character(LAM["GL"])]]
	list(rp = rp, cg = cg, bst = xgb.save.raw(bst), sgl = sgl, gl = gl)
}, RUN)
# XGBoost 3.1+ cannot read the legacy `binf` format. Keep the original
# RDS intact and use its losslessly converted UBJ sidecar when needed.
if (identical(FINAL$bst[1:4], charToRaw("binf"))) {
	compat <- file.path(P$CACHE, "08_final_xgb.ubj")
	stopifnot(file.exists(compat))
	FINAL$bst <- readBin(compat, "raw", n = file.info(compat)$size)
	cat("기존 XGBoost 모형의 UBJ 호환본 사용 (재학습 없음)\n")
}
bst <- xgb.load.raw(FINAL$bst)
cat("SGL 0 아닌 계수:", sum(FINAL$sgl$W != 0), "· GL:", sum(FINAL$gl$W != 0), "\n")

# %% [markdown]
# ## 2. 원자료 → 모형 입력 열
#
# 새 환자 한 명의 원자료(유전자 count, miRNA count, CpG β)에서 R7 열을 만드는 함수다. 학습 때와 같이 log(1+E), 연결 miRNA log(1+count) 평균, 연결 CpG β 중앙값을 만들고 최종 모형의 평균·SD 로 표준화한다. 없는 값은 학습 자료 평균으로 채운다.

# %%
# ==========================================================================
# 2-1. 함수
# ==========================================================================
raw_to_x <- function(e_cnt, m_cnt, c_beta) {
	rp <- FINAL$rp
	G <- rp$G
	le <- log1p(e_cnt[D$genes[G]])
	le[is.na(le)] <- colMeans(D$logE[, G])[is.na(le)]
	lm <- log1p(m_cnt[D$mirnas])
	lm[is.na(lm)] <- colMeans(log1p(D$MI))[is.na(lm)]
	cb <- c_beta[D$cpgs]
	cb[is.na(cb)] <- colMeans(D$CG)[is.na(cb)]
	u <- as.numeric(row_mean(D$A_mi[G, , drop = FALSE], matrix(lm, 1), 0))
	Acg <- as(D$A_cg[G, , drop = FALSE], "dgCMatrix")
	v <- sapply(seq_along(G), function(j) {
		cg <- which(Acg[j, ] != 0)
		if (length(cg) == 0) 0 else median(cb[cg])
	})
	raw <- c(le, u, v)[rp$keep]
	(raw - rp$mu) / rp$sd
}
# 점검: 실제 환자 3명(출력하지 않음)으로 rep_transform 과 같은지
for (i in c(1, 100, 500)) {
	x1 <- raw_to_x(setNames(D$E[i, ], D$genes), setNames(D$MI[i, ], D$mirnas), setNames(D$CG[i, ], D$cpgs))
	x2 <- rep_transform(FINAL$rp, D, PRE, i)
	stopifnot(max(abs(x1 - x2)) < 1e-8)
}
cat("원자료 → 열 계산이 rep_transform 과 같다.\n")

# %% [markdown]
# ## 3. 가상 환자 예측: R vs 대시보드(Python)
#
# 대시보드 자료(`prelim/results/brca_prelim/dashboard/data.json`)의 가상 환자 원자료를 읽어 R 최종 모형에 넣는다. 두 구현은 풀이기(Python FISTA vs R sparsegl)와 XGBoost 난수가 달라 확률이 조금 다를 수 있다. 예측 아형과 큰 흐름이 같은지 본다.

# %%
# ==========================================================================
# 3-1. 예측 비교
# ==========================================================================
dj <- jsonlite::fromJSON(file.path(P$PY, "dashboard", "data.json"), simplifyVector = TRUE)
cat("대시보드 유전자 목록과 R 최종 유전자 목록 일치:", mean(dj$model$genes %in% D$genes[FINAL$rp$G]), "\n")
vp <- dj$virtual
cmp <- do.call(rbind, lapply(seq_len(nrow(vp)), function(i) {
	e <- setNames(as.numeric(vp$e[[i]]), dj$model$genes)
	m <- setNames(as.numeric(vp$m[[i]]), dj$model$mirnas)
	cc <- setNames(as.numeric(vp$c[[i]]), dj$model$cpgs)
	x <- matrix(raw_to_x(e, m, cc), 1)
	px <- matrix(predict(bst, x), ncol = 4, byrow = TRUE)
	xo <- x[, FINAL$cg$order, drop = FALSE]
	ps <- sgl_predict(FINAL$sgl, xo)
	pg <- sgl_predict(FINAL$gl, xo)
	f <- function(p) CLASSES[which.max(p)]
	data.frame(patient = vp$name[i],
		XGB_R = f(px), XGB_Py = f(vp$ref_xgb[[i]]), XGB_maxp_R = max(px), XGB_maxp_Py = max(vp$ref_xgb[[i]]),
		SGL_R = f(ps), SGL_Py = f(vp$ref_sgl[[i]]), SGL_maxp_R = max(ps), SGL_maxp_Py = max(vp$ref_sgl[[i]]),
		GL_R = f(pg), GL_Py = f(vp$ref_gl[[i]]))
}))
tab(cmp, "08_virtual_r_vs_py.csv", caption = "가상 환자 6명: 예측 아형과 최대 확률 (R vs 대시보드)")
cat("예측 아형 일치: XGBoost", sum(cmp$XGB_R == cmp$XGB_Py), "/ 6 · SGL", sum(cmp$SGL_R == cmp$SGL_Py), "/ 6 · GL", sum(cmp$GL_R == cmp$GL_Py), "/ 6\n")

# %% [markdown]
# ## 4. 최종 SGL 계수 요약과 내보내기

# %%
# ==========================================================================
# 4-1. 아형별 |계수| 상위 8 (최종 SGL)
# ==========================================================================
gene_o <- D$genes[FINAL$rp$G[FINAL$cg$gene]]
chan_o <- CHANNELS[FINAL$cg$channel]
W <- FINAL$sgl$W
nz <- which(W != 0, arr.ind = TRUE)
fc <- data.frame(cls = CLASSES[nz[, 1]], gene = gene_o[nz[, 2]], channel = chan_o[nz[, 2]], coef = W[nz], odds_ratio = exp(W[nz]))
fc <- fc[order(fc$cls, -abs(fc$coef)), ]
fwrite(fc, file.path(P$NB, "output", "models", "08_final_sgl_coef.csv"))
for (c in CLASSES) {
	tab(head(fc[fc$cls == c, ], 8), caption = paste0(c, " · 최종 SGL |계수| 상위 8 (1 SD 당 일대다 하위모형 log-odds 와 odds 비)"))
}
writeBin(FINAL$bst, file.path(P$NB, "output", "models", "08_final_xgb.model"))   # xgboost 원시 모형 (xgb.load 로 다시 읽는다)
cat("내보냄: output/models/08_final_sgl_coef.csv · 08_final_xgb.model (집계 모형만, 개인 자료 없음)\n")

# %% [markdown]
# ## 5. 대시보드와의 관계
#
# - 대시보드(`prelim/24_dashboard_data.py` → `25_dashboard_build.py`)는 Python 최종 모형을 JSON 으로 넣어 브라우저 안에서 계산한다. 이 노트북의 R 최종 모형은 같은 설계를 R 로 다시 적합한 것이다.
# - 두 구현의 예측 아형이 같으면, 대시보드 결과가 특정 구현에 기대지 않는다는 근거가 된다.
#
# ## 정리
# - R 최종 모형(유전자 5,000, 669명 전체)의 유전자 목록은 대시보드와 100% 같다. 벌점은 SGL·GL 모두 0.02 × λ_max.
# - 가상 환자 6명의 예측 아형이 XGBoost·SGL·GL 모두 **6/6 대시보드와 같다.** 확률은 경계 사례(E: LumA/LumB)의 XGBoost 에서 0.96 vs 0.83 으로 가장 많이 달랐다. XGBoost 의 표본·특징 추출 난수가 두 구현에서 다르기 때문이다. SGL 확률은 소수 셋째 자리까지 거의 같다.
# - 최종 SGL 은 HER2E 에서 ERBB2 발현(odds 비 ×1.40), Basal 에서 TFF1 CpG(×1.66)·발현(×0.63) 같은 생물학적으로 알려진 방향을 보인다. 계수는 일대다 하위모형 기준이다.
# - 대시보드 결과가 특정 구현(Python)에 기대지 않는다는 근거로 쓸 수 있다.
