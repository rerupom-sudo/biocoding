# %% [markdown]
# # 03 · 표현 비교 — 사전 지정 가설 H1~H4, A4·A5·A6
#
# ## 핵심 아이디어
# - 분류기를 Elastic-net 하나로 고정하고 **표현만 바꿔** 비교한다. 표현이 성능 차이를 만드는지 분류기와 섞이지 않게 본다.
# - 사전 지정 가설(연구 설계서 v1.0):
#
# | 가설 | 대비 | 묻는 것 |
# |---|---|---|
# | H1 | δ − mRNA | δ 변환이 발현만 쓴 것보다 나은가 |
# | H2 | δ − 섞은 δ | 이득이 있다면 올바른 조절 짝 때문인가 (A5) |
# | H3 | 연결 − mRNA | 조절자 정보 자체가 도움이 되는가 |
# | H4 | δ − 연결 | 곱셈 하나(δ)가 그대로 연결보다 나은가 |
#
# - 추가 점검: A4(miRNA·CpG 무게를 학습한 δ), 조절자 하나만 붙인 연결(mRNA+miRNA, mRNA+CpG), R8 잔차, A6(ADASYN).
#
# ## 표현
#
# | 표현 | 정의 (유전자 = 훈련 겹 분산 상위 2,000, CpG = 분산 상위 2,000) |
# |---|---|
# | R1 mRNA | log(1 + 발현) |
# | R2 miRNA · R3 CpG | 조절자만 |
# | R4 연결 | [mRNA, miRNA 328 전부, CpG 2,000] 이어 붙이기 |
# | R5 δ | log(1 + δ·발현) (정리판 δ) |
# | R5f 고정 δ | 훈련 겹 환자 평균 δ 를 곱함 (환자 간 차이 제거) |
# | R6 섞은 δ | 조절자–프로필 대응을 섞은 δ, 시드 5개 |
# | R7 채널 | [log(1+E), u, v] |
# | R8 잔차 | 발현 − (u, v 로 예측한 부분), 계수는 훈련 겹에서 |
# | R9 무게 학습 δ | δ = w·δ1 + (1−w)·δ2, w 를 내부 겹에서 선택 |
# | mRNA+miRNA · mRNA+CpG | 조절자 하나만 붙인 연결 |
#
# 모든 표현은 훈련 겹 안에서 유전자 선택·표준화를 하고, Elastic-net(다항, α = 0.5, 클래스 균형 가중)의 C 는 내부 3겹 macro-F1 로 고른다(격자 0.01, 0.1, 1).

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
S <- read_splits()
RUN <- FALSE
EN_C <- c(0.01, 0.1, 1)
W_GRID <- c(0, 0.25, 0.5, 0.75, 1)

# %%
# ==========================================================================
# 0-1. 작업 함수: 표현 하나 × 외부 겹 하나. imb = 불균형 처리(class_weight · adasyn · none)
# ==========================================================================
en_fit <- function(Xa, ya, Xb, C, imb) {
	if (imb == "adasyn") {
		ad <- adasyn(Xa, ya, seed = 0)
		return(glmnet_multi(ad$X, ad$y, Xb, C = C, alpha = 0.5, weighted = FALSE))
	}
	glmnet_multi(Xa, ya, Xb, C = C, alpha = 0.5, weighted = imb == "class_weight")
}
rep_job <- function(job) {
	s <- S[[job$k]]
	ws <- if (job$kind == "delta_w") W_GRID else 0.5
	sc <- array(NA_real_, c(length(ws), length(EN_C), 3))
	for (j in 1:3) {
		a <- s$inner[[j]]$a
		b <- s$inner[[j]]$b
		for (wi in seq_along(ws)) {
			rp <- make_rep(job$kind, D, PRE, a, w = ws[wi], shuffle_seed = job$seed)
			Xa <- rep_transform(rp, D, PRE, a)
			Xb <- rep_transform(rp, D, PRE, b)
			for (ci in seq_along(EN_C)) {
				pr <- en_fit(Xa, D$y[a], Xb, EN_C[ci], job$imb)
				sc[wi, ci, j] <- macro_f1(D$y[b], max.col(pr, ties.method = "first") - 1)$macro
			}
		}
	}
	m <- apply(sc, c(1, 2), mean)
	best <- which(round(m, 10) == max(round(m, 10)), arr.ind = TRUE)
	best <- best[order(best[, 2], abs(ws[best[, 1]] - 0.5)), , drop = FALSE][1, ]   # 동점: 작은 C(강한 벌점), 그다음 w 가 0.5 에 가까운 쪽 (Python 과 같음)
	rp <- make_rep(job$kind, D, PRE, s$tr, w = ws[best[1]], shuffle_seed = job$seed)
	pr <- en_fit(rep_transform(rp, D, PRE, s$tr), D$y[s$tr], rep_transform(rp, D, PRE, s$te), EN_C[best[2]], job$imb)
	list(kind = job$kind, seed = job$seed, imb = job$imb, k = job$k, te = s$te, rep = s$rep, prob = pr, w = ws[best[1]], C = EN_C[best[2]],
		n_features = sum(rp$keep))
}

# %% [markdown]
# ## 1. 실행
#
# 작업: 표현 11종(섞은 δ 는 시드 5개) × 15겹 + ADASYN 비교(mRNA·δ × 처리 3종) × 15겹. 8코어에서 약 20분.

# %%
# ==========================================================================
# 1-1. 작업 실행
# ==========================================================================
KINDS <- c("mrna", "mirna", "cpg", "concat", "delta", "delta_fixed", "channels", "residual", "delta_w", "mrna_cpg", "mrna_mirna")
jobs <- list()
for (kind in KINDS) {
	for (k in seq_along(S)) {
		jobs[[length(jobs) + 1]] <- list(id = paste(kind, k, sep = "_"), kind = kind, seed = "1", imb = "class_weight", k = k)
	}
}
for (seed in as.character(1:5)) {
	for (k in seq_along(S)) {
		jobs[[length(jobs) + 1]] <- list(id = paste("delta_shuffled", seed, k, sep = "_"), kind = "delta_shuffled", seed = seed, imb = "class_weight", k = k)
	}
}
for (kind in c("mrna", "delta")) {
	for (imb in c("adasyn", "none")) {
		for (k in seq_along(S)) {
			jobs[[length(jobs) + 1]] <- list(id = paste("imb", kind, imb, k, sep = "_"), kind = kind, seed = "1", imb = imb, k = k)
		}
	}
}
jobs <- jobs[order(-sapply(jobs, function(j) (j$kind == "delta_w") * 5 + (j$imb == "adasyn")))]
res <- run_jobs(jobs, rep_job, "03", cores = 8, RUN = RUN)
key <- sapply(res, function(r) paste(r$kind, r$seed, r$imb, sep = "|"))

# %% [markdown]
# ## 2. 표현별 성능 (Elastic-net 공통)

# %%
# ==========================================================================
# 2-1. 지표 (3반복 평균). 섞은 δ 는 시드 5개의 평균
# ==========================================================================
LAB <- c(mrna = "R1 mRNA", mirna = "R2 miRNA", cpg = "R3 CpG", concat = "R4 연결", delta = "R5 delta", delta_fixed = "R5f 고정 delta",
	delta_shuffled = "R6 섞은 delta (5시드)", channels = "R7 채널", residual = "R8 잔차", delta_w = "R9 무게 학습 delta",
	mrna_cpg = "mRNA + CpG", mrna_mirna = "mRNA + miRNA")
oof <- lapply(split(res, key), function(rr) job_oof(rr, function(r) r$prob))
per <- lapply(oof, eval_oof)
main <- per[grepl("\\|class_weight$", names(per))]
kind_of <- sub("\\|.*", "", names(main))
summ <- do.call(rbind, lapply(unique(kind_of), function(kd) {
	ms <- main[kind_of == kd]
	m <- Reduce(`+`, lapply(ms, function(x) x[, -1])) / length(ms)
	data.frame(representation = LAB[kd], kind = kd, f1_macro_sd = sd(m$f1_macro), t(colMeans(m)), check.names = FALSE)
}))
summ <- summ[order(-summ$f1_macro), ]
tab(summ[, c("representation", "f1_macro", "f1_macro_sd", "accuracy", "auroc_macro", "auprc_macro", "brier", "f1_LumB", "f1_HER2E")],
	"03_rep_metrics.csv", caption = "표현별 Elastic-net 성능 (3반복 평균)")

# %%
# ==========================================================================
# 2-2. 그림: 표현별 macro-F1 (점 = 반복, 섞은 δ 는 시드 × 반복 15점)
# ==========================================================================
LAB_EN <- c(mrna = "R1 mRNA", mirna = "R2 miRNA", cpg = "R3 CpG", concat = "R4 concat", delta = "R5 delta", delta_fixed = "R5f fixed delta",
	delta_shuffled = "R6 shuffled delta (5 seeds)", channels = "R7 channels", residual = "R8 residual", delta_w = "R9 learned-weight delta",
	mrna_cpg = "mRNA + CpG", mrna_mirna = "mRNA + miRNA")      # 그림용 영문 이름
pts <- do.call(rbind, lapply(names(main), function(k) data.frame(rep = unname(LAB_EN[sub("\\|.*", "", k)]), f1 = main[[k]]$f1_macro)))
pts$rep <- factor(pts$rep, levels = rev(LAB_EN[summ$kind]))
p <- ggplot(pts, aes(f1, rep)) +
	geom_point(alpha = 0.6, size = 2, colour = "#0e6b70") +
	stat_summary(fun = mean, geom = "point", shape = 124, size = 6, colour = "#b3362b") +
	labs(x = "Macro-F1 (pooled OOF per repeat; red bar = mean)", y = NULL, title = "Representation comparison (Elastic-net)")
fig(p, "03_rep_f1.png", w = 8, h = 4.5)

# %% [markdown]
# ## 3. 사전 지정 가설 H1~H4
#
# 환자 단위 층화 짝지은 bootstrap 2,000회. 같은 환자 표본을 두 표현·세 반복에 함께 적용한다. 네 가설에 Holm 보정.

# %%
# ==========================================================================
# 3-1. 대비와 95% 구간
# ==========================================================================
cls_pred <- function(o) {
	lapply(split(o, o$`repeat`), function(g) {
		g <- g[order(g$row), ]
		max.col(as.matrix(g[, paste0("p_", CLASSES)]), ties.method = "first") - 1
	})
}
pr <- function(kd) cls_pred(oof[[paste(kd, "1", "class_weight", sep = "|")]])
shuf <- lapply(as.character(1:5), function(seed) cls_pred(oof[[paste("delta_shuffled", seed, "class_weight", sep = "|")]]))
shuf_by_rep <- lapply(1:3, function(r) lapply(shuf, `[[`, r))         # 반복마다 시드 5개 → 점수 평균
H <- list(
	H1 = list("delta - mRNA", pr("delta"), pr("mrna")),
	H2 = list("delta - 섞은 delta", pr("delta"), shuf_by_rep),
	H3 = list("연결 - mRNA", pr("concat"), pr("mrna")),
	H4 = list("delta - 연결", pr("delta"), pr("concat"))
)
ht <- do.call(rbind, lapply(names(H), function(h) data.frame(hypothesis = h, contrast = H[[h]][[1]], t(bootstrap_contrast(D$y, H[[h]][[2]], H[[h]][[3]], n = 2000)))))
ht$p_holm <- p.adjust(ht$p, "holm")
tab(ht, "03_H1_H4.csv", digits = 4, caption = "H1~H4: macro-F1 차이, 95% 구간, Holm p")

p <- ggplot(ht, aes(diff, factor(paste(hypothesis, contrast), levels = rev(paste(hypothesis, contrast))))) +
	geom_vline(xintercept = 0, linetype = 2) +
	geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.2) +
	geom_point(size = 2.5, colour = "#0e6b70") +
	geom_text(aes(label = sprintf("Holm p = %.3f", p_holm)), vjust = -1, size = 3) +
	labs(x = "Difference in macro-F1 (95% paired bootstrap interval)", y = NULL, title = "Pre-specified contrasts H1-H4")
fig(p, "03_H1_H4.png", w = 8, h = 3.6)

# %% [markdown]
# ## 4. A4 무게 학습 δ 와 오믹스 하나만 붙이기

# %%
# ==========================================================================
# 4-1. 무게 학습 δ: 외부 겹마다 고른 w (1 = miRNA 만, 0 = CpG 만)
# ==========================================================================
wsel <- table(factor(sapply(Filter(function(r) r$kind == "delta_w", res), `[[`, "w"), W_GRID))
tab(data.frame(w = names(wsel), folds = as.integer(wsel)), "03_delta_w_choice.csv", caption = "무게 학습 δ: 15겹에서 고른 w")
# 해석: 고른 무게가 한쪽으로 모이지 않으면, 자료가 무게를 정하지 못한다는 뜻이다.

# %% [markdown]
# ## 5. A6 ADASYN
#
# 소수 아형(HER2E)을 합성 표본으로 늘리는 ADASYN 이 클래스 균형 가중이나 아무 처리 없음보다 나은지 본다. ADASYN 은 훈련 겹(내부·외부) 안에서만 쓴다.

# %%
# ==========================================================================
# 5-1. 처리별 macro-F1 · HER2E F1
# ==========================================================================
im <- do.call(rbind, lapply(c("mrna", "delta"), function(kd) {
	do.call(rbind, lapply(c("class_weight", "adasyn", "none"), function(imb) {
		m <- per[[paste(kd, "1", imb, sep = "|")]]
		data.frame(representation = LAB[kd], handling = imb, f1_macro = mean(m$f1_macro), f1_HER2E = mean(m$f1_HER2E), f1_LumB = mean(m$f1_LumB))
	}))
}))
tab(im, "03_A6_adasyn.csv", caption = "불균형 처리 비교 (Elastic-net)")

# %% [markdown]
# ## 6. Python 결과와 대조

# %%
# ==========================================================================
# 6-1. 표현별 macro-F1 (prelim metrics_summary, EN) · H1~H4 (prelim contrasts)
# ==========================================================================
py <- fread(file.path(P$PY, "metrics_summary.csv"), data.table = FALSE)
py <- py[py$model == "EN", c("rep", "f1_macro_mean")]
cmp <- merge(data.frame(kind = summ$kind, representation = summ$representation, R = summ$f1_macro), setNames(py, c("kind", "Python")), by = "kind")
cmp$diff <- cmp$R - cmp$Python
tab(cmp[order(-cmp$R), -1], "03_vs_python.csv", digits = 4, caption = "표현별 macro-F1: R vs Python")
pyh <- fread(file.path(P$PY, "contrasts.csv"), data.table = FALSE)
tab(data.frame(hypothesis = ht$hypothesis, R_diff = ht$diff, Python_diff = pyh$diff_f1_macro, R_holm_p = ht$p_holm, Python_holm_p = pyh$p_holm),
	digits = 4, caption = "H1~H4: R vs Python")
# Python 의 E1 은 내부 겹 시드가 달랐다(2026+k). R 은 모든 노트북이 같은 내부 겹(1000+k)을 쓴다.

# %% [markdown]
# ## 정리
# - **R7 채널 분리가 가장 좋았다**(macro-F1 0.857, Python 0.859). 조절 정보를 곱하지 않고 옆에 놓으면 쓸모가 있다.
# - **δ 의 이득은 검출되지 않았다.** H1(δ − mRNA) +0.000, H2(δ − 섞은 δ) +0.001, 모두 Holm p = 1. GAIN-BRCA 의 가정 A5 를 지지하지 않는다.
# - **H4: δ 는 단순 연결보다 나빴다**(−0.034, Holm p = 0.040). **H3: 연결 − mRNA** 는 +0.034 였지만 R 에서는 Holm 보정 뒤 유의하지 않았다(p = 0.081). Python 은 +0.050(p = 0.002). R 의 연결 표현 성능(0.843)이 Python(0.854)보다 조금 낮아 생긴 차이로, 방향은 같다.
# - **A4 무게 학습 δ**: 15겹이 고른 w 가 0~1 에 고르게 흩어졌다(0: 3, 0.25: 3, 0.5: 2, 0.75: 3, 1: 4). 자료가 miRNA·CpG 무게를 정하지 못한다. 성능도 1:1 δ 와 같다(0.806 vs 0.809).
# - **오믹스 하나만 붙이면** mRNA + miRNA(0.848) > mRNA + CpG(0.820). 가정 점검(02)에서는 CpG 관계가 더 뚜렷했지만, 예측에는 miRNA 가 더 도움이 됐다 → miRNA 는 "표적 억제 경로"보다 "독립된 아형 표지"로 기여하는 것으로 보인다.
# - **A6 ADASYN**: 클래스 가중(0.809)이나 처리 없음(0.813)보다 낫지 않았다(0.790). HER2E F1 도 개선되지 않았다.
# - R 재실행과 Python 의 표현별 macro-F1 차이는 평균 0.004(최대 0.011)이고 순위가 같다.
