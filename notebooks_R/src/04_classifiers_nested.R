# %% [markdown]
# # 04 · 분류기 15종 중첩 교차검증
#
# ## 핵심 아이디어
# - 논문은 분류기 4종(LR, KNN, RF, DNN)을 비교했다. 여기에 회귀 계열 6종(고전 로지스틱·Ridge·Lasso·Elastic-net·SCAD·MCP)과 앙상블 5종(Bagging·랜덤 포레스트·AdaBoost·GBM·XGBoost)을 더해 15종을 비교한다.
# - **분류기마다 가장 좋은 표현을 같은 자료로 고르면 낙관적**이다. 그래서 표현(R1 mRNA · R4 연결 · R5 δ · R7 채널)과 하이퍼파라미터를 모두 **내부 3겹**에서 고르고, 외부 겹에서 한 번만 평가한다(설계 B, 중첩 교차검증).
# - 같은 계산에서 표현마다 하이퍼파라미터만 고른 결과(설계 A, 표현 고정)도 함께 얻는다.
# - DNN(논문 설정)은 Python 부록 A1 에서 학습했고, 그 OOF 를 읽어 함께 비교한다.
#
# ## R 구현 대응
#
# | 분류기 | Python | R (이 노트북) | 격자 |
# |---|---|---|---|
# | 논문 LR | scikit-learn OvR, L2 C = 1 | glmnet 이진 × 4, λ = 1/(C·n) | — |
# | 논문 KNN | k = 4 | 직접 구현(유클리드, 이웃 비율) | — |
# | 논문 RF | 나무 100 | ranger 확률 숲 100 | — |
# | 논문 DNN | Keras 300–100–25 | (Python 부록 A1 결과) | — |
# | 고전 로지스틱 | PCA 50 + 다항 로지스틱 (벌점 없음, tol 1e-3) | prcomp 50 + L-BFGS 다항 로지스틱 (벌점 없음, 기울기 1e-3 에서 멈춤) | — |
# | Ridge · Lasso · Elastic-net | 다항, 클래스 균형 | glmnet 다항(α = 0 · 1 · 0.5), 가중 | C |
# | SCAD · MCP | skglm OvR, γ = 3.7 | ncvreg 이진 × 4, γ = 3.7 (adaptive rescaling — 대응 구현; 포화로 경로가 멈추면 마지막 λ 사용) | λ/λ_max |
# | Bagging | 나무 300 (모든 특징) | ranger mtry = p, 나무 300, 말단 1 | — |
# | 랜덤 포레스트 | 나무 500, √p, 균형 | ranger 500, √p, 균형, 말단 1 | — |
# | AdaBoost | SAMME, 깊이 2 × 300, 학습률 0.5 | rpart 로 SAMME 직접 구현 | — |
# | GBM | HistGradientBoosting (최소 잎 20) | xgboost hist (깊이 4, 300회, λ = 0, 최소 헤시안 1) — **대응 구현, 같은 모형 아님** | — |
# | XGBoost | 깊이 4, 300회, 0.1, 0.8/0.5 (hist) | xgboost 같은 설정, tree_method = hist | — |
#
# 패키지 구현이 달라 Python 과 소수 둘째~셋째 자리가 다를 수 있다. 분할(외부 15겹, 내부 3겹)은 Python 과 같다.
#
# 구현 차이(Codex 리뷰 반영): ranger 의 클래스 가중은 분할 기준에만 쓰이고(scikit-learn 은 말단 확률에도 반영), GBM 은 HistGB 의 "최소 잎 표본 20" 대신 xgboost 의 헤시안 합 기준을 쓴다. 두 분류기는 Python 과 같은 모형이 아니라 가까운 대응 구현이다.
#
# | 절 | 내용 |
# |---|---|
# | 1 | 실행 (작업 210개, 겹마다 캐시) |
# | 2 | 설계 B 결과: 지표 15개 |
# | 3 | 내부 교차검증이 고른 표현 |
# | 4 | 설계 A: 표현별 성능 (R7 vs δ) |
# | 5 | GAIN-BRCA 대비 bootstrap |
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
S <- read_splits()
RUN <- FALSE
NAMES <- c("AdaBoost", "Bagging", "SCAD", "MCP", "XGBoost", "GBM", "ElasticNet", "Lasso", "Ridge", "RF", "LR_PCA50", "LR_paper", "RF_paper", "KNN_paper")
LABEL <- c(LR_paper = "논문 LR", KNN_paper = "논문 KNN (k = 4)", RF_paper = "논문 RF (100)", DNN = "논문 DNN",
	LR_PCA50 = "고전 로지스틱 (PCA 50)", Ridge = "Ridge", Lasso = "Lasso", ElasticNet = "Elastic-net", SCAD = "SCAD", MCP = "MCP",
	Bagging = "Bagging", RF = "랜덤 포레스트 (500)", AdaBoost = "AdaBoost", GBM = "GBM", XGBoost = "XGBoost")
EN_LAB <- c(LR_paper = "LR (paper)", KNN_paper = "KNN k=4 (paper)", RF_paper = "RF100 (paper)", DNN = "DNN (paper)", LR_PCA50 = "Logistic on PCA50",
	Ridge = "Ridge", Lasso = "Lasso", ElasticNet = "Elastic-net", SCAD = "SCAD", MCP = "MCP", Bagging = "Bagging", RF = "Random forest 500",
	AdaBoost = "AdaBoost", GBM = "GBM", XGBoost = "XGBoost")      # 그림용 영문 이름 (그림 안에서 언어를 섞지 않는다)
FAMILY <- c(LR_paper = "paper", KNN_paper = "paper", RF_paper = "paper", DNN = "paper", LR_PCA50 = "regression", Ridge = "regression",
	Lasso = "regression", ElasticNet = "regression", SCAD = "regression", MCP = "regression", Bagging = "ensemble", RF = "ensemble",
	AdaBoost = "ensemble", GBM = "ensemble", XGBoost = "ensemble")

# %% [markdown]
# ## 1. 실행
#
# 작업 하나 = 분류기 × 외부 겹(14 × 15 = 210개). 작업마다 `cache/04/` 에 저장하므로 중간에 멈춰도 이어서 실행한다. 오래 걸리는 AdaBoost(나무 300개 × 16번 적합)를 먼저 돌린다. 8코어에서 약 3~4시간.

# %%
# ==========================================================================
# 1-1. 작업 실행
# ==========================================================================
jobs <- list()
for (nm in NAMES) {
	for (k in seq_along(S)) {
		jobs[[length(jobs) + 1]] <- list(id = paste0(nm, "_", k), name = nm, k = k)
	}
}
res <- run_jobs(jobs, nested_job, "04", cores = 8, RUN = RUN, version = "r1")
names(res) <- sapply(jobs, `[[`, "id")
tm <- aggregate(minutes ~ name, data = do.call(rbind, lapply(res, function(r) data.frame(name = r$name, minutes = r$minutes))), FUN = sum)
tab(tm[order(-tm$minutes), ], "04_runtime.csv", digits = 1, caption = "분류기별 계산 시간 (분, 15겹 합)")

# %% [markdown]
# ## 2. 설계 B (중첩) 결과
#
# 외부 겹마다 내부 3겹이 고른 (표현, 하이퍼파라미터)로 훈련 겹 전체를 다시 적합해 시험 겹을 예측했다. 반복마다 669명의 OOF 예측을 모아 지표 15개를 계산하고 3반복 평균을 낸다.

# %%
# ==========================================================================
# 2-1. 지표 15개 (분류기 14종 R + DNN Python)
# ==========================================================================
by_name <- split(res, sapply(res, `[[`, "name"))
oof_B <- lapply(by_name, function(rr) job_oof(rr, function(r) r$probs[[r$nested_rep]]))
oof_B$DNN <- read_py_oof(file.path(P$CMP, "oof_nested.csv"), function(d) d$classifier == "DNN")
per_B <- lapply(oof_B, eval_oof)
summ_B <- do.call(rbind, lapply(names(per_B), function(k) {
	m <- per_B[[k]]
	data.frame(model = LABEL[k], family = FAMILY[k], f1_macro_sd = sd(m$f1_macro), summ_metrics(m, k)[, -1], check.names = FALSE)
}))
summ_B <- summ_B[order(-summ_B$f1_macro), ]
cols <- c("model", "family", "f1_macro", "f1_macro_sd", "accuracy", "balanced_acc", "mcc", "auroc_macro", "auprc_macro", "auprc_HER2E", "log_loss", "brier", "ece", "f1_LumB", "f1_HER2E")
tab(summ_B[, cols], "04_nested_metrics.csv", caption = "설계 B: 분류기 15종 (3반복 평균, macro-F1 순)")

# %%
# ==========================================================================
# 2-2. 그림: macro-F1 (점 = 반복) + GAIN-BRCA 기준선
# ==========================================================================
gain <- read_py_oof(file.path(P$CMP, "oof_fixed.csv"), function(d) d$representation == "delta" & d$classifier == "DNN")
gain_f1 <- mean(eval_oof(gain)$f1_macro)
pts <- do.call(rbind, lapply(names(per_B), function(k) data.frame(model = unname(EN_LAB[k]), family = unname(FAMILY[k]), f1 = per_B[[k]]$f1_macro)))
pts$model <- factor(pts$model, levels = rev(EN_LAB[names(LABEL)[match(summ_B$model, LABEL)]]))
p <- ggplot(pts, aes(f1, model, colour = family)) +
	geom_vline(xintercept = gain_f1, linetype = 2, colour = "#b3362b") +
	stat_summary(fun = mean, geom = "point", shape = 124, size = 6, colour = "black") +
	geom_point(size = 2, alpha = 0.7) +
	annotate("text", x = gain_f1, y = 0.6, label = sprintf("GAIN-BRCA %.3f", gain_f1), hjust = -0.05, colour = "#b3362b", size = 3) +
	scale_colour_manual(values = c(paper = "#8a96a3", regression = "#3a6f8f", ensemble = "#0e6b70")) +
	labs(x = "Macro-F1 (pooled OOF per repeat; bar = mean)", y = NULL, colour = NULL, title = "Nested CV: 15 classifiers")
fig(p, "04_nested_f1.png", w = 8, h = 5)
# 해석: XGBoost·GBM·Ridge·Elastic-net·논문 LR·Lasso 가 0.84~0.86 으로 상위에 모이고, 모두 GAIN-BRCA(빨간 점선)보다 높다. 상위끼리의 차이는 5-2 의 탐색적 대비로 본다.

# %% [markdown]
# ## 3. 내부 교차검증이 고른 표현
#
# 표현을 분류기와 함께 안쪽에서 고르게 하면, 어떤 표현이 "자료가 고른" 표현인지 볼 수 있다.

# %%
# ==========================================================================
# 3-1. 분류기별 15겹 중 선택 횟수
# ==========================================================================
selc <- do.call(rbind, lapply(names(by_name), function(k) {
	v <- table(factor(sapply(by_name[[k]], `[[`, "nested_rep"), REPS4))
	data.frame(model = LABEL[k], t(as.matrix(v)), check.names = FALSE)
}))
dsel <- fread(file.path(P$CMP, "nested_selection.csv"), data.table = FALSE)
selc <- rbind(selc, data.frame(model = LABEL["DNN"], t(as.matrix(table(factor(dsel$representation[dsel$classifier == "DNN"], REPS4)))), check.names = FALSE))   # DNN: Python 부록 A1
names(selc) <- c("model", "R1 mRNA", "R4 연결", "R5 delta", "R7 채널")
selc <- selc[order(-selc[["R7 채널"]]), ]
selc_en <- selc
selc_en$model <- EN_LAB[names(LABEL)[match(selc$model, LABEL)]]
names(selc_en) <- c("model", "R1 mRNA", "R4 concat", "R5 delta", "R7 channels")
tab(selc, "04_rep_selection.csv", caption = "내부 교차검증이 고른 표현 (15겹 중 횟수)")
cat("R7 을 절반(8겹) 이상 고른 분류기:", sum(selc[["R7 채널"]] >= 8), "/", nrow(selc), "\n")
cat("δ 를 고른 겹의 합:", sum(selc[["R5 delta"]]), "/", 15 * nrow(selc), "\n")

sl <- reshape(selc_en, direction = "long", varying = names(selc_en)[-1], v.names = "n", timevar = "rep", times = names(selc_en)[-1], idvar = "model")
sl$model <- factor(sl$model, levels = rev(selc_en$model))
p <- ggplot(sl, aes(n, model, fill = rep)) +
	geom_col() +
	scale_fill_manual(values = c("R1 mRNA" = "#8a96a3", "R4 concat" = "#c07a1a", "R5 delta" = "#b3362b", "R7 channels" = "#0e6b70")) +
	labs(x = "Outer folds (of 15)", y = NULL, fill = NULL, title = "Representation chosen by inner CV")
fig(p, "04_rep_selection.png", w = 8, h = 4.5)

# %% [markdown]
# ## 4. 설계 A: 표현을 고정했을 때
#
# 같은 작업에서 표현마다 하이퍼파라미터만 안쪽에서 고른 결과다. 분류기마다 R7 이 R5(δ)보다 나은지 본다.

# %%
# ==========================================================================
# 4-1. 분류기 × 표현 macro-F1
# ==========================================================================
fa <- do.call(rbind, lapply(names(by_name), function(k) {
	v <- sapply(REPS4, function(r) mean(eval_oof(job_oof(by_name[[k]], function(x) x$probs[[r]]))$f1_macro))
	data.frame(model = LABEL[k], t(v), check.names = FALSE)
}))
vd <- sapply(REPS4, function(r) mean(eval_oof(read_py_oof(file.path(P$CMP, "oof_fixed.csv"), function(d) d$representation == r & d$classifier == "DNN"))$f1_macro))
fa <- rbind(fa, data.frame(model = LABEL["DNN"], t(vd), check.names = FALSE))   # DNN: Python 부록 A1 (표현 고정, 하이퍼파라미터 없음)
fa$R7_minus_R5 <- fa$channels - fa$delta
fa <- fa[order(-fa$channels), ]
tab(fa, "04_fixed_by_rep.csv", caption = "설계 A: 표현별 macro-F1 (3반복 평균)")
cat("R7 > R5 인 분류기:", sum(fa$R7_minus_R5 > 0), "/", nrow(fa), "\n")

# %% [markdown]
# ## 5. GAIN-BRCA 대비 (환자 단위 짝지은 bootstrap)

# %%
# ==========================================================================
# 5-1. 설계 B 분류기 15종 − GAIN-BRCA, macro-F1
# ==========================================================================
cls_pred <- function(oof) {
	lapply(split(oof, oof$`repeat`), function(g) {
		g <- g[order(g$row), ]
		max.col(as.matrix(g[, paste0("p_", CLASSES)]), ties.method = "first") - 1
	})
}
y <- D$y
pg <- cls_pred(gain)
# 사전에 정한 15개 대비(분류기 15종 − GAIN-BRCA) 전부에 Holm 보정. 순위로 고른 일부만 보정하면 선택 과정이 빠진다.
allk <- names(sort(sapply(per_B, function(m) mean(m$f1_macro)), decreasing = TRUE))
bt <- do.call(rbind, lapply(allk, function(k) data.frame(model = LABEL[k], t(bootstrap_contrast(y, cls_pred(oof_B[[k]]), pg, n = 2000)))))
bt$p_holm <- p.adjust(bt$p, "holm")
tab(bt, "04_vs_gain.csv", digits = 4, caption = "macro-F1 차이 (분류기 − GAIN-BRCA), 95% 구간, 15개 대비 Holm 보정")

# %%
# ==========================================================================
# 5-2. (탐색적) 1위 분류기 − 2~6위: 상위 분류기끼리 구분되는가
# ==========================================================================
# 순위를 OOF 로 정했으므로 선택 뒤 비교다. 구간은 탐색적으로만 읽는다.
best1 <- allk[allk != "DNN"][1]
pt <- do.call(rbind, lapply(allk[allk != "DNN"][2:6], function(k) data.frame(contrast = paste(LABEL[best1], "-", LABEL[k]),
	t(bootstrap_contrast(y, cls_pred(oof_B[[best1]]), cls_pred(oof_B[[k]]), n = 2000)))))
tab(pt, "04_top_pairwise.csv", digits = 4, caption = "(탐색적) 1위 − 2~6위 macro-F1 차이")

# %% [markdown]
# ## 6. Python 결과와 대조

# %%
# ==========================================================================
# 6-1. 설계 B macro-F1: R vs Python
# ==========================================================================
py <- fread(file.path(P$CMP, "summary_nested.csv"), data.table = FALSE)
py$model <- LABEL[py$classifier]
cmpB <- compare_py(summ_B, py[, c("model", "f1_macro_mean", "auroc_macro_mean", "brier_mean")] |> setNames(c("model", "f1_macro", "auroc_macro", "brier")),
	cols = c("f1_macro", "auroc_macro", "brier"))
cmpB <- cmpB[order(-cmpB$f1_macro_R), ]
tab(cmpB, "04_vs_python.csv", caption = "설계 B: R vs Python")
cat("macro-F1 차이: 평균", round(mean(abs(cmpB$f1_macro_diff)), 4), "· 최대", round(max(abs(cmpB$f1_macro_diff)), 4), "\n")
cat("15종 순위 상관 (Spearman):", round(cor(cmpB$f1_macro_R, cmpB$f1_macro_Python, method = "spearman"), 3), "\n")
top6 <- head(cmpB, 6)
cat("R 상위 6개 중 Python 상위 6개에도 든 분류기:", sum(top6$model %in% head(cmpB$model[order(-cmpB$f1_macro_Python)], 6)), "/ 6\n")

# %%
# ==========================================================================
# 6-2. 07 에 넘길 결과 저장
# ==========================================================================
saveRDS(list(oof_B = oof_B, per_B = per_B, summ_B = summ_B, fa = fa, selc = selc, LABEL = LABEL, FAMILY = FAMILY), file.path(P$CACHE, "04_results.rds"))
cat("저장: cache/04_results.rds\n")

# %% [markdown]
# ## 정리
# - **단순한 모형이 GAIN-BRCA 보다 높았다.** 설계 B 에서 XGBoost 0.864, GBM 0.863, Ridge 0.857, Elastic-net 0.851, 논문 LR 0.847 > GAIN-BRCA 0.785. 15개 대비를 모두 Holm 보정해도 상위 8개 분류기는 GAIN-BRCA 보다 유의하게 높다(+0.048 ~ +0.078).
# - **상위 분류기끼리는 구분되지 않는다.** 1위(XGBoost)와 2~6위의 차이는 +0.001 ~ +0.021 로 모든 구간이 0 을 포함한다(탐색적).
# - **R7 이 가장 자주 선택됐다.** 225개 (분류기 × 겹) 선택 중 R7 이 가장 많고 δ 는 적다. 특히 선형 모형(Ridge 14, 논문 LR 12, Elastic-net 10 /15)이 R7 을 골랐다. 설계 A 에서도 15종 중 10종에서 R7 > R5.
# - **R vs Python**: 15종 macro-F1 차이는 평균 0.011, 상위 6개 중 5개가 같다. 큰 차이는 R 에 같은 구현이 없는 경우다.
#   - 랜덤 포레스트(0.811 vs 0.863): ranger 의 클래스 가중은 분할에만 쓰이고 말단 확률에 반영되지 않아 소수 아형(LumB·HER2E) 확률이 작아진다.
#   - SCAD·MCP(−0.03): ncvreg 의 adaptive rescaling, 포화 시 경로 조기 종료.
#   - 고전 로지스틱은 scikit-learn 과 같은 멈춤 조건(기울기 1e-3)으로 맞추자 0.814 vs 0.818 로 같아졌다.
# - 결론(단순 모형 > GAIN-BRCA, R7 선호, 상위 그룹 비슷)은 두 구현에서 같다.
