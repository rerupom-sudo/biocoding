# %% [markdown]
# # 07 · 종합 — 지표 15개로 본 모형 순위와 최종 그림
#
# ## 핵심 아이디어
# - macro-F1 하나로만 결론 내리지 않고 **분류(macro-F1·균형 정확도·MCC·κ·아형별 F1)**, **판별(AUROC·AUPRC)**, **확률(log loss·Brier·ECE)** 세 묶음으로 본다.
# - 04(분류기 15종, 유전자 2,000)와 05(R7 확장, 유전자 5,000)를 한 표에 모으고, 핵심 모형 쌍은 지표마다 짝지은 bootstrap 으로 비교한다.
# - 마지막에 R 재실행이 Python 결과와 얼마나 같은지 한 표로 정리한다.
#
# | 절 | 내용 |
# |---|---|
# | 1 | 종합 지표표와 순위 |
# | 2 | 핵심 모형 쌍: 지표별 차이 |
# | 3 | 최종 그림 |
# | 4 | R vs Python 일치도 |
# | 5 | 결론 |

# %%
# ==========================================================================
# 0. 환경 설정
# ==========================================================================
invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))
source("R/brca_utils.R")
P <- setup_paths(".")
setup_plot()
D <- readRDS(file.path(P$CACHE, "00_D.rds"))
R4 <- readRDS(file.path(P$CACHE, "04_results.rds"))
R5 <- readRDS(file.path(P$CACHE, "05_results.rds"))

# %% [markdown]
# ## 1. 종합 지표표와 순위
#
# 순위는 지표마다 매긴 뒤 묶음별로 평균한다(높을수록 좋은 지표는 내림차순, log loss·Brier·ECE 는 오름차순).

# %%
# ==========================================================================
# 1-1. 모형 모으기
# ==========================================================================
L5 <- c("XGB|channels" = "R7 · XGBoost (5,000)", "EN|channels" = "R7 · Elastic-net (5,000)", "GL|channels" = "R7 · Group lasso (5,000)",
	"SGL|channels" = "R7 · Sparse group lasso (5,000)", "GAIN" = "GAIN-BRCA (delta + DNN)")
per <- c(setNames(R4$per_B, paste0("중첩 · ", R4$LABEL[names(R4$per_B)])), setNames(R5$per[names(L5)], L5))
M <- do.call(rbind, lapply(names(per), function(k) data.frame(model = k, t(colMeans(per[[k]][, -1])), check.names = FALSE)))
HIGH <- c("f1_macro", "balanced_acc", "accuracy", "mcc", "kappa", "auroc_macro", "auprc_macro", "auprc_HER2E", "f1_LumA", "f1_LumB", "f1_HER2E", "f1_Basal")
LOW <- c("log_loss", "brier", "ece")
rk <- cbind(sapply(HIGH, function(m) rank(-M[[m]])), sapply(LOW, function(m) rank(M[[m]])))
M$rank_class <- rowMeans(rk[, c("f1_macro", "balanced_acc", "mcc", "kappa", "f1_LumB", "f1_HER2E")])
M$rank_discrim <- rowMeans(rk[, c("auroc_macro", "auprc_macro", "auprc_HER2E")])
M$rank_prob <- rowMeans(rk[, LOW])
M$rank_overall <- rowMeans(rk)
M <- M[order(M$rank_overall), ]
tab(M[, c("model", "f1_macro", "balanced_acc", "mcc", "auroc_macro", "auprc_macro", "log_loss", "brier", "ece", "f1_LumB", "f1_HER2E",
	"rank_class", "rank_discrim", "rank_prob", "rank_overall")], "07_all_metrics.csv", caption = "종합 지표와 순위 (3반복 평균, 순위 = 낮을수록 좋음)")

# %%
# ==========================================================================
# 1-2. 그림: 묶음별 순위
# ==========================================================================
top <- head(M, 12)
rl <- reshape(top[, c("model", "rank_class", "rank_discrim", "rank_prob")], direction = "long", varying = c("rank_class", "rank_discrim", "rank_prob"),
	v.names = "rank", timevar = "group", times = c("Classification", "Discrimination", "Probability"), idvar = "model")
rl$model <- factor(rl$model, levels = rev(top$model))
p <- ggplot(rl, aes(rank, model, colour = group)) +
	geom_point(size = 2.6, alpha = 0.85) +
	scale_colour_manual(values = c(Classification = "#0e6b70", Discrimination = "#c07a1a", Probability = "#6b4fa3")) +
	labs(x = "Mean rank within metric group (lower = better)", y = NULL, colour = NULL, title = "Top 12 models by overall rank") +
	theme(legend.position = "bottom")
fig(p, "07_ranks.png", w = 9, h = 5)

# %% [markdown]
# ## 2. 핵심 모형 쌍: 지표별 차이
#
# 환자 단위 층화 짝지은 bootstrap 1,000회. 같은 환자 표본을 두 모형·세 반복에 함께 적용하고, 지표를 반복마다 계산해 평균한다.

# %%
# ==========================================================================
# 2-1. 짝 비교 (R7 확장 모형끼리 + XGBoost vs GAIN-BRCA)
# ==========================================================================
oofs <- c(R5$oof[names(L5)[1:4]], list(GAIN = R5$oof$GAIN))
probs <- lapply(oofs, function(o) lapply(split(o, o$`repeat`), function(g) {
	g <- g[order(g$row), ]
	as.matrix(g[, paste0("p_", CLASSES)])
}))
METS <- c("f1_macro", "mcc", "auroc_macro", "auprc_macro", "log_loss", "brier", "ece")
set.seed(2026)
strata <- lapply(0:3, function(c) which(D$y == c))
IDX <- lapply(1:1000, function(b) unlist(lapply(strata, function(s) s[sample.int(length(s), length(s), replace = TRUE)])))
avg_m <- function(k, idx) {
	rowMeans(sapply(probs[[k]], function(Pr) full_metrics(D$y[idx], Pr[idx, ])[METS]))
}
PAIRS <- list(c("SGL|channels", "GL|channels"), c("SGL|channels", "XGB|channels"), c("GL|channels", "XGB|channels"),
	c("SGL|channels", "EN|channels"), c("EN|channels", "XGB|channels"), c("XGB|channels", "GAIN"))
need <- unique(unlist(PAIRS))
full <- lapply(setNames(need, need), function(k) avg_m(k, seq_along(D$y)))
boot <- run_cached("07_boot", mclapply(setNames(need, need), function(k) sapply(IDX, function(ix) avg_m(k, ix)), mc.cores = 6),
	key = fingerprint(list(probs[need], IDX)))      # OOF·재표집이 바뀌면 다시 계산
pt <- do.call(rbind, lapply(PAIRS, function(pp) {
	d <- boot[[pp[1]]] - boot[[pp[2]]]
	data.frame(pair = paste(L5[pp[1]], "-", L5[pp[2]]), metric = METS, diff = full[[pp[1]]] - full[[pp[2]]],
		lo = apply(d, 1, quantile, 0.025), hi = apply(d, 1, quantile, 0.975))
}))
pt$sig <- pt$lo > 0 | pt$hi < 0
tab(pt, "07_pairs.csv", digits = 4, caption = "지표별 차이 (앞 − 뒤), 95% 구간, sig = 0 미포함")

# %% [markdown]
# ## 3. 최종 그림
#
# 앞 노트북들이 저장한 표(`output/tables/`)에서 다시 그린다(그림 규약: ggplot2, 영문 라벨, 폭 180 mm).

# %%
# ==========================================================================
# 3-1. 네 패널 그림
# ==========================================================================
th <- theme_gray(base_size = 8, base_family = FONT)
h14 <- fread(file.path(P$TAB, "03_H1_H4.csv"), data.table = FALSE)
h14$lab <- paste(h14$hypothesis, c("delta - mRNA", "delta - shuffled delta", "concat - mRNA", "delta - concat"))
pa <- ggplot(h14, aes(diff, factor(lab, rev(lab)))) + geom_vline(xintercept = 0, linetype = 2) +
	geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.2) + geom_point(colour = "#0e6b70", size = 2) +
	labs(x = "Difference in macro-F1 (95% CI)", y = NULL, title = "a. Pre-specified contrasts (Elastic-net)") + th
nb <- fread(file.path(P$TAB, "04_nested_metrics.csv"), data.table = FALSE)
nb$model_en <- c("논문 LR" = "LR (paper)", "논문 KNN (k = 4)" = "KNN (paper)", "논문 RF (100)" = "RF100 (paper)", "논문 DNN" = "DNN (paper)",
	"고전 로지스틱 (PCA 50)" = "Logistic on PCA50", "Ridge" = "Ridge", "Lasso" = "Lasso", "Elastic-net" = "Elastic-net", "SCAD" = "SCAD", "MCP" = "MCP",
	"Bagging" = "Bagging", "랜덤 포레스트 (500)" = "Random forest 500", "AdaBoost" = "AdaBoost", "GBM" = "GBM", "XGBoost" = "XGBoost")[nb$model]
gain_f1 <- M$f1_macro[M$model == "GAIN-BRCA (delta + DNN)"]
pb <- ggplot(nb, aes(f1_macro, factor(model_en, rev(model_en)), colour = family)) + geom_vline(xintercept = gain_f1, linetype = 2, colour = "#b3362b") +
	geom_errorbarh(aes(xmin = f1_macro - f1_macro_sd, xmax = f1_macro + f1_macro_sd), height = 0.2) + geom_point(size = 2) +
	scale_colour_manual(values = c(paper = "#8a96a3", regression = "#3a6f8f", ensemble = "#0e6b70")) +
	labs(x = "Macro-F1 (mean +/- SD; dashed = GAIN-BRCA)", y = NULL, colour = NULL, title = "b. Nested CV, 15 classifiers") + th + theme(legend.position = "bottom")
r7 <- fread(file.path(P$TAB, "05_r7_metrics.csv"), data.table = FALSE)
r7$model_en <- sub("참고: GAIN-BRCA \\(delta \\+ DNN\\)", "GAIN-BRCA (ref)", sub(" · 섞은 연결", " (shuffled links)", r7$model))
pc <- ggplot(r7, aes(f1_macro, factor(model_en, rev(model_en)))) + geom_point(size = 2, colour = ifelse(grepl("shuffled", r7$model_en), "#c07a1a", "#0e6b70")) +
	geom_errorbarh(aes(xmin = f1_macro - f1_macro_sd, xmax = f1_macro + f1_macro_sd), height = 0.2) +
	labs(x = "Macro-F1 (mean +/- SD)", y = NULL, title = "c. R7 channels, 5,000 genes") + th
sg <- fread(file.path(P$TAB, "06_sgl_genes.csv"), data.table = FALSE)
t6 <- do.call(rbind, lapply(CLASSES, function(c) head(sg[sg$cls == c, ], 5)))
hm <- reshape(t6[, c("cls", "gene", "b_expression", "b_miRNA", "b_CpG")], direction = "long", varying = c("b_expression", "b_miRNA", "b_CpG"),
	v.names = "b", timevar = "channel", times = c("Expr", "miRNA", "CpG"), idvar = c("cls", "gene"))
hm$cls <- factor(hm$cls, CLASSES)
hm$channel <- factor(hm$channel, c("Expr", "miRNA", "CpG"))
pd <- ggplot(hm, aes(channel, gene, fill = b)) + geom_tile(colour = "white") +
	scale_fill_gradient2(low = "#2f5d9e", mid = "white", high = "#b3362b", midpoint = 0) + facet_wrap(~cls, scales = "free_y", nrow = 1) +
	labs(x = NULL, y = NULL, fill = "log-odds/SD", title = "d. Sparse group lasso effect sizes (top 5 per subtype)") + th +
	theme(plot.margin = margin(5, 5, 5, 25))
# cowplot 이 글자 폭을 재려고 PostScript 장치를 쓰며 내는 글꼴 경고는 감춘다(그림 결과와 무관)
g <- suppressWarnings(plot_grid(plot_grid(pa, pc, ncol = 1, rel_heights = c(1, 1.2)), pb, nrow = 1, rel_widths = c(1, 1)))
g <- suppressWarnings(plot_grid(g, pd, ncol = 1, rel_heights = c(1.4, 1)))
suppressWarnings(fig(g, "07_main_figure.png", w = 7.6, h = 8.4))

# %% [markdown]
# ## 4. R vs Python 일치도

# %%
# ==========================================================================
# 4-1. 노트북별 대조표 모으기
# ==========================================================================
rd <- function(f) if (file.exists(file.path(P$TAB, f))) fread(file.path(P$TAB, f), data.table = FALSE) else NULL
v4 <- rd("04_vs_python.csv")
v5 <- rd("05_vs_python.csv")
v3 <- rd("03_vs_python.csv")
v1 <- rd("01_metric_check.csv")
tab(data.frame(check = "01 지표 함수 (같은 OOF, 지표 7개)", n_metrics = nrow(v1), max_abs_diff = max(abs(v1$diff))), digits = 8,
	caption = "지표 구현 점검: 같은 예측에서 R 과 Python 지표의 최대 차이")
agree <- data.frame(
	analysis = c("03 표현 12종 (Elastic-net)", "04 분류기 15종 중첩", "05 R7 확장"),
	n_models = c(nrow(v3), nrow(v4), nrow(v5)),
	mean_abs_diff_f1 = c(mean(abs(v3$diff)), mean(abs(v4$f1_macro_diff)), mean(abs(v5$f1_macro_diff))),
	max_abs_diff_f1 = c(max(abs(v3$diff)), max(abs(v4$f1_macro_diff)), max(abs(v5$f1_macro_diff))),
	rank_spearman = c(cor(v3$R, v3$Python, method = "spearman"), cor(v4$f1_macro_R, v4$f1_macro_Python, method = "spearman"),
		cor(v5$f1_macro_R, v5$f1_macro_Python, method = "spearman"))
)
tab(agree, "07_r_vs_python.csv", digits = 4, caption = "모형 재실행의 일치도 (macro-F1, R vs Python)")

# %% [markdown]
# ## 5. 결론
#
# 1. **GAIN-BRCA 의 δ 변환은 이득이 검출되지 않았다.** δ 는 mRNA 단독·섞은 δ 와 같고(H1·H2), 단순 연결보다 나빴다(H4). 같은 조건의 GAIN-BRCA 는 macro-F1 0.785 로 종합 순위가 하위권이다.
# 2. **조절 정보는 곱하지 않고 채널로 나눌 때 쓸모가 있었다.** R7 이 Elastic-net 표현 비교 1위(0.857)이고, 중첩 교차검증에서 가장 자주 선택됐다.
# 3. **예측은 XGBoost.** R7(유전자 5,000) 위의 XGBoost 가 분류·판별·확률 세 묶음 모두 1위다(macro-F1 0.876, AUROC 0.982, Brier 0.138). Elastic-net·SGL·GL 보다 지표 대부분에서 유의하게 낫고, GAIN-BRCA 보다 macro-F1 0.090 높다.
# 4. **해석은 sparse group lasso.** SGL 과 GL 은 macro-F1 이 같지만(+0.0005), SGL 이 AUROC·AUPRC·log loss·Brier 에서 조금 낫고(구간이 0 미포함) 채널을 골라 준다. SHAP 에 없는 방향·odds 비·선택 확률을 준다(06).
# 5. **R 재실행은 Python 결과를 재현했다.** 지표 구현은 같은 예측에서 차이 0, 모형 재실행의 macro-F1 차이는 평균 0.003~0.011 이며 결론이 같다. 차이가 큰 분류기(랜덤 포레스트, SCAD·MCP)는 R 에 같은 구현이 없는 경우다.
#
# **한계**: First, TCGA-BRCA 한 자료의 교차검증이며 외부 검증은 하지 않았다. Second, PAM50 라벨은 발현으로 정해져 LumA/LumB 경계가 불확실하다. Third, 채널 계수는 조절 짝을 섞은 대조와 비슷해 조절 효과로 읽을 근거가 약하다. Finally, 몇몇 분류기는 R 과 Python 의 구현이 달라 같은 모형이 아니다.
