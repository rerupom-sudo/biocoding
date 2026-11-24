# %% [markdown]
# # 05 · R7 확장 — XGBoost · group lasso · sparse group lasso
#
# ## 핵심 아이디어
# - 04 에서 R7(채널 분리)이 가장 자주 선택됐다. 여기서는 R7 을 기준으로 **예측 모형(XGBoost)**과 **해석 모형(group lasso · sparse group lasso)**을 비교한다.
# - 유전자 후보를 분산 상위 2,000 → **5,000** 으로 넓혔다. 2,000개에는 PAM50 유전자 47개 중 17개만 들어 있고(ERBB2·MKI67 빠짐), 5,000개에는 38개가 들어 있다.
# - **그룹 = 유전자 하나**의 채널 묶음(발현·miRNA·CpG, 연결 조절자가 없으면 그 채널 없음).
#   - Group lasso: λ Σ_g √p_g ‖w_g‖₂ → 유전자를 고르면 채널을 통째로 쓴다.
#   - Sparse group lasso: λ [τ‖w‖₁ + (1 − τ) Σ_g √p_g ‖w_g‖₂], τ = 0.5 → 고른 유전자 안에서도 채널을 고른다.
#   - 둘 다 아형마다 일대다 로지스틱, 확률을 정규화. λ = 비율 × λ_max, 비율은 0.1~0.005 중 내부 3겹 macro-F1 로 선택.
# - **섞은 연결 대조**(channels_shuffled): 조절자–프로필 대응을 무작위로 바꾼 u, v. 구조(열 수·결측 양상)는 같고 생물학적 짝만 틀리다. 성능이 같으면 이득은 "올바른 조절 관계"가 아니라 "정보를 더 넣은 것"에서 온다.
#
# ## R 구현
# - Python 은 FISTA 를 직접 구현했고, R 은 **sparsegl** 패키지(같은 벌점 정의, `asparse` = τ)를 쓴다. 첫 외부 겹에서 0 아닌 계수가 Python 519개, R 520개로 거의 같았다.
# - Elastic-net 은 glmnet 다항(α = 0.5, C 격자 0.01~10), XGBoost 는 04 와 같은 설정(조정 없음)이다.
#
# | 절 | 내용 |
# |---|---|
# | 1 | 실행 (작업 105개) |
# | 2 | 성능: 지표 15개 |
# | 3 | 대비: 섞은 연결, SGL vs GL, SGL vs XGBoost |
# | 4 | 선택된 벌점과 모형 크기 |
# | 5 | Python 결과와 대조 |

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
PAM50 <- c("ACTR3B", "ANLN", "BAG1", "BCL2", "BIRC5", "BLVRA", "CCNB1", "CCNE1", "CDC20", "CDC6", "CDH3", "CENPF", "CEP55", "CXXC5", "EGFR",
	"ERBB2", "ESR1", "EXO1", "FGFR4", "FOXA1", "FOXC1", "GPR160", "GRB7", "KIF2C", "KRT14", "KRT17", "KRT5", "MAPT", "MDM2", "MELK", "MIA",
	"MKI67", "MLPH", "MMP11", "MYBL2", "MYC", "NAT1", "NDC80", "NUF2", "ORC6", "PGR", "PHGDH", "PTTG1", "RRM2", "SFRP1", "SLC39A6",
	"TMEM45B", "TYMS", "UBE2C", "UBE2T")

# %%
# ==========================================================================
# 0-1. 유전자 후보 2,000 vs 5,000 에 든 PAM50 유전자 (전체 자료 기준, 설명용)
# ==========================================================================
all_rows <- seq_along(D$y)
pam_in <- sapply(c(2000, 5000), function(k) sum(D$genes[top_var(D$logE, all_rows, k)] %in% PAM50))
tab(data.frame(top_genes = c(2000, 5000), pam50_in_set = pam_in, pam50_in_data = sum(PAM50 %in% D$genes)),
	caption = "분산 상위 유전자에 든 PAM50 유전자 수")
cat("2,000 에 빠진 주요 PAM50:", paste(intersect(c("ERBB2", "GRB7", "MKI67", "ESR1", "FOXA1"), setdiff(PAM50, D$genes[top_var(D$logE, all_rows, 2000)])), collapse = ", "), "\n")

# %% [markdown]
# ## 1. 실행
#
# 작업 = 모형(SGL·GL·EN) × 표현(실제·섞은 연결) × 외부 15겹 = 90개 + XGBoost(실제 연결) 15개. XGBoost 작업은 시험 겹의 TreeSHAP 도 함께 계산해 06 에 넘긴다. 8코어에서 약 1시간.

# %%
# ==========================================================================
# 1-1. 작업 실행
# ==========================================================================
jobs <- list()
for (m in c("SGL", "GL", "EN")) {
	for (kind in c("channels", "channels_shuffled")) {
		for (k in seq_along(S)) {
			jobs[[length(jobs) + 1]] <- list(id = paste(m, kind, k, sep = "_"), model = m, kind = kind, k = k)
		}
	}
}
for (k in seq_along(S)) {
	jobs[[length(jobs) + 1]] <- list(id = paste("XGB", "channels", k, sep = "_"), model = "XGB", kind = "channels", k = k)
}
res <- run_jobs(jobs, r7_job, "05", cores = 8, RUN = RUN, version = "r1")
key <- sapply(res, function(r) paste(r$model, r$kind, sep = "|"))

# %% [markdown]
# ## 2. 성능

# %%
# ==========================================================================
# 2-1. 지표 15개 (3반복 평균) — R7 확장 + 참고: GAIN-BRCA
# ==========================================================================
LAB <- c("XGB|channels" = "XGBoost", "EN|channels" = "Elastic-net", "GL|channels" = "Group lasso", "SGL|channels" = "Sparse group lasso",
	"EN|channels_shuffled" = "Elastic-net · 섞은 연결", "GL|channels_shuffled" = "Group lasso · 섞은 연결",
	"SGL|channels_shuffled" = "Sparse group lasso · 섞은 연결")
oof <- lapply(split(res, key), function(rr) job_oof(rr, function(r) r$prob))
per <- lapply(oof, eval_oof)
gain <- read_py_oof(file.path(P$CMP, "oof_fixed.csv"), function(d) d$representation == "delta" & d$classifier == "DNN")
per[["GAIN"]] <- eval_oof(gain)
LAB["GAIN"] <- "참고: GAIN-BRCA (delta + DNN)"
summ <- do.call(rbind, lapply(names(per), function(k) data.frame(model = LAB[k], key = k, f1_macro_sd = sd(per[[k]]$f1_macro), summ_metrics(per[[k]], k)[, -1], check.names = FALSE)))
summ <- summ[order(-summ$f1_macro), ]
cols <- c("model", "f1_macro", "f1_macro_sd", "accuracy", "mcc", "auroc_macro", "auprc_macro", "auprc_HER2E", "log_loss", "brier", "ece", "f1_LumB", "f1_HER2E")
tab(summ[, cols], "05_r7_metrics.csv", caption = "R7 확장 (유전자 5,000): 지표 15개")

# %%
# ==========================================================================
# 2-2. 그림
# ==========================================================================
pts <- do.call(rbind, lapply(names(per), function(k) data.frame(model = unname(LAB[k]), links = ifelse(grepl("shuffled", k), "Shuffled links", "True links"), f1 = per[[k]]$f1_macro)))
pts$base <- sub(" · 섞은 연결", "", pts$model)
pts$base[grepl("GAIN", pts$base)] <- "GAIN-BRCA (ref)"                # 그림은 영문만
lv <- unique(sub(" · 섞은 연결", "", summ$model))
lv[grepl("GAIN", lv)] <- "GAIN-BRCA (ref)"
pts$base <- factor(pts$base, levels = rev(lv))
p <- ggplot(pts, aes(f1, base, colour = links)) +
	geom_point(position = position_dodge(width = 0.5), size = 2.2, alpha = 0.8) +
	scale_colour_manual(values = c("True links" = "#0e6b70", "Shuffled links" = "#c07a1a")) +
	labs(x = "Macro-F1 (pooled OOF per repeat)", y = NULL, colour = NULL, title = "R7 channels, top 5,000 genes") +
	theme(legend.position = "bottom")
fig(p, "05_r7_f1.png", w = 8, h = 4)

# %% [markdown]
# ## 3. 대비 (환자 단위 층화 짝지은 bootstrap 2,000회, Holm)

# %%
# ==========================================================================
# 3-1. macro-F1 차이
# ==========================================================================
cls_pred <- function(o) {
	lapply(split(o, o$`repeat`), function(g) {
		g <- g[order(g$row), ]
		max.col(as.matrix(g[, paste0("p_", CLASSES)]), ties.method = "first") - 1
	})
}
oof[["GAIN"]] <- gain
C <- list(c("SGL|channels", "SGL|channels_shuffled"), c("GL|channels", "GL|channels_shuffled"), c("EN|channels", "EN|channels_shuffled"),
	c("SGL|channels", "GL|channels"), c("SGL|channels", "EN|channels"), c("SGL|channels", "XGB|channels"), c("GL|channels", "XGB|channels"),
	c("XGB|channels", "GAIN"))
ct <- do.call(rbind, lapply(C, function(cc) data.frame(contrast = paste(LAB[cc[1]], "-", LAB[cc[2]]), t(bootstrap_contrast(D$y, cls_pred(oof[[cc[1]]]), cls_pred(oof[[cc[2]]]), n = 2000)))))
ct$p_holm <- p.adjust(ct$p, "holm")
tab(ct, "05_contrasts.csv", digits = 4, caption = "macro-F1 차이와 95% 구간")
# 해석: 세 선형 모형 모두 실제 연결과 섞은 연결이 구분되지 않는다(차이 −0.005 ~ +0.003). SGL 과 GL 도 같다.
#       XGBoost 는 SGL·GL 보다 약 0.05 높고(Holm p = 0.004), GAIN-BRCA 보다 0.09 높다.

# %% [markdown]
# ## 4. 선택된 벌점과 모형 크기

# %%
# ==========================================================================
# 4-1. 외부 15겹의 선택 벌점(중앙값)과 0 아닌 계수 수
# ==========================================================================
lin <- Filter(function(r) r$model != "XGB", res)
sz <- do.call(rbind, lapply(lin, function(r) data.frame(model = r$model, kind = r$kind, k = r$k, best = r$best, nnz = nrow(r$coef),
	genes = length(unique(r$coef$gene)), features = r$n_features)))
agg <- aggregate(cbind(best, nnz, genes, features) ~ model + kind, data = sz, FUN = median)
tab(agg, "05_penalty_size.csv", caption = "선택된 벌점(비율 또는 C)과 모형 크기, 15겹 중앙값")

# %% [markdown]
# ## 5. Python 결과와 대조

# %%
# ==========================================================================
# 5-1. macro-F1·AUROC: R vs Python (prelim/21_glasso_summary)
# ==========================================================================
py <- fread(file.path(P$PY, "glasso", "summary_performance.csv"), data.table = FALSE)
py$key <- sub("XGB\\|channels", "XGB|channels", py$key)
pyk <- data.frame(key = py$key, f1_macro = py$f1_macro_mean, auroc_macro = py$auroc_macro_mean)
rk <- data.frame(key = summ$key, f1_macro = summ$f1_macro, auroc_macro = summ$auroc_macro)
cmp <- compare_py(rk, pyk, key = "key", cols = c("f1_macro", "auroc_macro"))
cmp$model <- LAB[cmp$key]
tab(cmp[, c("model", "f1_macro_R", "f1_macro_Python", "f1_macro_diff", "auroc_macro_R", "auroc_macro_Python", "auroc_macro_diff")], "05_vs_python.csv", digits = 4,
	caption = "R7 확장: R vs Python")

# %%
# ==========================================================================
# 5-2. 06 에 넘길 결과 저장 (계수·SHAP·OOF)
# ==========================================================================
saveRDS(list(res = res, oof = oof, per = per, summ = summ), file.path(P$CACHE, "05_results.rds"))
cat("저장: cache/05_results.rds\n")

# %% [markdown]
# ## 정리
#
# | 모형 (R7, 유전자 5,000) | macro-F1 | AUROC | Brier | 비고 |
# |---|---|---|---|---|
# | XGBoost | **0.876** | **0.982** | **0.138** | 예측 모형 |
# | Elastic-net | 0.845 | 0.963 | 0.203 | |
# | Sparse group lasso | 0.823 | 0.958 | 0.206 | 해석 모형 |
# | Group lasso | 0.823 | 0.955 | 0.213 | |
# | 참고: GAIN-BRCA | 0.785 | 0.949 | 0.259 | |
#
# - **예측은 XGBoost** 가 맡는다. 지표 대부분에서 가장 좋고, SGL·GL 보다 macro-F1 이 약 0.05 높다(Holm p = 0.004).
# - **SGL 과 GL 은 성능이 같다**(차이 +0.0005). 둘을 가르는 것은 해석이며 06 에서 본다.
# - **조절 짝을 섞어도 성능이 같다.** 채널의 이득은 "올바른 조절 관계"보다 miRNA·CpG 정보를 더 넣은 데서 온다.
# - **R 재실행은 Python 과 거의 같다.** macro-F1 차이: SGL +0.001, GL −0.003, XGBoost −0.003. 벌점 선택(SGL·GL 0.02)도 같다. Elastic-net 은 R 이 더 강한 벌점(C = 0.1)을 골라 계수가 적다(Python 은 C = 1, 거의 조밀).
