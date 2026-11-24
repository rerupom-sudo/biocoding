# %% [markdown]
# # 01 · GAIN-BRCA 재현 — 공개 코드의 문제점과 같은 조건 재평가
#
# ## 핵심 아이디어
# - GAIN-BRCA 는 조절자(miRNA·CpG)가 많을수록 발현을 고정된 공식으로 누르는 **δ 변환**을 만든 뒤 DNN(300–100–25)으로 아형을 분류한다. 논문은 시험 67명 한 번에서 **정확도 0.92**를 보고했다.
# - 공개 코드를 읽고 R 로 그대로 옮겨 보면, 논문 식과 다르게 동작하는 부분이 여럿 있다(1절).
# - 신경망 학습은 Python 부록(A1)에서 했고, 이 노트북은 저장된 예측을 읽어 **R 의 지표 함수로 다시 계산**한다. Python 값과 같으면 R 지표 함수가 맞다는 점검도 겸한다.
#
# ## 결론 미리 보기
# | 설정 | 정확도 | macro-F1 |
# |---|---|---|
# | 논문 보고 (시험 67명 1회) | 0.92 | — |
# | 공개 코드 그대로 (10겹 × 5반복 = 50겹, 전체 자료로 척도 맞춤) | 평균 0.805, 최고 0.910 | — |
# | 같은 조건 재평가 (논문 설정 DNN, 5겹 × 3반복) | 0.833 | 0.785 |
#
# | 절 | 내용 |
# |---|---|
# | 1 | 공개 코드 δ 함수를 R 로 옮겨 동작 확인 |
# | 2 | 공개 코드의 문제점 정리 |
# | 3 | 공개 코드 그대로 돌린 50겹 정확도 (E0, 역사적 재현) |
# | 4 | 같은 조건 재평가: 지표 15개 |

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

# %% [markdown]
# ## 1. 공개 코드의 δ 함수를 R 로 그대로 옮기기
#
# 공개 코드(`GAIN_BRCA_modules/delta_integration.py`, `int_Delta1`)의 흐름을 줄 단위로 옮긴다.
#
# ```python
# df = pd.DataFrame()                          # 함수 시작에서 한 번만 만든다
# for i in mrna_list:                          # 유전자마다
#     if i in Int1.index:                      # 연결된 miRNA 가 있으면
#         for j in mir_list:
#             mirna_exp = f(miRNA[j]) * mRNA[i]
#             df = pd.concat([df, mirna_exp], axis=1).mean(axis=1)   # ① df 를 비우지 않고 ② 직전 평균과 평균
#     else:
#         df = mRNA[i]                         # 연결이 없으면 발현 그대로 (df 를 덮어씀)
#     delta1 = concat([delta1, df])
# ```
#
# 논문 식은 유전자마다 **독립적으로** "연결 miRNA 의 f 평균 × 발현"이다. 작은 예제로 두 결과를 비교한다.

# %%
# ==========================================================================
# 1-1. 장난감 자료: 유전자 3개(G1: m1 연결, G2: 연결 없음, G3: m2 연결), 환자 2명
# ==========================================================================
mRNA <- rbind(G1 = c(10, 20), G2 = c(100, 200), G3 = c(1000, 2000))
miRNA <- rbind(m1 = c(5, 5), m2 = c(50, 50))
links <- list(G1 = "m1", G3 = c("m2", "m9"))           # m9 는 발현 파일에 없는 이름(원본처럼 건너뛴다)

# 공개 코드 그대로
int_delta1_code <- function(miRNA, mRNA, links) {
	df <- NULL
	out <- list()
	for (g in rownames(mRNA)) {
		if (g %in% names(links)) {
			for (m in links[[g]]) {
				if (!m %in% rownames(miRNA)) {
					next                          # 원본: 발현 파일에 없는 miRNA 는 건너뛰고 df 를 그대로 둔다
				}
				e <- f_paper(miRNA[m, ]) * mRNA[g, ]
				if (is.null(df)) {
					df <- e
				} else {
					df <- (df + e) / 2        # concat 뒤 mean(axis=1): 직전 결과와의 평균
				}
			}
		} else {
			df <- mRNA[g, ]
		}
		out[[g]] <- df
	}
	do.call(rbind, out)
}

# 논문 식 (유전자마다 독립)
int_delta1_paper <- function(miRNA, mRNA, links) {
	t(sapply(rownames(mRNA), function(g) {
		if (!g %in% names(links)) {
			return(mRNA[g, ])
		}
		ok <- intersect(links[[g]], rownames(miRNA))
		colMeans(f_paper(miRNA[ok, , drop = FALSE])) * mRNA[g, ]
	}))
}

toy <- data.frame(
	gene = rownames(mRNA),
	code_patient1 = int_delta1_code(miRNA, mRNA, links)[, 1],
	paper_patient1 = int_delta1_paper(miRNA, mRNA, links)[, 1]
)
tab(toy, caption = "공개 코드 vs 논문 식 (환자 1)", digits = 4)
# 해석: G3 의 값이 다르다. G2 에서 df 가 발현값(100)으로 덮였다가 G3 계산에서 그 값과 평균된다 → 앞 유전자의 값이 다음 유전자로 샌다.

# %%
# ==========================================================================
# 1-2. 조절자가 여러 개일 때: "직전 평균과의 평균"은 산술 평균이 아니다
# ==========================================================================
x <- c(0.9, 0.5, 0.1, 0.1)                     # 연결 조절자 4개의 f 값(예)
rec <- x[1]
for (v in x[-1]) {
	rec <- (rec + v) / 2
}
cat("산술 평균:", mean(x), " · 공개 코드 방식:", rec, "\n")
# 해석: 뒤에 오는 조절자일수록 무게가 커진다(1/2, 1/4, 1/8 …). 순서에 따라 결과가 달라진다.

# %%
# ==========================================================================
# 1-3. 변환 f 의 값: CpG β 에는 0.22~1, miRNA count 에는 거의 0
# ==========================================================================
fv <- data.frame(
	x = c("beta 0", "beta 0.5", "beta 1", "count 10", "count 100", "count 1000"),
	f = f_paper(c(0, 0.5, 1, 10, 100, 1000))
)
tab(fv, digits = 6, caption = "f(x) = (1+x)^(-2.16)")

# %% [markdown]
# ## 2. 공개 코드의 문제점
#
# | # | 문제 | 영향 | 이 연구에서의 처리 |
# |---|---|---|---|
# | 1 | miRNA 이름 대소문자·5p/3p 불일치 → let-7 계열 **7개만 연결** | miRNA 정보가 거의 쓰이지 않음 | 이름 정규화(00): 214개 · 28,089쌍 |
# | 2 | 중간 결과(`df`)를 유전자마다 비우지 않음 | 앞 유전자 값이 다음 유전자로 샘 | 유전자마다 독립 계산 |
# | 3 | 조절자 평균을 "직전 평균과의 평균"으로 계산 | 순서 의존, 뒤 조절자에 큰 무게 | 산술 평균 |
# | 4 | 상호작용 Score 열을 쓰지 않음 | 예측 강도 무시 | 02 에서 보조 분석 |
# | 5 | miRNA **count** 에 f 적용 | δ1 ≈ 0, δ 는 CpG 절반 + 상수 | 01·03 에서 영향 확인 |
# | 6 | MinMax 척도를 **전체 자료**로 맞춤 | 시험 겹 정보 누수 | 훈련 겹 안에서만 표준화 |
# | 7 | 여러 겹 중 **최고 정확도**를 보고 | 낙관적 보고 | 반복별 OOF 평균·SD 보고 |
#
# 이후 노트북의 δ(`PRE$delta`)는 2·3을 고친 "정리판"이다(이름 정규화, 유전자마다 독립, 산술 평균). 5(count 에 f)는 논문 식 그대로 두어 GAIN-BRCA 의 설계 자체를 평가한다.

# %% [markdown]
# ## 3. 공개 코드 그대로 돌린 결과 (E0, 역사적 재현)
#
# 공개 코드 흐름(전체 자료 MinMax, 10겹 × 5반복, DNN)을 그대로 따라 50개 겹의 정확도를 얻었다(Python 부록 A1, `prelim/03_ann.py`). 처음 300개 유전자에서 R 로 옮긴 함수와 원 함수의 최대 차이는 1.5 × 10⁻¹¹ 이었다. **전체 자료로 척도를 맞추는 누수가 있으므로 성능 비교에는 쓰지 않고 "보고값이 어떻게 나왔는가"를 보는 데만 쓴다.**

# %%
# ==========================================================================
# 3-1. 50개 겹 정확도 분포
# ==========================================================================
e0 <- fread(file.path(P$PY, "e0_folds.csv"), data.table = FALSE)
e0s <- data.frame(folds = nrow(e0), mean = mean(e0$accuracy), sd = sd(e0$accuracy), median = median(e0$accuracy),
	max = max(e0$accuracy), min = min(e0$accuracy), frac_ge_0.90 = mean(e0$accuracy >= 0.9))
tab(e0s, "01_e0_summary.csv", caption = "공개 코드 그대로: 50개 겹 정확도")
p <- ggplot(e0, aes(accuracy)) +
	geom_histogram(binwidth = 0.02, fill = "#8a96a3", colour = "white") +
	geom_vline(xintercept = 0.92, colour = "#b3362b", linetype = 2) +
	geom_vline(xintercept = mean(e0$accuracy), colour = "#0e6b70") +
	annotate("text", x = 0.92, y = Inf, label = "reported 0.92", vjust = 1.5, hjust = 1.05, colour = "#b3362b", size = 3.3) +
	annotate("text", x = mean(e0$accuracy), y = Inf, label = sprintf("mean %.3f", mean(e0$accuracy)), vjust = 3, hjust = 1.05, colour = "#0e6b70", size = 3.3) +
	labs(x = "Accuracy (one test fold)", y = "Folds", title = "Public code as released: 10-fold x 5 repeats")
fig(p, "01_e0_folds.png", w = 7, h = 3.5)
# 해석: 50개 겹 중 0.90 이상은 소수다. 보고값 0.92 는 평균이 아니라 가장 좋은 겹에 가깝다.

# %% [markdown]
# ## 4. 같은 조건 재평가
#
# 이후 모든 모형과 같은 조건(공통 분할 5겹 × 3반복, 표준화는 훈련 겹 안에서, 반복마다 669명 OOF 로 지표 계산)으로 GAIN-BRCA 를 다시 쟀다.
#
# - **논문 설정 DNN**: δ(정리판) + DNN 300–100–25, 클래스 가중 없음 (`compare/.../run_dnn.py`) → 주 비교 기준
# - **클래스 가중 DNN**: 같은 구조에 클래스 균형 가중 (`prelim/03_ann.py`, E4)

# %%
# ==========================================================================
# 4-1. 저장된 OOF 예측을 R 의 지표 함수로 계산
# ==========================================================================
gain <- read_py_oof(file.path(P$CMP, "oof_fixed.csv"), function(d) d$representation == "delta" & d$classifier == "DNN")
gain_w <- read_py_oof(file.path(P$PY, "oof_predictions_ann.csv"), function(d) d$rep == "delta" & d$model == "ANN")
dnn_m <- read_py_oof(file.path(P$CMP, "oof_fixed.csv"), function(d) d$representation == "mrna" & d$classifier == "DNN")
dnn_c <- read_py_oof(file.path(P$CMP, "oof_fixed.csv"), function(d) d$representation == "channels" & d$classifier == "DNN")
per <- list(
	"GAIN-BRCA (delta + DNN, 논문 설정)" = eval_oof(gain),
	"delta + DNN, 클래스 가중" = eval_oof(gain_w),
	"mRNA + DNN (논문 설정)" = eval_oof(dnn_m),
	"R7 채널 + DNN (논문 설정)" = eval_oof(dnn_c)
)
summ <- do.call(rbind, lapply(names(per), function(k) summ_metrics(per[[k]], k)))
tab(summ[, c("model", "f1_macro", "accuracy", "balanced_acc", "mcc", "auroc_macro", "auprc_macro", "log_loss", "brier", "ece", "f1_LumB", "f1_HER2E")],
	"01_gain_same_condition.csv", caption = "같은 조건 재평가 (3반복 평균)")
# 해석: 논문 설정 GAIN-BRCA 는 macro-F1 0.785, 정확도 0.833. 같은 DNN 에 δ 대신 mRNA 를 넣어도 비슷하고, R7 채널을 넣으면 오른다.

# %%
# ==========================================================================
# 4-2. 반복별 값 (평균 뒤에 가려진 변동)
# ==========================================================================
rep_tab <- do.call(rbind, lapply(names(per), function(k) data.frame(model = k, per[[k]][, c("repeat", "f1_macro", "accuracy")], check.names = FALSE)))
tab(rep_tab, caption = "반복별 macro-F1·정확도")

# %% [markdown]
# ## 5. Python 결과와 대조 (R 지표 함수 점검)
#
# 같은 OOF 예측에서 R `full_metrics()` 와 Python(scikit-learn) 지표가 같아야 한다.

# %%
# ==========================================================================
# 5-1. Python 요약표와 비교
# ==========================================================================
py <- fread(file.path(P$CMP, "summary_fixed.csv"), data.table = FALSE)
py <- py[py$representation == "delta" & py$classifier == "DNN", ]
cmp <- data.frame(
	metric = c("f1_macro", "accuracy", "auroc_macro", "auprc_macro", "log_loss", "brier", "ece"),
	R = unlist(summ[1, c("f1_macro", "accuracy", "auroc_macro", "auprc_macro", "log_loss", "brier", "ece")]),
	Python = unlist(py[1, paste0(c("f1_macro", "accuracy", "auroc_macro", "auprc_macro", "log_loss", "brier", "ece"), "_mean")])
)
cmp$diff <- cmp$R - cmp$Python
tab(cmp, "01_metric_check.csv", digits = 6, caption = "GAIN-BRCA: R 지표 vs Python 지표")
stopifnot(max(abs(cmp$diff)) < 1e-6)
cat("R 지표 함수가 Python(scikit-learn)과 소수 여섯째 자리까지 같다.\n")

# %% [markdown]
# ## 정리
# - 공개 코드의 δ 함수는 논문 식과 다르게 동작한다(이름 불일치, 누적, 순서 의존 평균). 이 연구는 이를 고친 정리판 δ 로 GAIN-BRCA 를 평가한다.
# - 보고된 0.92 는 공개 코드 50개 겹 중 상위 겹과 비슷하고, 평균은 0.805 다. 이 재현은 전체 자료 척도 맞춤 누수가 있어 비교에 쓰지 않는다.
# - 같은 조건 재평가에서 GAIN-BRCA 는 **macro-F1 0.785, 정확도 0.833**. 이후 모든 비교의 기준선이다.
# - R 지표 함수는 Python(scikit-learn)과 같은 값을 낸다. 이후 노트북의 R 재실행 결과는 이 함수로 계산한다.
