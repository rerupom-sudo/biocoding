#############################################
# brca_utils.R — GAIN-BRCA 확장 연구 R 노트북 공용 함수
# 모든 노트북이 source("../R/brca_utils.R") 로 불러 쓴다. 함수는 이 파일에서만 정의한다.
#
# 구성
#   0. 경로·출력 도우미 (setup_paths, setup_plot, fig, tab, run_cached)
#   1. 자료 읽기 (load_brca, mirna_key, adjacency)
#   2. 조절 정보 변환 (f_paper, row_mean, delta_matrix, channel_matrices, precompute)
#   3. 표현 R1~R9 (make_rep, rep_transform)
#   4. 분할 (read_splits)
#   5. 지표 (macro_f1, full_metrics, eval_oof, bootstrap_contrast)
#   6. 분류기 (fit_predict: 논문 기준 4종 + 회귀 6종 + 앙상블 5종, sparsegl)
#
# 서식: 탭 들여쓰기, 한 줄에 한 문장, 블록마다 무엇을·왜 하는지 주석.
#############################################

suppressWarnings(suppressPackageStartupMessages({
	library(data.table)
	library(Matrix)
	library(ggplot2)
	library(cowplot)
	library(glmnet)
	library(xgboost)
	library(ranger)
	library(rpart)
	library(ncvreg)
	library(sparsegl)
	library(parallel)
}))

CLASSES <- c("LumA", "LumB", "HER2E", "Basal")   # 라벨 코드 0~3 (논문 표 2와 표본 수 393/124/38/114 로 대응 확인)
CHANNELS <- c("expression", "miRNA", "CpG")


#############################################
# 0. 경로·출력 도우미
#############################################

# 프로젝트 경로. 노트북은 notebooks_R/ 에서 실행한다.
setup_paths <- function(nb_dir = ".") {
	nb <- normalizePath(nb_dir)
	root <- dirname(nb)
	P <- list(
		ROOT = root,
		NB = nb,
		DATA = file.path(root, "data", "brca"),
		INPUT = file.path(nb, "input"),
		CACHE = file.path(nb, "cache"),
		TAB = file.path(nb, "output", "tables"),
		FIG = file.path(nb, "output", "figures"),
		PY = file.path(root, "prelim", "results", "brca_prelim"),
		CMP = file.path(root, "compare", "20261028_nested_cv", "claude")
	)
	for (d in c(P$CACHE, P$TAB, P$FIG)) {
		dir.create(d, showWarnings = FALSE, recursive = TRUE)
	}
	P
}

# 그림 글꼴: macOS 는 AppleGothic, 그 밖은 NanumGothic. 지표 그림의 글자는 영문으로 쓴다.
FONT <- if (Sys.info()[["sysname"]] == "Darwin") "AppleGothic" else "NanumGothic"

setup_plot <- function() {
	options(width = 160, scipen = 6, digits = 4)
	options(repr.plot.res = 110)
	theme_set(theme_gray(base_size = 10, base_family = FONT))
	invisible(NULL)
}

# ggplot 그림을 output/figures/ 에 PNG 로 저장하고 노트북에 표시한다.
fig <- function(p, file, w = 9, h = 4.5) {
	path <- file.path(P$FIG, file)
	ggsave(path, p, width = w, height = h, dpi = 150, bg = "white")
	IRdisplay::display_png(file = path)
	invisible(path)
}

# 표를 output/tables/ 에 CSV 로 저장하고, 숫자를 반올림한 HTML 표로 노트북에 표시한다.
tab <- function(df, file = NULL, digits = 3, caption = NULL) {
	df <- as.data.frame(df)
	if (!is.null(file)) {
		fwrite(df, file.path(P$TAB, file))
	}
	show <- df
	for (j in seq_along(show)) {
		if (is.numeric(show[[j]]) && !is.integer(show[[j]])) {
			show[[j]] <- round(show[[j]], digits)
		}
	}
	html <- knitr::kable(show, format = "html", caption = caption, row.names = FALSE)
	IRdisplay::display_html(as.character(html))
	invisible(df)
}

# 오래 걸리는 계산은 cache/<name>.rds 로 저장하고 다시 쓴다. RUN 이 TRUE 면 다시 계산한다.
#   key: 입력의 지문(예: fingerprint(입력 객체)). 저장된 지문과 다르면 다시 계산한다.
fingerprint <- function(x) {
	f <- tempfile()
	saveRDS(x, f)
	unname(tools::md5sum(f))
}
run_cached <- function(name, expr, RUN = FALSE, key = NULL) {
	path <- file.path(P$CACHE, paste0(name, ".rds"))
	if (!RUN && file.exists(path)) {
		old <- readRDS(path)
		if (is.null(key) || identical(attr(old, "cache_key"), key)) {
			cat("[캐시 사용]", basename(path), "\n")
			return(old)
		}
		cat("[입력이 바뀌어 다시 계산]", basename(path), "\n")
	}
	t0 <- Sys.time()
	out <- eval.parent(substitute(expr))
	attr(out, "cache_key") <- key
	saveRDS(out, path)
	cat("[계산 완료]", basename(path), "·", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "분\n")
	out
}


#############################################
# 1. 자료 읽기
#############################################

# miRNA 이름 정규화: 소문자, 끝의 5p/3p 제거.
# 발현 파일은 hsa-mir-1, 상호작용 파일은 hsa-miR-1·hsa-let-7i5p 처럼 달라 그대로 맞추면 7개만 연결된다(공개 코드의 오류).
mirna_key <- function(x) {
	sub("-?[35]p$", "", tolower(x))
}

# 유전자 × 조절자 0/1 희소 행렬
adjacency <- function(gene_col, reg_col, genes, regs) {
	i <- match(gene_col, genes)
	j <- match(reg_col, regs)
	sparseMatrix(i = i, j = j, x = 1, dims = c(length(genes), length(regs)))
}

# Zenodo 15175435 의 CSV 6개를 읽어 환자 × 특징 행렬로 만든다. 환자 순서가 모두 같은지 확인한다.
load_brca <- function(dir) {
	read_mat <- function(f) {
		d <- fread(file.path(dir, f), data.table = FALSE)
		rn <- d[[1]]
		m <- as.matrix(d[, -1])
		rownames(m) <- rn
		m
	}
	mrna <- read_mat("mRNA_NormCount.csv")
	mirna <- read_mat("miRNA_NormCount.csv")
	meth <- read_mat("methyl_NormBeta.csv")
	lab <- fread(file.path(dir, "dependent_variables.csv"), data.table = FALSE)
	pid <- colnames(mrna)
	stopifnot(identical(colnames(mirna), pid), identical(colnames(meth), pid), identical(lab[[1]], pid))

	# 상호작용 표: miRNA 이름을 정규화해 발현 파일의 이름에 붙인다
	mi_map <- fread(file.path(dir, "miRNA_mRNA_interaction.csv"), data.table = FALSE)
	cg_map <- fread(file.path(dir, "CpG_mRNA_interaction.csv"), data.table = FALSE)
	key2mi <- setNames(rownames(mirna), mirna_key(rownames(mirna)))
	mi_map$mirna_expr <- unname(key2mi[mirna_key(mi_map$Mirna)])
	n_raw <- nrow(mi_map)
	mi_map <- mi_map[!is.na(mi_map$mirna_expr) & mi_map$Gene %in% rownames(mrna), ]
	mi_map <- mi_map[!duplicated(mi_map[, c("Gene", "mirna_expr")]), ]
	cg_map <- cg_map[cg_map$Gene %in% rownames(mrna) & cg_map$CpG %in% rownames(meth), ]
	cg_map <- cg_map[!duplicated(cg_map[, c("Gene", "CpG")]), ]

	genes <- rownames(mrna)
	E <- t(mrna)
	list(
		pid = pid,
		genes = genes,
		mirnas = rownames(mirna),
		cpgs = rownames(meth),
		E = E,
		logE = log1p(E),
		MI = t(mirna),
		CG = t(meth),
		y = as.integer(lab$Label),
		mi_map = mi_map,
		cg_map = cg_map,
		n_mi_raw = n_raw,
		A_mi = adjacency(mi_map$Gene, mi_map$mirna_expr, genes, rownames(mirna)),
		A_cg = adjacency(cg_map$Gene, cg_map$CpG, genes, rownames(meth))
	)
}


#############################################
# 2. 조절 정보 변환
#############################################

# 논문·공개 코드의 변환 f(x) = exp(-1.5 log2(1+x)) = (1+x)^(-2.16)
f_paper <- function(x) {
	exp(-1.5 * log2(1 + x))
}

# 유전자별로 연결된 조절자 값의 평균. F: 환자 × 조절자. 연결이 없는 유전자는 empty.
row_mean <- function(A, F, empty) {
	deg <- rowSums(A)
	S <- as.matrix(F %*% t(A))                 # 환자 × 유전자 합
	out <- matrix(empty, nrow(S), ncol(S))
	has <- deg > 0
	out[, has] <- sweep(S[, has, drop = FALSE], 2, deg[has], "/")
	out
}

# δ = (δ1 + δ2)/2, 조절자가 없으면 1. perm_*: 조절자 슬롯에 다른 조절자의 프로필을 넣는 순열(섞은 대조).
delta_matrix <- function(MI, CG, A_mi, A_cg, perm_mi = NULL, perm_cg = NULL) {
	F_mi <- f_paper(MI)
	F_cg <- f_paper(CG)
	if (!is.null(perm_mi)) {
		F_mi <- F_mi[, perm_mi]
	}
	if (!is.null(perm_cg)) {
		F_cg <- F_cg[, perm_cg]
	}
	(row_mean(A_mi, F_mi, 1) + row_mean(A_cg, F_cg, 1)) / 2
}

# R7 채널: u = 연결 miRNA 의 log(1+count) 평균, v = 연결 CpG β 의 중앙값. 연결이 없으면 0.
channel_matrices <- function(MI, CG, A_mi, A_cg) {
	U <- row_mean(A_mi, log1p(MI), 0)
	V <- matrix(0, nrow(CG), nrow(A_cg))
	A <- as(A_cg, "dgCMatrix")
	At <- t(A)                                 # 열 = 유전자, 행 = CpG
	for (g in which(diff(At@p) > 0)) {
		cg <- At@i[(At@p[g] + 1):At@p[g + 1]] + 1
		if (length(cg) == 1) {
			V[, g] <- CG[, cg]
		} else {
			V[, g] <- apply(CG[, cg, drop = FALSE], 1, median)
		}
	}
	list(U = U, V = V)
}

# 라벨과 무관한 환자별 변환을 한 번만 계산한다(학습 단계 없음 → 누수 없음).
#   delta, 섞은 δ(시드 1~5), δ1·δ2(무게 학습용), 채널 u·v, 섞은 채널 u_s·v_s
precompute <- function(D, shuffle_seeds = 1:5) {
	pre <- list()
	pre$delta <- delta_matrix(D$MI, D$CG, D$A_mi, D$A_cg)
	pre$d1 <- row_mean(D$A_mi, f_paper(D$MI), 1)
	pre$d2 <- row_mean(D$A_cg, f_paper(D$CG), 1)
	pre$shuffled <- list()
	# 순열은 Python(numpy default_rng(s))에서 내보낸 것을 쓴다 → Python 과 같은 섞은 대조 (0부터 → 1부터)
	perms <- jsonlite::fromJSON(file.path(P$INPUT, "shuffle_perms.json"))
	for (s in shuffle_seeds) {
		pm <- perms[[as.character(s)]]$mi + 1
		pc <- perms[[as.character(s)]]$cg + 1
		pre$shuffled[[as.character(s)]] <- delta_matrix(D$MI, D$CG, D$A_mi, D$A_cg, pm, pc)
	}
	ch <- channel_matrices(D$MI, D$CG, D$A_mi, D$A_cg)
	pre$U <- ch$U
	pre$V <- ch$V
	p1 <- perms[[as.character(shuffle_seeds[1])]]
	chs <- channel_matrices(D$MI[, p1$mi + 1], D$CG[, p1$cg + 1], D$A_mi, D$A_cg)
	pre$U_s <- chs$U
	pre$V_s <- chs$V
	pre
}


#############################################
# 3. 표현 (R1~R9)
#############################################

# 훈련 행에서 분산 상위 k 개 열 (열 번호를 오름차순으로)
top_var <- function(X, idx, k) {
	v <- colMeans(X[idx, , drop = FALSE]^2) - colMeans(X[idx, , drop = FALSE])^2
	sort(order(-v)[seq_len(min(k, ncol(X)))])
}

# 표현 적합: 훈련 행 idx 로 유전자·CpG 선택, 고정 δ 평균, 잔차 계수, 상수 열, 표준화 기준을 정한다.
#   kind: mrna(R1) mirna(R2) cpg(R3) concat(R4) delta(R5) delta_fixed(R5f) delta_shuffled(R6)
#         channels(R7) residual(R8) delta_w(R9) mrna_cpg mrna_mirna channels_shuffled
make_rep <- function(kind, D, PRE, idx, top_genes = 2000, top_cpg = 2000, w = 0.5, shuffle_seed = "1") {
	rp <- list(kind = kind, w = w, seed = shuffle_seed)
	rp$G <- top_var(D$logE, idx, top_genes)
	rp$C <- top_var(D$CG, idx, top_cpg)
	if (kind == "delta_fixed") {
		rp$dbar <- colMeans(PRE$delta[idx, rp$G, drop = FALSE])
	}
	if (kind == "residual") {
		rp$b <- fit_residual(D, PRE, idx, rp$G)
	}
	X <- rep_raw(rp, D, PRE, idx)
	mu <- colMeans(X)
	sd <- sqrt(pmax(colMeans(X^2) - mu^2, 0))   # 모집단 SD (numpy 기본과 같음)
	rp$keep <- sd > 1e-12
	rp$mu <- mu[rp$keep]
	rp$sd <- sd[rp$keep]
	rp
}

# 표준화한 설계 행렬
rep_transform <- function(rp, D, PRE, idx) {
	X <- rep_raw(rp, D, PRE, idx)[, rp$keep, drop = FALSE]
	sweep(sweep(X, 2, rp$mu, "-"), 2, rp$sd, "/")
}

# 표준화 전 값
rep_raw <- function(rp, D, PRE, idx) {
	G <- rp$G
	logE <- D$logE[idx, G, drop = FALSE]
	k <- rp$kind
	if (k == "mrna") {
		return(logE)
	}
	if (k == "mirna") {
		return(log1p(D$MI[idx, , drop = FALSE]))
	}
	if (k == "cpg") {
		return(D$CG[idx, rp$C, drop = FALSE])
	}
	if (k == "concat") {
		return(cbind(logE, log1p(D$MI[idx, , drop = FALSE]), D$CG[idx, rp$C, drop = FALSE]))
	}
	if (k == "delta") {
		return(log1p(PRE$delta[idx, G, drop = FALSE] * D$E[idx, G, drop = FALSE]))
	}
	if (k == "delta_fixed") {
		return(log1p(sweep(D$E[idx, G, drop = FALSE], 2, rp$dbar, "*")))
	}
	if (k == "delta_shuffled") {
		return(log1p(PRE$shuffled[[rp$seed]][idx, G, drop = FALSE] * D$E[idx, G, drop = FALSE]))
	}
	if (k == "channels") {
		return(cbind(logE, PRE$U[idx, G, drop = FALSE], PRE$V[idx, G, drop = FALSE]))
	}
	if (k == "channels_shuffled") {
		return(cbind(logE, PRE$U_s[idx, G, drop = FALSE], PRE$V_s[idx, G, drop = FALSE]))
	}
	if (k == "delta_w") {
		dw <- rp$w * PRE$d1[idx, G, drop = FALSE] + (1 - rp$w) * PRE$d2[idx, G, drop = FALSE]
		return(log1p(dw * D$E[idx, G, drop = FALSE]))
	}
	if (k == "mrna_cpg") {
		return(cbind(logE, D$CG[idx, rp$C, drop = FALSE]))
	}
	if (k == "mrna_mirna") {
		return(cbind(logE, log1p(D$MI[idx, , drop = FALSE])))
	}
	if (k == "residual") {
		U <- PRE$U[idx, G, drop = FALSE]
		V <- PRE$V[idx, G, drop = FALSE]
		fitted <- sweep(sweep(U, 2, rp$b[2, ], "*") + sweep(V, 2, rp$b[3, ], "*"), 2, rp$b[1, ], "+")
		return(logE - fitted)
	}
	stop("알 수 없는 표현: ", k)
}

# R8 잔차: 유전자마다 logE ~ 1 + u + v 를 훈련 행에서 최소제곱(작은 ridge). 조절자가 없으면 기울기 0.
fit_residual <- function(D, PRE, idx, G) {
	b <- matrix(0, 3, length(G))
	for (j in seq_along(G)) {
		y <- D$logE[idx, G[j]]
		X <- cbind(1, PRE$U[idx, G[j]], PRE$V[idx, G[j]])
		k <- c(1, which(apply(X[, 2:3, drop = FALSE], 2, stats::sd) > 1e-12) + 1)
		Xk <- X[, k, drop = FALSE]
		b[k, j] <- solve(crossprod(Xk) + 1e-6 * diag(length(k)), crossprod(Xk, y))
	}
	b
}


#############################################
# 4. 분할
#############################################

# Python(scikit-learn) 난수로 만든 분할을 그대로 쓴다(input/*_rows.csv, 행 번호 0부터 → R 은 1부터).
#   반환: list(split, repeat, fold, tr, te, inner = list(list(a, b) × 3))
read_splits <- function() {
	o <- fread(file.path(P$INPUT, "splits_outer_rows.csv"))
	ii <- fread(file.path(P$INPUT, "splits_inner_rows.csv"))
	n <- length(D$y)
	lapply(sort(unique(o$split)), function(k) {
		te <- sort(o$row[o$split == k] + 1)
		tr <- setdiff(seq_len(n), te)
		inner <- lapply(0:2, function(j) {
			b <- sort(ii$row[ii$split == k & ii$inner_fold == j] + 1)
			list(a = setdiff(tr, b), b = b)
		})
		list(split = k, rep = o$`repeat`[o$split == k][1], fold = o$fold[o$split == k][1], tr = tr, te = te, inner = inner)
	})
}


#############################################
# 5. 지표
#############################################

# macro-F1 과 아형별 F1. y, pred: 0~3 정수
macro_f1 <- function(y, pred, k = 4) {
	f <- sapply(0:(k - 1), function(c) {
		tp <- sum(pred == c & y == c)
		fp <- sum(pred == c & y != c)
		fn <- sum(pred != c & y == c)
		if (tp == 0) {
			return(0)
		}
		2 * tp / (2 * tp + fp + fn)
	})
	list(macro = mean(f), per = f)
}

# 이진 AUC (Mann–Whitney, 동점은 평균 순위 → scikit-learn 사다리꼴과 같다)
auc_bin <- function(y01, s) {
	r <- rank(s)
	n1 <- sum(y01 == 1)
	n0 <- sum(y01 == 0)
	(sum(r[y01 == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# 평균 정밀도 (scikit-learn average_precision_score 와 같은 계단식 정의, 동점 점수는 한 임계값)
ap_bin <- function(y01, s) {
	o <- order(-s)
	s <- s[o]
	y01 <- y01[o]
	last <- c(which(diff(s) != 0), length(s))   # 서로 다른 임계값의 마지막 위치
	tp <- cumsum(y01)[last]
	fp <- last - tp
	prec <- tp / (tp + fp)
	rec <- tp / sum(y01)
	sum(diff(c(0, rec)) * prec)
}

# 보정 오차: 최대 확률을 10구간으로 나눠 |정답률 − 평균 확신도| 의 가중 평균
ece_score <- function(y, Pr, bins = 10) {
	conf <- apply(Pr, 1, max)
	pred <- max.col(Pr, ties.method = "first") - 1
	e <- 0
	edges <- seq(0, 1, length.out = bins + 1)
	for (b in seq_len(bins)) {
		m <- conf > edges[b] & conf <= edges[b + 1]
		if (any(m)) {
			e <- e + mean(m) * abs(mean(pred[m] == y[m]) - mean(conf[m]))
		}
	}
	e
}

# 다범주 MCC (Gorodkin)
mcc_multi <- function(y, pred, k = 4) {
	C <- table(factor(y, 0:(k - 1)), factor(pred, 0:(k - 1)))
	t <- rowSums(C)
	p <- colSums(C)
	c <- sum(diag(C))
	s <- sum(C)
	den <- sqrt(s^2 - sum(p^2)) * sqrt(s^2 - sum(t^2))
	if (den == 0) {
		return(0)
	}
	(c * s - sum(p * t)) / den
}

# 지표 15개. Pr: 환자 × 4 확률(행 합 1로 정규화한다)
full_metrics <- function(y, Pr) {
	Pr <- Pr / rowSums(Pr)
	pred <- max.col(Pr, ties.method = "first") - 1
	Y <- sapply(0:3, function(c) as.integer(y == c))
	f <- macro_f1(y, pred)
	C <- table(factor(y, 0:3), factor(pred, 0:3))
	recall <- diag(C) / rowSums(C)
	po <- sum(diag(C)) / sum(C)
	pe <- sum(rowSums(C) * colSums(C)) / sum(C)^2
	aps <- sapply(1:4, function(c) ap_bin(Y[, c], Pr[, c]))
	eps <- .Machine$double.eps                    # scikit-learn log_loss 와 같은 절단 (float64 ε)
	Pc <- pmin(pmax(Pr, eps), 1 - eps)
	out <- c(
		f1_macro = f$macro,
		balanced_acc = mean(recall),
		accuracy = mean(pred == y),
		mcc = mcc_multi(y, pred),
		kappa = (po - pe) / (1 - pe),
		auroc_macro = mean(sapply(1:4, function(c) auc_bin(Y[, c], Pr[, c]))),
		auprc_macro = mean(aps),
		auprc_HER2E = aps[3],
		log_loss = -mean(log(Pc[cbind(seq_along(y), y + 1)])),
		brier = mean(rowSums((Pr - Y)^2)),
		ece = ece_score(y, Pr)
	)
	out[paste0("f1_", CLASSES)] <- f$per
	out
}

# OOF 표(patient 행 번호 row, repeat, y_true, p_*)를 반복마다 669명 전체로 모아 지표 계산 → 반복별 표
eval_oof <- function(oof) {
	pc <- paste0("p_", CLASSES)
	do.call(rbind, lapply(split(oof, oof$`repeat`), function(g) {
		g <- g[order(g$row), ]
		data.frame(`repeat` = g$`repeat`[1], t(full_metrics(g$y_true, as.matrix(g[, pc]))), check.names = FALSE)
	}))
}

# 반복별 지표 → 평균·SD 요약 한 줄
summ_metrics <- function(per, label) {
	m <- per[, setdiff(names(per), "repeat")]
	data.frame(model = label, t(colMeans(m)), check.names = FALSE)
}

# 환자 단위 층화 짝지은 bootstrap: 같은 환자 표본을 두 모형·모든 반복에 함께 적용한다.
#   pa, pb: 반복마다 예측 클래스 벡터의 리스트(같은 행 순서). 리스트 안에 여러 개면 점수 평균(섞은 δ 5시드).
#   반환: diff(관측), lo, hi(95%), p(양측)
bootstrap_contrast <- function(y, pa, pb, n = 2000, seed = 2026, stat = function(yy, pp) macro_f1(yy, pp)$macro) {
	set.seed(seed)
	strata <- lapply(0:3, function(c) which(y == c))
	score <- function(pr, idx) {
		mean(sapply(pr, function(r) {
			if (is.list(r)) {
				return(mean(sapply(r, function(x) stat(y[idx], x[idx]))))
			}
			stat(y[idx], r[idx])
		}))
	}
	full <- seq_along(y)
	obs <- score(pa, full) - score(pb, full)
	d <- numeric(n)
	for (b in seq_len(n)) {
		idx <- unlist(lapply(strata, function(s) s[sample.int(length(s), length(s), replace = TRUE)]))
		d[b] <- score(pa, idx) - score(pb, idx)
	}
	p <- min(1, 2 * min(mean(d <= 0), mean(d >= 0)))
	c(diff = obs, lo = unname(quantile(d, 0.025)), hi = unname(quantile(d, 0.975)), p = max(p, 1 / (n + 1)))
}


#############################################
# 6. 분류기
#############################################

# 클래스 균형 가중치 (scikit-learn "balanced": n / (K × n_c)), 합 = n
balanced_w <- function(y) {
	tb <- table(factor(y, 0:3))
	as.numeric(length(y) / (4 * tb[as.character(y)]))
}

# 행 정규화
row_norm <- function(P) {
	P / rowSums(P)
}

# 다항 로지스틱 + 벌점 (glmnet). scikit-learn 의 C 는 glmnet 의 λ = 1/(C·n) 에 대응한다.
glmnet_multi <- function(Xa, ya, Xb, C, alpha, weighted = TRUE) {
	lam <- 1 / (C * nrow(Xa))
	path <- lam * c(100, 30, 10, 3, 1)               # 따뜻한 시작용 경로, 마지막 값을 쓴다
	w <- if (weighted) balanced_w(ya) else rep(1, length(ya))
	m <- glmnet(Xa, factor(ya, 0:3), family = "multinomial", alpha = alpha, lambda = path,
		weights = w, standardize = FALSE, thresh = 1e-7, maxit = 1e6)
	p <- predict(m, Xb, s = lam, type = "response")
	matrix(p, nrow(Xb), 4)
}

# 일대다(OvR) 이진 로지스틱 + L2 (논문 LR: scikit-learn 기본 C = 1, 가중치 없음)
glmnet_ovr_l2 <- function(Xa, ya, Xb, C = 1) {
	lam <- 1 / (C * nrow(Xa))
	P <- sapply(0:3, function(c) {
		m <- glmnet(Xa, as.integer(ya == c), family = "binomial", alpha = 0, lambda = lam * c(100, 30, 10, 3, 1),
			standardize = FALSE, thresh = 1e-7, maxit = 1e6)
		as.numeric(predict(m, Xb, s = lam, type = "response"))
	})
	row_norm(matrix(P, nrow(Xb), 4))
}

# SCAD·MCP 일대다 (ncvreg). λ = 비율 × λ_max (ncvreg 가 계산한 경로의 첫 값)
#   ncvreg 는 로지스틱에서 adaptive rescaling 을 써 γ 의 의미가 skglm(원 계수에 벌점)과 다르다 → 같은 모형이 아닌 대응 구현.
ncv_ovr <- function(Xa, ya, Xb, penalty, ratio, gamma = 3.7) {
	P <- sapply(0:3, function(c) {
		yy <- as.integer(ya == c)
		lmax <- ncvreg(Xa, yy, family = "binomial", penalty = penalty, gamma = gamma, nlambda = 2)$lambda[1]
		path <- lmax * exp(seq(0, log(ratio), length.out = 6))      # λ_max 에서 비율 × λ_max 까지 따뜻한 시작
		m <- ncvreg(Xa, yy, family = "binomial", penalty = penalty, gamma = gamma, lambda = path, max.iter = 1e4, warn = FALSE)
		# 예측은 경로에 실제로 있는 λ 값으로 한다(부동소수점 차이로 범위 밖 오류가 나지 않게).
		# ncvreg 는 이탈도가 0 에 가까워지면(포화, 소수 아형에서 생김) 경로를 일찍 멈춘다 → 그때는 마지막으로 적합된 λ 를 쓴다.
		target <- lmax * ratio
		lam_use <- if (min(m$lambda) <= target * (1 + 1e-8)) m$lambda[which.min(abs(m$lambda - target))] else min(m$lambda)
		as.numeric(predict(m, Xb, type = "response", lambda = lam_use))
	})
	row_norm(matrix(P, nrow(Xb), 4))
}

# 주성분 50개 위 다항 로지스틱(벌점 없음, 클래스 균형 가중)
pca_logit <- function(Xa, ya, Xb) {
	pc <- prcomp(Xa, center = TRUE, scale. = FALSE, rank. = min(50, ncol(Xa), nrow(Xa) - 1))
	Za <- pc$x
	Zb <- sweep(Xb, 2, pc$center) %*% pc$rotation         # 열 이름에 기대지 않고 직접 투영
	colnames(Za) <- colnames(Zb) <- paste0("PC", seq_len(ncol(Za)))
	# scikit-learn LogisticRegression(penalty=None, tol=1e-3, lbfgs) 과 같이: 벌점 없음, 기울기 1e-3 에서 멈춤.
	# 특징이 분리 가능하면 끝까지 수렴한 해는 확률이 극단으로 가므로, 멈춤 조건이 사실상 규제 역할을 한다.
	m <- lbfgs_logit(Za, ya, C = 1, w = balanced_w(ya), K = 4, penalty = FALSE, pgtol = 1e-3)
	lbfgs_predict(m, Zb)
}

# k 최근접 이웃 확률(이웃 k 개 중 클래스 비율, 유클리드 거리)
knn_prob <- function(Xa, ya, Xb, k = 4) {
	d2 <- outer(rowSums(Xb^2), rowSums(Xa^2), "+") - 2 * Xb %*% t(Xa)
	t(apply(d2, 1, function(r) {
		nb <- ya[order(r)[1:k]]
		tabulate(nb + 1, 4) / k
	}))
}

# 랜덤 포레스트·배깅 (ranger 확률 숲). mtry = NULL 이면 √p
ranger_prob <- function(Xa, ya, Xb, trees, mtry = NULL, balanced = FALSE, seed = 1) {
	df <- data.frame(y = factor(ya, 0:3), Xa, check.names = FALSE)
	colnames(df) <- c("y", paste0("x", seq_len(ncol(Xa))))
	cw <- if (balanced) as.numeric(length(ya) / (4 * table(factor(ya, 0:3)))) else NULL
	# class.weights 는 분할 기준에만 쓰인다(scikit-learn 은 말단 확률에도 반영) → 구현 차이로 문서화
	m <- ranger(y ~ ., data = df, num.trees = trees, mtry = mtry, probability = TRUE, class.weights = cw,
		min.node.size = 1, num.threads = 1, seed = seed, verbose = FALSE)
	nd <- data.frame(Xb)
	colnames(nd) <- paste0("x", seq_len(ncol(Xb)))
	p <- predict(m, nd)$predictions
	p[, as.character(0:3), drop = FALSE]
}

# XGBoost 다범주. weighted = TRUE 면 클래스 균형 표본 가중
xgb_prob <- function(Xa, ya, Xb, params, nrounds, weighted = TRUE) {
	w <- if (weighted) balanced_w(ya) else rep(1, length(ya))
	dtr <- xgb.DMatrix(Xa, label = ya, weight = w)
	p <- c(list(objective = "multi:softprob", num_class = 4, eval_metric = "mlogloss", nthread = 1), params)
	set.seed(1)                                   # R xgboost 1.7 은 R 난수로 표본·특징을 뽑는다 → 적합마다 고정
	m <- xgb.train(p, dtr, nrounds = nrounds, verbose = 0)
	matrix(predict(m, Xb), ncol = 4, byrow = TRUE)
}

# AdaBoost SAMME (scikit-learn AdaBoostClassifier 와 같은 갱신식): 깊이 2 나무 300개, 학습률 0.5
adaboost_samme <- function(Xa, ya, Xb, n_est = 300, lr = 0.5, depth = 2) {
	K <- 4
	w <- balanced_w(ya)
	w <- w / sum(w)
	df <- data.frame(y = factor(ya, 0:3), Xa)
	nd <- data.frame(Xb)
	colnames(nd) <- colnames(df)[-1]
	ctl <- rpart.control(maxdepth = depth, cp = 0, minsplit = 2, minbucket = 1, xval = 0,
		maxcompete = 0, maxsurrogate = 0, usesurrogate = 0)
	dec <- matrix(0, nrow(Xb), K)
	tot <- 0
	for (m in seq_len(n_est)) {
		fit <- rpart(y ~ ., data = df, weights = w, method = "class", control = ctl)
		pa <- as.integer(as.character(predict(fit, df, type = "class")))
		wrong <- pa != ya
		err <- sum(w[wrong]) / sum(w)
		pb <- as.integer(as.character(predict(fit, nd, type = "class")))
		if (err <= 0) {
			# scikit-learn: 완벽한 나무는 가중치 1 로 넣고 멈춘다
			dec[cbind(seq_along(pb), pb + 1)] <- dec[cbind(seq_along(pb), pb + 1)] + 1
			tot <- tot + 1
			break
		}
		if (err >= 1 - 1 / K) {
			break
		}
		alpha <- lr * (log((1 - err) / err) + log(K - 1))
		w <- w * exp(alpha * wrong)
		w <- w / sum(w)
		dec[cbind(seq_along(pb), pb + 1)] <- dec[cbind(seq_along(pb), pb + 1)] + alpha
		tot <- tot + alpha
	}
	stopifnot(tot > 0)
	# scikit-learn SAMME: 투표 비율 v → decision (K·v − 1)/(K − 1) → 다시 /(K − 1) 뒤 softmax
	v <- dec / tot
	d <- (K * v - 1) / (K - 1) / (K - 1)
	e <- exp(d - apply(d, 1, max))
	e / rowSums(e)
}

# 분류기 이름 → (격자, 적합·예측 함수). 격자 원소 하나 = 하이퍼파라미터 한 조합.
# Python xgboost 3.2 의 기본(auto → hist)과 맞춘다. R xgboost 1.7 의 auto 는 이 규모에서 exact 를 쓴다.
XGB_PAR <- list(max_depth = 4, eta = 0.1, subsample = 0.8, colsample_bytree = 0.5, tree_method = "hist")
CLF <- list(
	LR_paper = list(grid = list(list()), f = function(p, Xa, ya, Xb) row_norm(sapply(0:3, function(c) lbfgs_predict(lbfgs_logit(Xa, ya == c, C = 1, K = 2), Xb)))),
	KNN_paper = list(grid = list(list()), f = function(p, Xa, ya, Xb) knn_prob(Xa, ya, Xb, k = 4)),
	RF_paper = list(grid = list(list()), f = function(p, Xa, ya, Xb) ranger_prob(Xa, ya, Xb, trees = 100)),
	LR_PCA50 = list(grid = list(list()), f = function(p, Xa, ya, Xb) pca_logit(Xa, ya, Xb)),
	Ridge = list(grid = lapply(c(0.001, 0.01, 0.1, 1), function(C) list(C = C)),
		f = function(p, Xa, ya, Xb) lbfgs_predict(lbfgs_logit(Xa, ya, C = p$C, w = balanced_w(ya), K = 4), Xb)),
	Lasso = list(grid = lapply(c(0.01, 0.1, 1, 10, 100), function(C) list(C = C)),
		f = function(p, Xa, ya, Xb) glmnet_multi(Xa, ya, Xb, C = p$C, alpha = 1)),
	ElasticNet = list(grid = lapply(c(0.01, 0.1, 1, 10, 100), function(C) list(C = C)),
		f = function(p, Xa, ya, Xb) glmnet_multi(Xa, ya, Xb, C = p$C, alpha = 0.5)),
	SCAD = list(grid = lapply(c(0.5, 0.2, 0.1, 0.05), function(r) list(r = r)),
		f = function(p, Xa, ya, Xb) ncv_ovr(Xa, ya, Xb, "SCAD", p$r)),
	MCP = list(grid = lapply(c(0.5, 0.2, 0.1, 0.05), function(r) list(r = r)),
		f = function(p, Xa, ya, Xb) ncv_ovr(Xa, ya, Xb, "MCP", p$r)),
	Bagging = list(grid = list(list()), f = function(p, Xa, ya, Xb) ranger_prob(Xa, ya, Xb, trees = 300, mtry = ncol(Xa), balanced = TRUE)),
	RF = list(grid = list(list()), f = function(p, Xa, ya, Xb) ranger_prob(Xa, ya, Xb, trees = 500, balanced = TRUE)),
	AdaBoost = list(grid = list(list()), f = function(p, Xa, ya, Xb) adaboost_samme(Xa, ya, Xb)),
	GBM = list(grid = list(list()), f = function(p, Xa, ya, Xb) xgb_prob(Xa, ya, Xb,
		list(max_depth = 4, eta = 0.1, tree_method = "hist", lambda = 0, min_child_weight = 1), 300)),   # HistGB 대응 구현(같은 모형 아님)
	XGBoost = list(grid = list(list()), f = function(p, Xa, ya, Xb) xgb_prob(Xa, ya, Xb, XGB_PAR, 300))
)

# 희소 그룹 벌점 일대다 (sparsegl). tau = L1 몫 (sparse group lasso 0.5, group lasso 0).
#   group: 열마다 유전자 번호. ratios: λ = 비율 × λ_max (클래스마다). 반환: 비율별 list(W 4×p, b 4)
sgl_ovr_path <- function(Xa, ya, group, ratios, tau) {
	ratios <- sort(ratios, decreasing = TRUE)
	out <- lapply(ratios, function(r) list(W = matrix(0, 4, ncol(Xa)), b = numeric(4)))
	names(out) <- as.character(ratios)
	for (c in 0:3) {
		yy <- as.integer(ya == c)
		# λ_max: sparsegl 경로의 두 번째 값(첫 값은 glmnet 처럼 경로 앞에 덧붙인 외삽값)
		lmax <- sparsegl(Xa, yy, group = group, family = "binomial", asparse = tau, standardize = FALSE, nlambda = 3)$lambda[2]
		want <- lmax * unique(c(1, ratios))
		m <- sparsegl(Xa, yy, group = group, family = "binomial", asparse = tau, standardize = FALSE,
			lambda = want, eps = 1e-8)
		# 경로가 요청한 마지막 λ 까지 계산됐는지 확인 (중간에 멈추면 큰 λ 의 결과를 잘못 쓰게 된다)
		if (m$jerr != 0 || length(m$lambda) != length(want) || max(abs(m$lambda - want)) > 1e-10 * lmax) {
			stop("sparsegl 경로 미도달: 클래스 ", c, ", jerr ", m$jerr, ", 계산된 λ ", length(m$lambda), "/", length(want))
		}
		B <- as.matrix(coef(m))
		for (r in ratios) {
			j <- which.min(abs(m$lambda - lmax * r))
			out[[as.character(r)]]$W[c + 1, ] <- B[-1, j]
			out[[as.character(r)]]$b[c + 1] <- B[1, j]
		}
	}
	out
}

sgl_predict <- function(fit, Xb) {
	Z <- Xb %*% t(fit$W) + matrix(fit$b, nrow(Xb), 4, byrow = TRUE)
	row_norm(1 / (1 + exp(-Z)))
}

# 유전자 단위 그룹 정보: 표현 열 → (유전자 위치, 채널). 열을 유전자 순으로 정렬한 순서와 그룹 번호를 준다.
channel_groups <- function(rp) {
	nG <- length(rp$G)
	kept <- which(rp$keep)
	gene_loc <- (kept - 1) %% nG + 1
	ch <- (kept - 1) %/% nG + 1
	ord <- order(gene_loc, ch)
	g <- gene_loc[ord]
	list(order = ord, group = match(g, unique(g)), gene = g, channel = ch[ord])
}

# ADASYN (He et al. 2008; imbalanced-learn 과 같은 절차, 이웃 5개).
#   차이: 다른 아형 이웃이 전혀 없으면 imbalanced-learn 은 오류를 내지만 여기서는 균등 합성으로 넘어간다(이 자료에서는 생기지 않음).
#   다수 아형을 뺀 아형마다 (다수 아형 수 − 그 아형 수)개를 만든다. 어려운 표본(이웃에 다른 아형이 많은)일수록 많이 만든다.
#   훈련 겹 안에서만 쓴다. seed 로 재현.
adasyn <- function(X, y, k = 5, seed = 0) {
	set.seed(seed)
	tb <- table(y)
	major <- as.integer(names(tb)[which.max(tb)])
	d2 <- outer(rowSums(X^2), rowSums(X^2), "+") - 2 * X %*% t(X)
	diag(d2) <- Inf
	newX <- list()
	newy <- c()
	for (c in setdiff(as.integer(names(tb)), major)) {
		ic <- which(y == c)
		G <- max(tb) - length(ic)
		if (G <= 0) {
			next
		}
		r <- sapply(ic, function(i) mean(y[order(d2[i, ])[1:k]] != c))
		if (sum(r) == 0) {
			r <- rep(1, length(ic))
		}
		g <- round(r / sum(r) * G)
		for (t in seq_along(ic)) {
			if (g[t] == 0) {
				next
			}
			i <- ic[t]
			nb <- ic[order(d2[i, ic])[1:min(k, length(ic) - 1)]]
			j <- nb[sample.int(length(nb), g[t], replace = TRUE)]
			lam <- runif(g[t])
			newX[[length(newX) + 1]] <- X[rep(i, g[t]), , drop = FALSE] + lam * (X[j, , drop = FALSE] - X[rep(i, g[t]), , drop = FALSE])
			newy <- c(newy, rep(c, g[t]))
		}
	}
	list(X = rbind(X, do.call(rbind, newX)), y = c(y, newy))
}

# Python 결과와 R 결과를 나란히 놓는 표 (같은 이름의 지표)
compare_py <- function(r, py, key = "model", cols = c("f1_macro")) {
	m <- merge(r[, c(key, cols)], py[, c(key, cols)], by = key, suffixes = c("_R", "_Python"))
	for (cc in cols) {
		m[[paste0(cc, "_diff")]] <- m[[paste0(cc, "_R")]] - m[[paste0(cc, "_Python")]]
	}
	m
}

# Python OOF 예측 파일을 읽어 환자 ID 를 행 번호로 바꾼다(ID 열은 버린다). keep: 행 선택 함수
read_py_oof <- function(path, keep = function(d) rep(TRUE, nrow(d))) {
	d <- fread(path, data.table = FALSE)
	d <- d[keep(d), ]
	d$row <- match(d$patient, D$pid)
	stopifnot(!anyNA(d$row))
	d$patient <- NULL
	d
}


#############################################
# 7. 작업 실행 (외부 겹 단위 병렬, 작업마다 캐시 → 중단 뒤 이어서 실행)
#############################################

# jobs: list of list(id = "이름", ...). fun(job) → 결과. cache/<dir>/<id>.rds 가 있으면 건너뛴다.
# version: 코드·설정을 바꾸면 노트북에서 올린다(예: "r2"). 캐시의 판 번호가 다르면 그 작업을 다시 계산한다.
#   판 번호가 없는 옛 캐시는 "r1" 로 본다.
cache_version <- function(f) {
	v <- attr(readRDS(f), "cache_version")
	if (is.null(v)) "r1" else v
}
run_jobs <- function(jobs, fun, dir, cores = 8, RUN = FALSE, version = "r1") {
	cdir <- file.path(P$CACHE, dir)
	dir.create(cdir, showWarnings = FALSE, recursive = TRUE)
	stale <- function(j) {
		f <- file.path(cdir, paste0(j$id, ".rds"))
		RUN || !file.exists(f) || cache_version(f) != version
	}
	todo <- Filter(stale, jobs)
	cat("작업", length(jobs), "개 중", length(todo), "개 실행 (캐시", length(jobs) - length(todo), "개)\n")
	t0 <- Sys.time()
	if (length(todo) > 0) {
		res <- mclapply(todo, function(j) {
			# 병렬 작업의 화면 출력은 흡수한다(노트북 커널 통신과 부딪히지 않게)
			invisible(capture.output(out <- tryCatch(fun(j), error = function(e) structure(conditionMessage(e), class = "job_error"))))
			if (!inherits(out, "job_error")) {
				attr(out, "cache_version") <- version
				saveRDS(out, file.path(cdir, paste0(j$id, ".rds")))
			}
			out
		}, mc.cores = cores, mc.preschedule = FALSE)
		err <- which(sapply(res, inherits, "job_error") | sapply(res, is.null))
		if (length(err) > 0) {
			ids <- sapply(todo[err], `[[`, "id")
			unlink(file.path(cdir, paste0(ids, ".rds")))     # 옛 캐시가 섞이지 않게 지운다
			stop("작업 실패 ", length(err), "개: ", paste(ids, sapply(res[err], function(x) if (is.null(x)) "NULL" else as.character(x)), sep = " → ", collapse = " | "))
		}
		cat("실행 시간", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "분\n")
	}
	out <- lapply(jobs, function(j) {
		f <- file.path(cdir, paste0(j$id, ".rds"))
		if (file.exists(f)) readRDS(f) else NULL
	})
	stopifnot(!any(sapply(out, is.null)))
	out
}

# 04 중첩 교차검증 작업 하나: 분류기 name × 외부 겹 k.
#   내부 3겹에서 (표현 4종 × 격자) 평균 macro-F1 → 설계 B(표현까지 선택)와 설계 A(표현마다 격자만 선택)를 함께 낸다.
#   동점: 표현 순서(mrna, concat, delta, channels), 그다음 앞 격자(강한 벌점) — Python 과 같은 규칙.
REPS4 <- c("mrna", "concat", "delta", "channels")
nested_job <- function(job) {
	s <- S[[job$k]]
	spec <- CLF[[job$name]]
	grid <- spec$grid
	t0 <- Sys.time()
	sc <- array(NA_real_, c(length(REPS4), length(grid), 3))
	for (j in 1:3) {
		a <- s$inner[[j]]$a
		b <- s$inner[[j]]$b
		for (ri in seq_along(REPS4)) {
			rp <- make_rep(REPS4[ri], D, PRE, a)
			Xa <- rep_transform(rp, D, PRE, a)
			Xb <- rep_transform(rp, D, PRE, b)
			for (gi in seq_along(grid)) {
				pr <- spec$f(grid[[gi]], Xa, D$y[a], Xb)
				sc[ri, gi, j] <- macro_f1(D$y[b], max.col(pr, ties.method = "first") - 1)$macro
			}
		}
	}
	m <- apply(sc, c(1, 2), mean)
	best_gi <- apply(m, 1, function(r) order(-round(r, 10), seq_along(r))[1])
	best_ri <- order(-round(m[cbind(seq_along(REPS4), best_gi)], 10), seq_along(REPS4))[1]
	probs <- list()
	for (ri in seq_along(REPS4)) {
		rp <- make_rep(REPS4[ri], D, PRE, s$tr)
		probs[[REPS4[ri]]] <- spec$f(grid[[best_gi[ri]]], rep_transform(rp, D, PRE, s$tr), D$y[s$tr], rep_transform(rp, D, PRE, s$te))
	}
	list(name = job$name, k = job$k, te = s$te, rep = s$rep, inner = m, best_gi = best_gi,
		nested_rep = REPS4[best_ri], probs = probs, minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
}

# 작업 결과 → OOF 표 (row, repeat, y_true, p_*)
job_oof <- function(res, pick) {
	stopifnot(length(res) == 15)
	o <- do.call(rbind, lapply(res, function(r) {
		pr <- pick(r)
		data.frame(row = r$te, `repeat` = r$rep, y_true = D$y[r$te], p_LumA = pr[, 1], p_LumB = pr[, 2], p_HER2E = pr[, 3], p_Basal = pr[, 4], check.names = FALSE)
	}))
	for (rr in unique(o$`repeat`)) {
		rows <- sort(o$row[o$`repeat` == rr])
		stopifnot(length(rows) == length(D$y), all(rows == seq_along(D$y)))   # 반복마다 669명 정확히 한 번
	}
	o
}


# 05 R7 확장 작업 하나: 모형(SGL·GL·EN·XGB) × 표현(channels·channels_shuffled) × 외부 겹 k. 유전자 후보 5,000.
R7_GRID <- list(SGL = c(0.1, 0.05, 0.02, 0.01, 0.005), GL = c(0.1, 0.05, 0.02, 0.01, 0.005), EN = c(0.01, 0.1, 1, 10))
r7_design <- function(kind, a, b, regroup = TRUE) {
	rp <- make_rep(kind, D, PRE, a, top_genes = 5000)
	cg <- channel_groups(rp)
	ord <- if (regroup) cg$order else seq_along(cg$order)
	if (!regroup) {
		nG <- length(rp$G)
		kept <- which(rp$keep)
		cg <- list(group = NULL, gene = (kept - 1) %% nG + 1, channel = (kept - 1) %/% nG + 1)
	}
	list(Xa = rep_transform(rp, D, PRE, a)[, ord], Xb = rep_transform(rp, D, PRE, b)[, ord],
		group = cg$group, gene = D$genes[rp$G[cg$gene]], channel = CHANNELS[cg$channel])
}
r7_job <- function(job) {
	s <- S[[job$k]]
	t0 <- Sys.time()
	out <- list(model = job$model, kind = job$kind, k = job$k, te = s$te, rep = s$rep)
	if (job$model == "XGB") {
		ds <- r7_design(job$kind, s$tr, s$te, regroup = FALSE)      # 유전자별 재정렬 없이 Python 과 같은 순서
		w <- balanced_w(D$y[s$tr])
		set.seed(1)
		bst <- xgb.train(c(list(objective = "multi:softprob", num_class = 4, eval_metric = "mlogloss", nthread = 1), XGB_PAR),
			xgb.DMatrix(ds$Xa, label = D$y[s$tr], weight = w), nrounds = 300, verbose = 0)
		out$prob <- matrix(predict(bst, ds$Xb), ncol = 4, byrow = TRUE)
		# TreeSHAP: 아형마다 (시험 환자 × 특징) 기여 → 유전자 중요도 = 채널 |SHAP| 평균의 합, 채널 몫
		cb <- predict(bst, ds$Xb, predcontrib = TRUE)
		out$shap <- do.call(rbind, lapply(1:4, function(c) {
			imp <- colMeans(abs(cb[[c]][, seq_len(ncol(ds$Xb)), drop = FALSE]))
			d <- data.frame(cls = CLASSES[c], gene = ds$gene, channel = ds$channel, imp = imp)
			d[d$imp > 0, ]
		}))
	} else {
		grid <- R7_GRID[[job$model]]
		sc <- matrix(NA_real_, length(grid), 3)
		for (j in 1:3) {
			a <- s$inner[[j]]$a
			b <- s$inner[[j]]$b
			ds <- r7_design(job$kind, a, b)
			if (job$model == "EN") {
				for (gi in seq_along(grid)) {
					pr <- glmnet_multi(ds$Xa, D$y[a], ds$Xb, C = grid[gi], alpha = 0.5)
					sc[gi, j] <- macro_f1(D$y[b], max.col(pr, ties.method = "first") - 1)$macro
				}
			} else {
				path <- sgl_ovr_path(ds$Xa, D$y[a], ds$group, grid, tau = if (job$model == "SGL") 0.5 else 0)
				for (gi in seq_along(grid)) {
					pr <- sgl_predict(path[[as.character(grid[gi])]], ds$Xb)
					sc[gi, j] <- macro_f1(D$y[b], max.col(pr, ties.method = "first") - 1)$macro
				}
			}
		}
		mm <- rowMeans(sc)
		# 동점이면 강한 벌점: SGL·GL 은 큰 비율, EN 은 작은 C (둘 다 격자 앞쪽)
		best <- grid[order(-round(mm, 10), seq_along(grid))[1]]
		ds <- r7_design(job$kind, s$tr, s$te)
		if (job$model == "EN") {
			lam <- 1 / (best * nrow(ds$Xa))
			fit <- glmnet(ds$Xa, factor(D$y[s$tr], 0:3), family = "multinomial", alpha = 0.5, lambda = lam * c(100, 30, 10, 3, 1),
				weights = balanced_w(D$y[s$tr]), standardize = FALSE, thresh = 1e-7, maxit = 1e6)
			out$prob <- matrix(predict(fit, ds$Xb, s = lam, type = "response"), nrow(ds$Xb), 4)
			W <- t(sapply(coef(fit, s = lam), function(b) as.numeric(b)[-1]))
		} else {
			path <- sgl_ovr_path(ds$Xa, D$y[s$tr], ds$group, grid[grid >= best], tau = if (job$model == "SGL") 0.5 else 0)
			fit <- path[[as.character(best)]]
			out$prob <- sgl_predict(fit, ds$Xb)
			W <- fit$W
		}
		nz <- which(W != 0, arr.ind = TRUE)
		out$coef <- data.frame(cls = CLASSES[nz[, 1]], gene = ds$gene[nz[, 2]], channel = ds$channel[nz[, 2]], coef = W[nz])
		out$best <- best
		out$inner <- mm
		out$avail <- table(ds$gene)                  # 이 적합에서 유전자마다 실제로 남은 채널 수 (상수 열 제거 뒤)
		out$n_features <- ncol(ds$Xa)
	}
	out$minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
	out
}

# L2 로지스틱을 L-BFGS 로 푼다 (scikit-learn lbfgs 와 같은 목적함수: C·Σ w_i·loss_i + ½‖W‖², 절편 벌점 없음).
#   벌점이 약할 때(C 큼, 특징 > 표본) glmnet 좌표 하강보다 빠르고 안정적이다.
#   K = 2 면 이진(일대다 하나), K = 4 면 다항.
#   penalty = FALSE: 벌점 없음(목적함수 = Σ w_i·loss_i). pgtol 로 scikit-learn 의 tol(기울기 기준 멈춤)을 흉내 낸다.
lbfgs_logit <- function(Xa, y, C, w = rep(1, length(y)), K = 4, maxit = 3000, penalty = TRUE, pgtol = 1e-6) {
	pen <- if (penalty) 1 else 0
	n <- nrow(Xa)
	p <- ncol(Xa)
	if (K == 2) {
		yy <- as.numeric(y)
		fn <- function(th) {
			b <- th[p + 1]
			f <- as.numeric(Xa %*% th[1:p]) + b
			C * sum(w * (log1p(exp(-abs(f))) + pmax(f, 0) - yy * f)) + pen * 0.5 * sum(th[1:p]^2)
		}
		gr <- function(th) {
			f <- as.numeric(Xa %*% th[1:p]) + th[p + 1]
			r <- C * w * (plogis(f) - yy)
			c(as.numeric(crossprod(Xa, r)) + pen * th[1:p], sum(r))
		}
		o <- optim(rep(0, p + 1), fn, gr, method = "L-BFGS-B", control = list(maxit = maxit, factr = 1e5, pgtol = pgtol))
		return(list(W = o$par[1:p], b = o$par[p + 1], K = 2))
	}
	Y <- sapply(0:(K - 1), function(c) as.numeric(y == c))
	unpack <- function(th) {
		list(W = matrix(th[1:(p * K)], p, K), b = th[p * K + 1:K])
	}
	fwd <- function(th) {
		u <- unpack(th)
		Fm <- Xa %*% u$W + matrix(u$b, n, K, byrow = TRUE)
		m <- apply(Fm, 1, max)
		lse <- m + log(rowSums(exp(Fm - m)))
		list(u = u, Fm = Fm, lse = lse)
	}
	fn <- function(th) {
		z <- fwd(th)
		C * sum(w * (z$lse - rowSums(Y * z$Fm))) + pen * 0.5 * sum(z$u$W^2)
	}
	gr <- function(th) {
		z <- fwd(th)
		Pm <- exp(z$Fm - z$lse)
		R <- C * w * (Pm - Y)
		c(as.numeric(crossprod(Xa, R) + pen * z$u$W), colSums(R))
	}
	o <- optim(rep(0, (p + 1) * K), fn, gr, method = "L-BFGS-B", control = list(maxit = maxit, factr = 1e5, pgtol = pgtol))
	c(unpack(o$par), K = K)
}

lbfgs_predict <- function(m, Xb) {
	if (m$K == 2) {
		return(plogis(as.numeric(Xb %*% m$W) + m$b))
	}
	Fm <- Xb %*% m$W + matrix(m$b, nrow(Xb), m$K, byrow = TRUE)
	E <- exp(Fm - apply(Fm, 1, max))
	E / rowSums(E)
}
