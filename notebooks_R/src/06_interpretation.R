# %% [markdown]
# # 06 · 해석 — sparse group lasso 계수, 안정성 선택, SHAP 비교
#
# ## 핵심 아이디어
# - 05 에서 sparse group lasso(SGL)와 group lasso(GL)는 성능이 같았다. 둘의 차이는 **해석**에 있다. GL 은 유전자를 고르면 채널을 통째로 쓰고, SGL 은 고른 유전자 안에서도 채널을 고른다.
# - 기존 논문처럼 블랙박스 모형(XGBoost)을 **SHAP** 으로 해석하는 방법과 비교해, SGL 이 무엇을 더 알려 주는지 정리한다.
# - 계수가 겹마다 흔들리는지 **안정성 선택**(전체 669명에서 층화 절반 부표본 100회)으로 확인하고, 조절 짝을 섞은 대조와 비교한다.
#
# | 절 | 내용 |
# |---|---|
# | 1 | 아형별 SGL 계수: 효과 크기와 선택 빈도 |
# | 2 | 채널 선택 구조: GL vs SGL, 실제 vs 섞은 연결 |
# | 3 | 외부 겹 간 안정성 |
# | 4 | 안정성 선택 |
# | 5 | XGBoost TreeSHAP 과 비교 |
# | 6 | 채널 공선성: 왜 miRNA 계수가 흔들리나 |
# | 7 | 예시 유전자: 두 방법이 주는 정보 |
# | 8 | 정리: SGL 이 SHAP 보다 더 주는 것 |
# | 9 | Python 결과와 대조 |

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
R5 <- readRDS(file.path(P$CACHE, "05_results.rds"))
res <- R5$res
PAM50 <- c("ACTR3B", "ANLN", "BAG1", "BCL2", "BIRC5", "BLVRA", "CCNB1", "CCNE1", "CDC20", "CDC6", "CDH3", "CENPF", "CEP55", "CXXC5", "EGFR",
	"ERBB2", "ESR1", "EXO1", "FGFR4", "FOXA1", "FOXC1", "GPR160", "GRB7", "KIF2C", "KRT14", "KRT17", "KRT5", "MAPT", "MDM2", "MELK", "MIA",
	"MKI67", "MLPH", "MMP11", "MYBL2", "MYC", "NAT1", "NDC80", "NUF2", "ORC6", "PGR", "PHGDH", "PTTG1", "RRM2", "SFRP1", "SLC39A6",
	"TMEM45B", "TYMS", "UBE2C", "UBE2T")
n_av <- setNames(1 + (rowSums(D$A_mi) > 0) + (rowSums(D$A_cg) > 0), D$genes)   # 유전자마다 가능한 채널 수
coefs <- do.call(rbind, lapply(Filter(function(r) r$model %in% c("SGL", "GL", "EN"), res), function(r) {
	if (nrow(r$coef) == 0) return(NULL)
	data.frame(model = r$model, kind = r$kind, split = r$k, r$coef)
}))

# %% [markdown]
# ## 1. 아형별 SGL 계수
#
# 계수 = 다른 특징을 고정했을 때 그 채널이 **1 SD 높으면 "그 아형 대 나머지" 일대다 하위모형의 log-odds** 가 얼마나 바뀌는가. exp(계수)는 그 하위모형의 odds 비다. 최종 확률은 네 하위모형의 확률을 정규화한 값이라, 최종 아형 확률의 odds 변화와 정확히 같지는 않다. 15개 외부 적합의 평균(선택되지 않은 겹은 0)과 선택 빈도를 함께 본다.

# %%
# ==========================================================================
# 1-1. 유전자 × 아형 요약표 (SGL, 실제 연결)
# ==========================================================================
gene_table <- function(model) {
	d <- coefs[coefs$model == model & coefs$kind == "channels", ]
	f <- aggregate(split ~ cls + gene, data = d, FUN = function(x) length(unique(x)))
	names(f)[3] <- "freq"
	b <- aggregate(coef ~ cls + gene + channel, data = d, FUN = function(x) sum(x) / 15)
	w <- reshape(b, idvar = c("cls", "gene"), timevar = "channel", direction = "wide")
	names(w) <- sub("coef.", "b_", names(w))
	for (ch in paste0("b_", CHANNELS)) {
		if (!ch %in% names(w)) w[[ch]] <- 0
		w[[ch]][is.na(w[[ch]])] <- 0
	}
	out <- merge(f, w, by = c("cls", "gene"))
	# 정렬용 크기: 선택된 겹에서 계산한 그룹 norm 의 평균 (Python 21_glasso_summary 와 같은 정의)
	nr <- aggregate(coef ~ cls + gene + split, data = d, FUN = function(x) sqrt(sum(x^2)))
	nr <- aggregate(coef ~ cls + gene, data = nr, FUN = mean)
	out$norm <- nr$coef[match(paste(out$cls, out$gene), paste(nr$cls, nr$gene))]
	out$pam50 <- out$gene %in% PAM50
	out[order(out$cls, -out$freq, -out$norm), ]
}
sgl_tab <- gene_table("SGL")
gl_tab <- gene_table("GL")
fwrite(sgl_tab, file.path(P$TAB, "06_sgl_genes.csv"))
fwrite(gl_tab, file.path(P$TAB, "06_gl_genes.csv"))
for (c in CLASSES) {
	t <- head(sgl_tab[sgl_tab$cls == c, c("gene", "freq", "b_expression", "b_miRNA", "b_CpG", "pam50")], 10)
	tab(t, caption = paste0(c, " · SGL 선택 빈도 상위 10 (b = 1 SD 당 log-odds, 15겹 평균)"))
}

# %%
# ==========================================================================
# 1-2. 그림: 아형별 상위 6 유전자 × 채널 효과 크기 (SGL)
# ==========================================================================
top6 <- do.call(rbind, lapply(CLASSES, function(c) head(sgl_tab[sgl_tab$cls == c, ], 6)))
hm <- reshape(top6[, c("cls", "gene", "freq", "b_expression", "b_miRNA", "b_CpG")], direction = "long",
	varying = c("b_expression", "b_miRNA", "b_CpG"), v.names = "b", timevar = "channel", times = c("Expr", "miRNA", "CpG"), idvar = c("cls", "gene"))
hm$label <- paste0(hm$gene, " (", hm$freq, "/15)")
hm$cls <- factor(hm$cls, CLASSES)
hm$channel <- factor(hm$channel, c("Expr", "miRNA", "CpG"))
p <- ggplot(hm, aes(channel, label, fill = b)) +
	geom_tile(colour = "white") +
	geom_text(aes(label = ifelse(b == 0, "", sprintf("%.2f", b))), size = 2.8) +
	scale_fill_gradient2(low = "#2f5d9e", mid = "white", high = "#b3362b", midpoint = 0) +
	facet_wrap(~cls, scales = "free_y", nrow = 1) +
	labs(x = NULL, y = NULL, fill = "log-odds\nper SD", title = "Sparse group lasso effect sizes (one-vs-rest, mean over 15 fits)")
fig(p, "06_sgl_heatmap.png", w = 12, h = 4)

# %% [markdown]
# ## 2. 채널 선택 구조

# %%
# ==========================================================================
# 2-1. 고른 유전자 안에서 채널을 몇 개 썼나 (채널 2개 이상 유전자만)
# ==========================================================================
# 그 적합에서 실제로 남은 (유전자별) 채널 수. 05 작업에 저장돼 있으면 쓰고, 없으면 같은 훈련 겹으로 표현을 다시 만들어 센다.
avail_of <- function(r) {
	if (!is.null(r$avail)) return(r$avail)
	rp <- make_rep(r$kind, D, PRE, S[[r$k]]$tr, top_genes = 5000)
	cg <- channel_groups(rp)
	table(D$genes[rp$G[cg$gene]])
}
kd <- do.call(rbind, lapply(c("GL", "SGL"), function(m) {
	do.call(rbind, lapply(c("channels", "channels_shuffled"), function(kind) {
		d <- coefs[coefs$model == m & coefs$kind == kind, ]
		k <- aggregate(channel ~ split + cls + gene, data = d, FUN = function(x) length(unique(x)))
		# 분모 = 그 적합에서 실제로 남은 채널 수 (연결이 있어도 훈련 겹에서 상수면 빠진다)
		av <- do.call(rbind, lapply(Filter(function(r) r$model == m && r$kind == kind, res), function(r) {
			a <- avail_of(r)
			data.frame(split = r$k, gene = names(a), av = as.integer(a))
		}))
		k$av <- av$av[match(paste(k$split, k$gene), paste(av$split, av$gene))]
		mm <- k[k$av >= 2, ]
		data.frame(model = m, kind = kind, selected = nrow(mm), all_channels = mean(mm$channel == mm$av),
			one = mean(mm$channel == 1), two = mean(mm$channel == 2), three = mean(mm$channel == 3))
	}))
}))
tab(kd, "06_channel_structure.csv", caption = "채널 2개 이상 유전자를 고른 경우: 쓴 채널 수 비율")
# 해석: group lasso 는 그룹 벌점만 있어 유전자를 고르면 그 채널들을 거의 항상 함께 쓴다(수학적 보장은 아니지만 실제로는 그렇다). sparse group lasso 는 일부 채널만 남기는 경우가 많다.

# %%
# ==========================================================================
# 2-2. 0 아닌 계수의 채널 몫: 실제 vs 섞은 연결
# ==========================================================================
# 겹마다 비율을 구한 뒤 15겹 평균 (Python 과 같은 순서: 큰 모형을 고른 겹이 더 큰 무게를 받지 않게)
cs <- aggregate(coef ~ model + kind + split + channel, data = coefs, FUN = length)
cs$share <- ave(cs$coef, cs$model, cs$kind, cs$split, FUN = function(x) x / sum(x))
cs <- aggregate(share ~ model + kind + channel, data = cs, FUN = function(x) sum(x) / 15)
csw <- reshape(cs, idvar = c("model", "kind"), timevar = "channel", direction = "wide")
tab(csw, "06_channel_share.csv", caption = "0 아닌 계수의 채널 몫")
# 해석: 조절 채널(miRNA·CpG)의 몫이 섞은 연결과 비슷하면, 채널 계수를 "조절 효과"로 읽을 근거는 약하다.

# %% [markdown]
# ## 3. 외부 겹 간 안정성

# %%
# ==========================================================================
# 3-1. 15개 적합 사이 선택 유전자 Jaccard, 12/15 이상 선택된 유전자
# ==========================================================================
jacc <- function(sets) {
	v <- c()
	for (i in seq_along(sets)) for (j in seq_along(sets)) if (i < j) v <- c(v, length(intersect(sets[[i]], sets[[j]])) / length(union(sets[[i]], sets[[j]])))
	mean(v)
}
so <- do.call(rbind, lapply(c("SGL", "GL", "EN"), function(m) {
	do.call(rbind, lapply(c("channels", "channels_shuffled"), function(kind) {
		d <- coefs[coefs$model == m & coefs$kind == kind, ]
		sets <- split(d$gene, d$split)
		sets <- lapply(sets, unique)
		f <- table(unlist(sets))
		data.frame(model = m, kind = kind, genes_per_fit = mean(sapply(sets, length)), jaccard = jacc(sets),
			stable_ge12 = sum(f >= 12), pam50_in_stable = sum(names(f)[f >= 12] %in% PAM50))
	}))
}))
tab(so, "06_outer_stability.csv", caption = "외부 15겹 사이 선택 안정성 (유전자, 아형 무관)")

# %% [markdown]
# ## 4. 안정성 선택
#
# 전체 669명에서 층화 절반 부표본 100회(Python 과 같은 부표본, `input/stability_subsamples_rows.csv`)마다 SGL 을 적합하고, (아형, 유전자, 채널)이 0 이 아닌 비율 π 를 센다. 벌점은 05 에서 외부 겹이 고른 값의 중앙값. **해석용 분석이며 성능 평가가 아니다**(전체 자료 사용).

# %%
# ==========================================================================
# 4-1. 실행 (부표본 100회 × 실제·섞은 연결, 8코어 약 20분)
# ==========================================================================
sub <- fread(file.path(P$INPUT, "stability_subsamples_rows.csv"))
LAM <- sapply(c("channels", "channels_shuffled"), function(kind) median(sapply(Filter(function(r) r$model == "SGL" && r$kind == kind, res), `[[`, "best")))
print(LAM)
stab_job <- function(job) {
	a <- sort(sub$row[sub$b == job$b] + 1)
	ds <- r7_design(job$kind, a, a[1:2])
	grid <- c(0.1, 0.05, 0.02, 0.01, 0.005)
	path <- sgl_ovr_path(ds$Xa, D$y[a], ds$group, grid[grid >= LAM[job$kind]], tau = 0.5)
	W <- path[[as.character(LAM[job$kind])]]$W
	nz <- which(W != 0, arr.ind = TRUE)
	data.frame(kind = job$kind, b = job$b, cls = CLASSES[nz[, 1]], gene = ds$gene[nz[, 2]], channel = ds$channel[nz[, 2]], sign = sign(W[nz]))
}
sjobs <- list()
for (kind in c("channels", "channels_shuffled")) {
	for (b in 0:99) {
		sjobs[[length(sjobs) + 1]] <- list(id = paste(kind, b, sep = "_"), kind = kind, b = b)
	}
}
sres <- run_jobs(sjobs, stab_job, "06", cores = 8, RUN = RUN, version = "r2")
st <- do.call(rbind, sres)
pi_tab <- aggregate(sign ~ kind + cls + gene + channel, data = st, FUN = function(s) c(pi = length(s) / 100, pos = mean(s > 0)))
pi_tab <- data.frame(pi_tab[, 1:4], pi = pi_tab$sign[, "pi"], pos = pi_tab$sign[, "pos"])
fwrite(pi_tab, file.path(P$TAB, "06_stability_pi.csv"))

# %%
# ==========================================================================
# 4-2. π ≥ 0.6 요약과 목록
# ==========================================================================
ss <- do.call(rbind, lapply(c("channels", "channels_shuffled"), function(kind) {
	k <- pi_tab[pi_tab$kind == kind & pi_tab$pi >= 0.6, ]
	data.frame(kind = kind, features = nrow(k), genes = length(unique(k$gene)), expression = sum(k$channel == "expression"),
		miRNA = sum(k$channel == "miRNA"), CpG = sum(k$channel == "CpG"), pam50 = sum(unique(k$gene) %in% PAM50),
		sign_consistent = mean(pmax(k$pos, 1 - k$pos) >= 0.95))
}))
tab(ss, "06_stability_summary.csv", caption = "안정성 선택 π ≥ 0.6")
real <- pi_tab[pi_tab$kind == "channels" & pi_tab$pi >= 0.6, ]
shuf_key <- with(pi_tab[pi_tab$kind == "channels_shuffled" & pi_tab$pi >= 0.6, ], paste(cls, gene, channel))
real$in_shuffled <- paste(real$cls, real$gene, real$channel) %in% shuf_key
real$direction <- ifelse(real$pos > 0.5, "+", "-")
tab(real[order(real$cls, -real$pi), c("cls", "gene", "channel", "pi", "direction", "in_shuffled")], "06_stable_features.csv",
	caption = "안정 특징 (실제 연결, π ≥ 0.6)")
# 해석: 섞은 연결에서 사라지는 조절 채널(in_shuffled = FALSE)이 "조절 관계" 해석 후보다.

# %% [markdown]
# ## 5. XGBoost TreeSHAP 과 비교
#
# 05 의 XGBoost(R7, 유전자 5,000) 외부 15겹마다 시험 환자의 TreeSHAP 을 계산했다. 유전자 중요도 = 아형별로 세 채널 |SHAP| 평균의 합. SHAP 값은 다범주 XGBoost 의 **그 아형 출력(margin)에 대한 기여**라 SGL 의 일대다 log-odds 와 같은 척도가 아니다. 그래서 두 방법은 크기가 아니라 순위·선택·안정성으로 비교한다.

# %%
# ==========================================================================
# 5-1. 상위 50 유전자의 겹 간 일치, 두 방법의 겹침, PAM50 회수
# ==========================================================================
shp <- do.call(rbind, lapply(Filter(function(r) r$model == "XGB", res), function(r) data.frame(split = r$k, r$shap)))
gimp <- aggregate(imp ~ split + cls + gene, data = shp, FUN = sum)
sgl_norm <- aggregate(coef ~ split + cls + gene, data = coefs[coefs$model == "SGL" & coefs$kind == "channels", ], FUN = function(x) sqrt(sum(x^2)))
top50 <- function(d, v) {
	lapply(split(d, d$split), function(x) head(x$gene[order(-x[[v]])], 50))
}
cmp <- do.call(rbind, lapply(CLASSES, function(c) {
	ts <- top50(gimp[gimp$cls == c, ], "imp")
	tg <- top50(sgl_norm[sgl_norm$cls == c, ], "coef")
	msh <- aggregate(imp ~ gene, data = gimp[gimp$cls == c, ], FUN = function(x) sum(x) / 15)
	fq <- sgl_tab[sgl_tab$cls == c, c("gene", "freq")]
	m <- merge(msh, fq, by = "gene", all.x = TRUE)
	m$freq[is.na(m$freq)] <- 0
	a50 <- head(msh$gene[order(-msh$imp)], 50)
	g50 <- head(fq$gene[order(-fq$freq)], 50)
	data.frame(cls = c, jacc_top50_SHAP = jacc(ts), jacc_top50_SGL = jacc(tg), overlap_top50 = length(intersect(a50, g50)),
		spearman_shap_vs_sglfreq = cor(m$imp, m$freq, method = "spearman"), pam50_top50_SHAP = sum(a50 %in% PAM50), pam50_top50_SGL = sum(g50 %in% PAM50))
}))
tab(cmp, "06_shap_vs_sgl.csv", caption = "SHAP vs SGL (상위 50 유전자)")

# %%
# ==========================================================================
# 5-2. SHAP 은 몇 개 유전자에 중요도를 주나, 한 유전자 안에서 채널을 어떻게 나누나
# ==========================================================================
n_nz <- aggregate(gene ~ split + cls, data = gimp, FUN = length)
cum80 <- aggregate(imp ~ split + cls, data = gimp, FUN = function(x) {
	x <- sort(x, decreasing = TRUE)
	sum(cumsum(x) / sum(x) <= 0.8) + 1
})
sgl_n <- aggregate(gene ~ split + cls, data = unique(coefs[coefs$model == "SGL" & coefs$kind == "channels", c("split", "cls", "gene")]), FUN = length)
chs <- aggregate(imp ~ split + cls + gene + channel, data = shp, FUN = sum)
chw <- reshape(chs, idvar = c("split", "cls", "gene"), timevar = "channel", direction = "wide")
chw[is.na(chw)] <- 0
iv <- grep("^imp\\.", names(chw))
chw$tot <- rowSums(chw[, iv])
chw$maxshare <- apply(chw[, iv], 1, max) / chw$tot
chw$rank <- ave(-chw$tot, chw$split, chw$cls, FUN = rank)
mx <- chw[chw$rank <= 50 & n_av[chw$gene] >= 2, ]
sc <- data.frame(
	quantity = c("SHAP: 0 아닌 유전자 수 (아형·겹 중앙값)", "SHAP: 중요도 80%를 채우는 유전자 수", "SGL: 0 아닌 유전자 수",
		"SHAP: 상위 50 다채널 유전자의 가장 큰 채널 몫 평균"),
	value = c(median(n_nz$gene), median(cum80$imp), median(sgl_n$gene), mean(mx$maxshare))
)
tab(sc, "06_shap_sparsity.csv", caption = "SHAP 과 SGL 의 희소성")
# 해석: SHAP 은 수백 개 유전자에 중요도를 나눠 주고 자를 기준이 필요하다. 다만 한 유전자 안에서는 SHAP 도 중요도를 거의 한 채널에 몰아 준다.

# %% [markdown]
# ## 6. 채널 공선성: 왜 miRNA 계수가 흔들리나
#
# 유전자마다 붙인 miRNA 채널(u)은 연결된 miRNA 들의 평균이다. 연결 목록이 비슷한 유전자들은 거의 같은 u 를 갖는다.

# %%
# ==========================================================================
# 6-1. 채널 열마다 다른 유전자의 같은 채널과의 최대 |r| (전체 자료 분산 상위 5,000 유전자)
# ==========================================================================
Gi <- top_var(D$logE, seq_along(D$y), 5000)
col <- do.call(rbind, lapply(list(expression = D$logE, miRNA = PRE$U, CpG = PRE$V), function(M) {
	X <- M[, Gi]
	X <- X[, apply(X, 2, sd) > 1e-12]
	Cm <- abs(cor(X))
	diag(Cm) <- 0
	mx <- apply(Cm, 1, max)
	data.frame(n_cols = ncol(X), median_max_r = median(mx), frac_r90 = mean(mx > 0.9), frac_r99 = mean(mx > 0.99))
}))
col$channel <- c("expression", "miRNA", "CpG")
tab(col[, c("channel", "n_cols", "median_max_r", "frac_r90", "frac_r99")], "06_collinearity.csv", caption = "채널 열의 유전자 간 최대 |r|")
# 해석: miRNA 채널 열의 상당수가 다른 유전자의 miRNA 채널과 사실상 같다 → 같은 신호가 겹마다 다른 유전자 이름에 붙는다.

# %% [markdown]
# ## 7. 예시 유전자: 두 방법이 주는 정보

# %%
# ==========================================================================
# 7-1. SHAP(순위·채널 몫) vs SGL(채널별 계수·odds 비·선택 빈도·π)
# ==========================================================================
EX <- data.frame(cls = c("Basal", "HER2E", "Basal", "HER2E", "LumA"), gene = c("TFF1", "GRB7", "CCDC170", "BNIPL", "FOXM1"))
msh_all <- aggregate(imp ~ cls + gene, data = gimp, FUN = function(x) sum(x) / 15)
msh_all$rank <- ave(-msh_all$imp, msh_all$cls, FUN = function(x) rank(x, ties.method = "min"))
shr <- aggregate(imp ~ cls + gene + channel, data = shp, FUN = sum)
ex <- do.call(rbind, lapply(seq_len(nrow(EX)), function(i) {
	c0 <- EX$cls[i]
	g0 <- EX$gene[i]
	s <- sgl_tab[sgl_tab$cls == c0 & sgl_tab$gene == g0, ]
	h <- msh_all[msh_all$cls == c0 & msh_all$gene == g0, ]
	sh <- shr[shr$cls == c0 & shr$gene == g0, ]
	share <- setNames(sh$imp / sum(sh$imp), sh$channel)
	pis <- pi_tab[pi_tab$kind == "channels" & pi_tab$cls == c0 & pi_tab$gene == g0, ]
	data.frame(cls = c0, gene = g0,
		SHAP_rank = if (nrow(h)) h$rank else NA, SHAP_share_expr = unname(share["expression"]), SHAP_share_CpG = unname(share["CpG"]),
		SHAP_share_miRNA = unname(share["miRNA"]),
		SGL_freq = if (nrow(s)) s$freq else 0, SGL_b_expr = if (nrow(s)) s$b_expression else 0, SGL_b_miRNA = if (nrow(s)) s$b_miRNA else 0,
		SGL_b_CpG = if (nrow(s)) s$b_CpG else 0, OR_expr = if (nrow(s)) exp(s$b_expression) else 1, OR_CpG = if (nrow(s)) exp(s$b_CpG) else 1,
		pi = paste(paste(pis$channel, round(pis$pi, 2)), collapse = ", "))
}))
ex[is.na(ex)] <- 0
tab(ex, "06_examples.csv", caption = "예시 유전자: SHAP 과 SGL")

# %% [markdown]
# ## 8. 정리: SGL 이 SHAP 보다 더 주는 것
#
# | 정보 | XGBoost SHAP (평균 \|SHAP\|) | Sparse group lasso |
# |---|---|---|
# | 방향 | 크기만. 방향은 의존도 그림을 따로 봐야 함 | 계수 부호로 아형·채널마다 바로 |
# | 크기의 단위 | 그 아형 출력(margin) 기여의 평균, 모형·자료에 따라 바뀜 | 1 SD 당 일대다 하위모형 log-odds, exp = 그 하위모형의 odds 비 |
# | 몇 개를 고르나 | 수백 개에 0 아닌 값, 자를 기준 필요 | 0 / 0 아님으로 직접 선택 |
# | 유전자 안 채널 | 어느 채널인지는 SHAP 도 보임 | 채널마다 부호 있는 조건부 효과 (예: CpG ↑ · 발현 ↓) |
# | 불확실성 | 순위의 겹 간 일치 | 안정성 선택 π, 부호 일관성 |
# | SHAP 이 나은 점 | 비선형·상호작용, 더 정확한 모형, PAM50 회수 | 선형·가법 가정, 상관된 유전자 중 하나만 남김 |
#
# 이 자료에서 확인한 수치:
# - 방향·크기: Basal 의 TFF1 은 발현 −0.44(odds 비 ×0.64), CpG +0.53(×1.70), 15겹 모두 선택, 안정성 π 0.99. SHAP 은 "2위, 중요도의 97% 가 CpG" 까지만 준다.
# - 선택 목록: 아형마다 SHAP 은 0 아닌 유전자 약 364개(80% 를 채우는 데 109개), SGL 은 약 77개.
# - 채널: SHAP 도 상위 다채널 유전자의 중요도 98% 를 한 채널에 몰아 준다 → "어느 채널인가"는 두 방법 모두 보이고, SGL 이 더 주는 것은 그 효과의 방향과 크기다.
# - 안정성: 상위 50 Jaccard SHAP 0.26~0.30, SGL 0.14~0.31. SGL 단독 선택은 SHAP 보다 안정적이지 않다 → 안정성 선택(π ≥ 0.6, 36개 특징, 모두 부호 일관)으로 보완한다.
# - PAM50 회수: 상위 50 중 SHAP 4~9개, SGL 0~2개. 상관된 유전자 중 하나만 남기는 lasso 계열의 성질 때문이다.

# %% [markdown]
# ## 9. Python 결과와 대조

# %%
# ==========================================================================
# 9-1. 외부 안정성·SHAP 비교·안정성 선택 요약
# ==========================================================================
G5 <- file.path(P$PY, "glasso")
pso <- fread(file.path(G5, "summary_stability_outer.csv"), data.table = FALSE)
tab(merge(so[, c("model", "kind", "jaccard", "stable_ge12")], setNames(pso[, c("model", "rep", "jaccard", "stable_ge12")], c("model", "kind", "jaccard_Python", "stable_ge12_Python")),
	by = c("model", "kind")), digits = 3, caption = "외부 안정성: R vs Python")
psv <- fread(file.path(G5, "summary_shap_vs_sgl.csv"), data.table = FALSE)
tab(merge(cmp[, c("cls", "jacc_top50_SHAP", "jacc_top50_SGL", "pam50_top50_SHAP", "pam50_top50_SGL")],
	setNames(psv[, c("cls", "jacc_top50_SHAP", "jacc_top50_SGL", "pam50_top50_SHAP", "pam50_top50_SGL")], c("cls", "jacc_SHAP_Py", "jacc_SGL_Py", "pam50_SHAP_Py", "pam50_SGL_Py")),
	by = "cls"), digits = 3, caption = "SHAP vs SGL: R vs Python")
pss <- fread(file.path(G5, "summary_stability_selection.csv"), data.table = FALSE)
print(pss[abs(pss$thr - 0.6) < 1e-9, ])

# %% [markdown]
# ## 정리
# - **SGL 과 GL 의 차이는 채널 선택이다.** 채널이 2개 이상인 유전자를 고를 때 GL 은 100% 모든 채널을 함께 쓰고, SGL 은 37.5% 만 모두 쓰고 나머지는 필요한 채널만 남긴다(1개 53%, 2개 42%).
# - **조절 채널 계수를 "조절 효과"로 읽을 근거는 약하다.** 0 아닌 계수의 채널 몫이 섞은 연결과 비슷하고(SGL miRNA 0.15 vs 0.16, CpG 0.22 vs 0.19), miRNA 채널 열의 37% 는 다른 유전자의 miRNA 채널과 r > 0.99 다.
# - **해석 후보는 안정성 선택으로 고른다.** π ≥ 0.6 특징은 실제 연결 36개(조절 채널 16개) vs 섞은 연결 21개(7개). 섞은 대조에서 사라지는 조절 채널 중 TFF1·SLC44A4·BNIPL(CpG +, 발현 −), CCDC170(miRNA +, 발현 −)은 "조절자 ↑, 발현 ↓" 방향이다(관측 연관이며 인과가 아니다).
# - **SHAP 대비 SGL 이 더 주는 것**: 방향, 일대다 하위모형의 odds 비로 읽는 크기, 작은 선택 목록, 선택 확률. **SHAP 이 나은 것**: 비선형 반영, 더 정확한 모형, PAM50 회수. 그래서 예측은 XGBoost·SHAP, 방향·크기는 SGL 로 나눠 읽는다.
# - R 재실행은 Python 결과를 거의 그대로 재현했다(외부 Jaccard SGL 0.258 vs 0.252, 안정 특징 36 vs 34, SHAP 비교표 같은 수준).
