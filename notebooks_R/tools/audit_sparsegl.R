# audit_sparsegl.R — Codex 리뷰(셋째 묶음 1번) 사후 점검: 도달 검사 없이 계산된 05 의 SGL·GL 최종 적합을
#   검사가 들어간 sgl_ovr_path 로 다시 적합해 0 아닌 계수 수와 계수 값이 캐시와 같은지 본다.
source("R/brca_utils.R")
P <- setup_paths(".")
D <- readRDS(file.path(P$CACHE, "00_D.rds"))
PRE <- readRDS(file.path(P$CACHE, "00_PRE.rds"))
S <- read_splits()
fs <- list.files(file.path(P$CACHE, "05"), pattern = "^(SGL|GL)_", full.names = TRUE)
out <- mclapply(fs, function(f) {
	r <- readRDS(f)
	s <- S[[r$k]]
	ds <- r7_design(r$kind, s$tr, s$te)
	grid <- R7_GRID[[r$model]]
	fit <- tryCatch(sgl_ovr_path(ds$Xa, D$y[s$tr], ds$group, grid[grid >= r$best], tau = if (r$model == "SGL") 0.5 else 0)[[as.character(r$best)]],
		error = function(e) conditionMessage(e))
	if (is.character(fit)) return(data.frame(file = basename(f), ok = FALSE, note = fit, nnz_cache = nrow(r$coef), nnz_new = NA, max_diff = NA))
	nz <- which(fit$W != 0, arr.ind = TRUE)
	new <- data.frame(cls = CLASSES[nz[, 1]], gene = ds$gene[nz[, 2]], channel = ds$channel[nz[, 2]], coef = fit$W[nz])
	m <- merge(r$coef, new, by = c("cls", "gene", "channel"), all = TRUE)
	m[is.na(m)] <- 0
	data.frame(file = basename(f), ok = TRUE, note = "", nnz_cache = nrow(r$coef), nnz_new = nrow(new), max_diff = max(abs(m$coef.x - m$coef.y)))
}, mc.cores = 3)
res <- do.call(rbind, out)
fwrite(res, file.path(P$CACHE, "audit_sparsegl.csv"))
cat("점검", nrow(res), "개 · 경로 미도달", sum(!res$ok), "개 · 계수 수 다른 작업", sum(res$nnz_cache != res$nnz_new, na.rm = TRUE), "개 · 최대 계수 차이", max(res$max_diff, na.rm = TRUE), "\n")
