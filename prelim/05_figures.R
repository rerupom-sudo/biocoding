# 05_figures.R — 예비 분석 그림 (집계 CSV만 읽음)
# 사용: Rscript prelim/05_figures.R [run_id]
# 규약: ggplot2 theme_gray(base_size = 7), 기본 색상환, 폭 180 mm, 600 dpi PNG + PDF, 영문 라벨
suppressPackageStartupMessages({library(ggplot2); library(cowplot); library(data.table)})
args <- commandArgs(trailingOnly = TRUE)
run_id <- if (length(args)) args[1] else "brca_prelim"
d <- file.path("prelim/results", run_id)
fig <- file.path(d, "figures"); dir.create(fig, showWarnings = FALSE)
th <- theme_gray(base_size = 7, base_family = "Helvetica")

rep_lab <- c(mrna = "R1 mRNA", mirna = "R2 miRNA", cpg = "R3 CpG", concat = "R4 Concat",
             delta = "R5 Delta", delta_fixed = "R5f Fixed delta", delta_shuffled = "R6 Shuffled delta",
             channels = "R7 Channels", residual = "R8 Residual", delta_w = "R9 Learned-weight delta",
             mrna_cpg = "mRNA+CpG", mrna_mirna = "mRNA+miRNA", late_fusion = "Late fusion")
cls <- c("LumA", "LumB", "HER2E", "Basal")

mr <- fread(file.path(d, "metrics_repeat.csv"))
mr[, rep_f := factor(rep_lab[rep], levels = rep_lab)]

# ---- a. E1: macro-F1 by representation (EN). 점 = 반복(셔플은 시드별 반복 평균)
e1 <- mr[model == "EN"]
pts <- rbind(e1[rep != "delta_shuffled", .(rep_f, f1_macro, kind = "repeat")],
             e1[rep == "delta_shuffled", .(f1_macro = mean(f1_macro)), by = .(rep_f, shuffle_seed)][
               , .(rep_f, f1_macro, kind = "shuffle seed")])
avg <- pts[, .(m = mean(f1_macro), s = sd(f1_macro)), by = rep_f]
pa <- ggplot(pts, aes(rep_f, f1_macro)) +
  geom_point(aes(shape = kind), position = position_jitter(width = 0.12, height = 0, seed = 1), size = 1.2, alpha = 0.7) +
  geom_point(data = avg, aes(y = m), shape = 95, size = 6, colour = "red") +
  labs(x = NULL, y = "Macro-F1 (pooled OOF per repeat)", shape = NULL,
       title = "E1. Representation comparison (Elastic-net)") +
  th + theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "bottom")

# ---- b. H1-H4 contrasts (bootstrap 95% interval)
ct <- fread(file.path(d, "contrasts.csv"))
ct[, lab := sprintf("%s: %s", hypothesis, gsub("_", " ", contrast))]
ct[, lab := factor(lab, levels = rev(lab))]
pb <- ggplot(ct, aes(diff_f1_macro, lab)) + geom_vline(xintercept = 0, linetype = 2) +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.2) + geom_point(size = 1.5) +
  geom_text(aes(label = sprintf("Holm p = %.3f", p_holm)), vjust = -1.1, size = 2) +
  labs(x = "Difference in macro-F1 (95% paired bootstrap interval)", y = NULL,
       title = "Pre-specified contrasts") + th

# ---- c. per-class F1 (EN)
ms <- fread(file.path(d, "metrics_summary.csv"))
pc <- melt(ms[model == "EN"], id.vars = "rep", measure.vars = paste0("f1_", cls, "_mean"),
           variable.name = "class", value.name = "f1")
pc[, class := factor(sub("_mean", "", sub("f1_", "", class)), levels = cls)]
pc[, rep_f := factor(rep_lab[rep], levels = rep_lab)]
pcp <- ggplot(pc, aes(class, rep_f, fill = f1)) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", f1)), size = 2) +
  scale_fill_gradient(low = "white", high = "steelblue", limits = c(0, 1)) +
  labs(x = NULL, y = NULL, fill = "F1", title = "Per-class F1 (EN, mean of 3 repeats)") + th

# ---- d. GAIN-BRCA(δ + DNN) 대비 차이 (환자 단위 짝지은 bootstrap)
cx <- fread(file.path(d, "contrasts_extra.csv"))[grepl("delta·ANN", b)]
cx[, lab0 := paste0(sub("^.*·", "", a), " (", rep_lab[sub("·.*$", "", a)], ")")]
cx[, lab := factor(lab0, levels = rev(lab0))]
pd2 <- ggplot(cx, aes(diff_f1_macro, lab)) + geom_vline(xintercept = 0, linetype = 2) +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.2) + geom_point(size = 1.5) +
  labs(x = "Macro-F1 difference vs GAIN-BRCA (delta + DNN), 95% CI", y = NULL,
       title = "Versus GAIN-BRCA under the same protocol") + th

main <- plot_grid(pa, pb, pcp, pd2, labels = c("a", "b", "c", "d"), label_size = 9, ncol = 2,
                  rel_heights = c(1, 1.05))
for (ext in c("png", "pdf")) {
  ggsave(file.path(fig, paste0("fig1_main.", ext)), main, width = 180, height = 150, units = "mm",
         dpi = 600, device = if (ext == "pdf") quartz else "png", type = if (ext == "pdf") "pdf" else "quartz")
}

# ---- 그림 2: δ 유전자 범주 (miRNA 이름 정리 후)
if (file.exists(file.path(d, "delta_by_category.csv"))) {
  dc <- fread(file.path(d, "delta_by_category.csv"))
  dc[, category := factor(category, levels = c("both", "miRNA_only", "CpG_only", "none"))]
  p1 <- ggplot(dc, aes(category, n_genes)) + geom_col() + geom_text(aes(label = n_genes), vjust = -0.3, size = 2) +
    labs(x = "Regulator annotation", y = "Genes", title = "Genes by regulator annotation") + th
  p2 <- ggplot(dc, aes(category, delta_mean)) + geom_col() +
    geom_errorbar(aes(ymin = delta_mean - delta_between_patient_sd, ymax = delta_mean + delta_between_patient_sd), width = 0.2) +
    labs(x = "Regulator annotation", y = "Mean delta (+/- between-patient SD)", title = "Delta by annotation") + th
  g2 <- plot_grid(p1, p2, labels = c("a", "b"), label_size = 9)
  for (ext in c("png", "pdf")) {
    ggsave(file.path(fig, paste0("fig2_delta.", ext)), g2, width = 180, height = 65, units = "mm",
           dpi = 600, device = if (ext == "pdf") quartz else "png", type = if (ext == "pdf") "pdf" else "quartz")
  }
}
cat("그림 저장:", fig, "\n")

# ---- 그림 3: 가정 검증 A1~A3 (짝별 상관 분포, 탄력성)
pf <- c(miRNA = file.path(d, "assump_pairs_miRNA.csv.gz"), CpG = file.path(d, "assump_pairs_CpG.csv.gz"))
if (all(file.exists(pf))) {
  pr <- rbindlist(lapply(names(pf), function(n) {
    x <- fread(cmd = paste("gzip -dc", shQuote(pf[[n]])))
    rbind(data.table(regulator = n, pair = "Annotated pair", rho = x$rho, el = x$elasticity),
          data.table(regulator = n, pair = "Random pair", rho = x$rho_random, el = NA_real_))
  }))
  pr[, regulator := factor(regulator, levels = c("miRNA", "CpG"))]
  q1 <- ggplot(pr, aes(rho, colour = pair)) + geom_density(linewidth = 0.4) + geom_vline(xintercept = 0, linetype = 2) +
    facet_wrap(~regulator, scales = "free_y") +
    labs(x = "Spearman rho (regulator vs target mRNA, n = 669)", y = "Density", colour = NULL,
         title = "A1-A2. Do regulators repress their targets?") + th + theme(legend.position = "bottom")
  q2 <- ggplot(pr[pair == "Annotated pair" & is.finite(el)], aes(pmax(pmin(el, 2), -4))) +
    geom_histogram(bins = 60) + geom_vline(xintercept = -1.5 / log(2), colour = "red", linetype = 2) +
    facet_wrap(~regulator, scales = "free_y") +
    labs(x = "Elasticity d ln(1+mRNA) / d ln(1+x) (clipped to [-4, 2]); red = assumed -2.16", y = "Pairs",
         title = "A3. Is the assumed decay f(x) = (1+x)^-2.16 supported?") + th
  g3 <- plot_grid(q1, q2, labels = c("a", "b"), label_size = 9, ncol = 1)
  for (ext in c("png", "pdf")) {
    ggsave(file.path(fig, paste0("fig3_assumptions.", ext)), g3, width = 180, height = 120, units = "mm",
           dpi = 600, device = if (ext == "pdf") quartz else "png", type = if (ext == "pdf") "pdf" else "quartz")
  }
}

# ---- 그림 4: 분류기 패널 (E7 + DNN + EN), macro-F1
ms4 <- fread(file.path(d, "metrics_summary.csv"))[rep %in% c("mrna", "concat", "delta", "channels")]
ms4 <- ms4[!model %in% c("EN-none", "EN-adasyn")]
grp <- c(LR_paper = "Paper baseline", KNN_paper = "Paper baseline", RF_paper = "Paper baseline", ANN = "Paper baseline",
         LR_PCA50 = "Regression", Ridge = "Regression", Lasso = "Regression", ElasticNet = "Regression", EN = "Regression",
         SCAD = "Regression", MCP = "Regression", Bagging = "Bagging", RF = "Bagging", AdaBoost = "Boosting",
         GBM = "Boosting", XGBoost = "Boosting")
mlab <- c(LR_paper = "LR (paper)", KNN_paper = "KNN k=4 (paper)", RF_paper = "RF (paper)", ANN = "DNN 300-100-25 (paper)",
          LR_PCA50 = "Logistic on 50 PCs", Ridge = "Ridge", Lasso = "Lasso", ElasticNet = "Elastic-net (C up to 10)",
          EN = "Elastic-net (E1)", SCAD = "SCAD", MCP = "MCP", Bagging = "Bagging", RF = "Random forest",
          AdaBoost = "AdaBoost", GBM = "GBM", XGBoost = "XGBoost")
ms4 <- ms4[model %in% names(mlab)]
ms4[, group := factor(grp[model], levels = c("Paper baseline", "Regression", "Bagging", "Boosting"))]
ms4[, model_f := factor(mlab[model], levels = rev(mlab))]
ms4[, rep_f := factor(rep_lab[rep], levels = rep_lab[c("mrna", "concat", "delta", "channels")])]
g4 <- ggplot(ms4, aes(rep_f, model_f, fill = f1_macro_mean)) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.3f", f1_macro_mean)), size = 2) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient(low = "white", high = "darkgreen", limits = c(0.65, 0.88)) +
  labs(x = NULL, y = NULL, fill = "Macro-F1",
       title = "Classifier panel: macro-F1 (mean of 3 repeats, 5-fold OOF); GAIN-BRCA = R5 Delta x DNN") + th
for (ext in c("png", "pdf")) {
  ggsave(file.path(fig, paste0("fig4_classifier_panel.", ext)), g4, width = 180, height = 130, units = "mm",
         dpi = 600, device = if (ext == "pdf") quartz else "png", type = if (ext == "pdf") "pdf" else "quartz")
}
