# 22_fig_r7_extension.R — R7 확장 그림 (sparse group lasso · GAIN-L · XGBoost SHAP)
# 사용: Rscript prelim/22_fig_r7_extension.R   규약: 05_figures.R 과 같음 (theme_gray 7pt, 180 mm, 600 dpi PNG + PDF)
suppressPackageStartupMessages({library(ggplot2); library(cowplot); library(data.table)})
d <- "prelim/results/brca_prelim"; g <- file.path(d, "glasso"); fig <- file.path(d, "figures")
th <- theme_gray(base_size = 7, base_family = "Helvetica")
cls <- c("LumA", "LumB", "HER2E", "Basal")

# ---- a. 성능: 실제 vs 섞은 조절 관계 (점 = 반복)
pr <- fread(file.path(g, "summary_performance_repeat.csv"))
pr[, c("model", "rep") := tstrsplit(key, "|", fixed = TRUE)]
pr[, links := fifelse(grepl("shuffled", model) | grepl("shuffled", rep), "Shuffled links", "True links")]
pr[, model := sub("_shuffled", "", model)]
lab <- c(XGB = "XGBoost", EN = "Elastic-net", SGL = "Sparse group lasso", GL = "Group lasso",
         gainl = "GAIN-L", linear_expr = "Linear (expression only)")
pr[, model_f := factor(lab[model], levels = rev(lab))]
pa <- ggplot(pr, aes(f1_macro, model_f, colour = links)) +
  geom_vline(xintercept = 0.785, linetype = 2) +
  geom_point(position = position_dodge(width = 0.5), size = 1.3, alpha = 0.8) +
  annotate("text", x = 0.785, y = 0.6, label = "GAIN-BRCA 0.785", hjust = -0.05, size = 2) +
  labs(x = "Macro-F1 (pooled OOF per repeat)", y = NULL, colour = NULL,
       title = "a. R7 channels, top 5,000 genes, 5-fold x 3",
       caption = "XGBoost: true links only") + th + theme(legend.position = "bottom")

# ---- b. 0이 아닌 계수(또는 SHAP 중요도)의 채널 몫
cs <- fread(file.path(g, "summary_channel_share.csv"))
cs <- melt(cs, id.vars = c("model", "rep"), variable.name = "channel", value.name = "share")
cs[, links := fifelse(grepl("shuffled", rep), "Shuffled", "True")]
cs[, model := factor(c(EN = "Elastic-net", GL = "Group lasso", SGL = "Sparse GL")[model], levels = c("Sparse GL", "Group lasso", "Elastic-net"))]
cs[, channel := factor(channel, levels = c("expression", "miRNA", "CpG"))]
pb <- ggplot(cs[channel != "expression"], aes(links, share, fill = channel)) + geom_col(position = "dodge", width = 0.7) +
  facet_wrap(~model) + labs(x = "Regulator links", y = "Share of non-zero coefficients", fill = NULL,
                            title = "b. Regulator-channel selection") + th + theme(legend.position = "bottom")

# ---- c. SGL 효과 크기: 아형별 선택 빈도 상위 6 유전자 × 채널 (1 SD 당 log-odds, 15겹 평균)
sg <- fread(file.path(g, "summary_sgl_genes.csv"))
top <- sg[, head(.SD, 6), by = cls]
hm <- melt(top, id.vars = c("cls", "gene", "freq"), measure.vars = c("b_expression", "b_miRNA", "b_CpG"),
           variable.name = "channel", value.name = "b")
hm[, channel := factor(c(b_expression = "Expr", b_miRNA = "miRNA", b_CpG = "CpG")[as.character(channel)], levels = c("Expr", "miRNA", "CpG"))]
hm[, cls := factor(cls, levels = c("LumA", "LumB", "HER2E", "Basal"))]
hm[, gl := sprintf("%s (%d/15)", gene, freq)]
hm[, gl := factor(gl, levels = rev(unique(gl)))]
pc <- ggplot(hm, aes(channel, gl, fill = b)) + geom_tile(colour = "white") +
  geom_text(aes(label = ifelse(b == 0, "", sprintf("%.2f", b))), size = 1.8) +
  scale_fill_gradient2(low = "#3C5488", mid = "white", high = "#E64B35", midpoint = 0) +
  facet_wrap(~cls, scales = "free_y", nrow = 1) +
  labs(x = NULL, y = NULL, fill = "log-odds\nper SD", title = "d. Sparse group lasso effect sizes (one-vs-rest; tile = mean log-odds per SD over 15 fits, blank = not selected)") + th

# ---- d. 해석 안정성: 겹 간 상위 50 유전자 Jaccard, PAM50 수
sv <- fread(file.path(g, "summary_shap_vs_sgl.csv"))
sv <- rbind(sv[, .(cls, method = "XGBoost SHAP", jaccard = jacc_top50_SHAP, pam50 = pam50_top50_SHAP)],
            sv[, .(cls, method = "Sparse GL", jaccard = jacc_top50_SGL, pam50 = pam50_top50_SGL)])
sv[, cls := factor(cls, levels = c("LumA", "LumB", "HER2E", "Basal"))]
pd <- ggplot(sv, aes(cls, jaccard, fill = method)) + geom_col(position = "dodge", width = 0.7) +
  geom_text(aes(label = pam50), position = position_dodge(width = 0.7), vjust = -0.4, size = 2) +
  scale_y_continuous(limits = c(0, 0.4)) +
  labs(x = NULL, y = "Mean Jaccard of top-50 genes across 15 fits", fill = NULL,
       title = "c. Stability of gene rankings",
       caption = "Number above bar = PAM50 genes in the top 50") + th + theme(legend.position = "bottom")

top_row <- plot_grid(pa, pb, pd, nrow = 1, rel_widths = c(1.2, 1, 1))
g5 <- plot_grid(top_row, pc, ncol = 1, rel_heights = c(1, 1.05))
for (ext in c("png", "pdf")) {
  if (ext == "png") ggsave(file.path(fig, "fig5_r7_extension.png"), g5, width = 180, height = 150, units = "mm", dpi = 600, type = "quartz")
  else ggsave(file.path(fig, "fig5_r7_extension.pdf"), g5, width = 180, height = 150, units = "mm")
}
cat("saved fig5_r7_extension\n")
