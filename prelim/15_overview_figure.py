# %% 15_overview_figure.py — 학술지 형식 연구 개요 그림 (Fig. 1 | Study overview)
# 180 mm 폭, Arial, NPG 팔레트, 패널 a–f. 가정 점검 패널(c)은 실제 자료의 짝별 상관 분포를 쓴다.
import pathlib, numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch, FancyArrowPatch, Circle
from matplotlib.colors import LinearSegmentedColormap

ROOT = pathlib.Path(__file__).resolve().parent
RES = ROOT / "results/brca_prelim"
OUT = RES / "figures"
plt.rcParams.update({"font.family": "Arial", "font.size": 6, "axes.linewidth": 0.5,
                     "pdf.fonttype": 42, "svg.fonttype": "none"})
NAVY, RED, CYAN, TEAL, SALMON, LAV, MINT, BROWN = "#3C5488", "#E64B35", "#4DBBD5", "#00A087", "#F39B7F", "#8491B4", "#91D1C2", "#7E6148"
GRAY, LGRAY = "#6E6E6E", "#D9D9D9"
SUB = [NAVY, CYAN, RED, TEAL]                      # LumA, LumB, HER2E, Basal
HEAT = LinearSegmentedColormap.from_list("h", ["#3C5488", "#F7F7F7", "#E64B35"])
rng = np.random.default_rng(7)

W, H = 180, 118                                     # mm
fig = plt.figure(figsize=(W / 25.4, H / 25.4))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")


def t(x, y, s, **k):
    k.setdefault("fontsize", 6); k.setdefault("color", "black")
    ax.text(x, y, s, **k)


def panel(x, y, letter, title):
    t(x, y, letter, fontsize=9, weight="bold", va="top")
    t(x + 4, y - 0.4, title, fontsize=7, weight="bold", va="top")


def heat(x, y, w, h, nr, nc, seed, block=True):
    r = np.random.default_rng(seed)
    m = r.normal(size=(nr, nc))
    if block:                                       # 아형 구조가 보이도록 열 블록에 평균 이동
        cut = np.cumsum([0, 7, 3, 1, 3]) * nc // 14
        for j in range(4):
            m[: nr // 2, cut[j]:cut[j + 1]] += (j - 1.5) * 0.8
    ax.imshow(m, cmap=HEAT, vmin=-2.5, vmax=2.5, extent=(x, x + w, y, y + h), aspect="auto", interpolation="nearest", zorder=2)
    ax.add_patch(Rectangle((x, y), w, h, fill=False, lw=0.5, ec="black", zorder=3))


def arrow(x1, y1, x2, y2, c="black", lw=0.6, ms=6, ls="-"):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=ms, lw=lw, color=c, linestyle=ls))


def labelbar(x, y, w, h):
    frac = np.array([393, 124, 38, 114]) / 669
    xx = x
    for f, c in zip(frac, SUB):
        ax.add_patch(Rectangle((xx, y), w * f, h, fc=c, ec="none", zorder=2)); xx += w * f
    ax.add_patch(Rectangle((x, y), w, h, fill=False, lw=0.5, zorder=3))


# ======================= a. 자료 =======================
panel(2, 116, "a", "Data: TCGA-BRCA (n = 669)")
HX, HW = 14, 26
labelbar(HX, 104.5, HW, 2.0); t(HX - 1.2, 105.5, "PAM50", ha="right", va="center", fontsize=5.3)
heat(HX, 92, HW, 11.5, 16, 56, 1); t(HX - 1.2, 97.75, "mRNA\n24,117", ha="right", va="center", fontsize=5.3, linespacing=1.1)
heat(HX, 86.5, HW, 4.5, 6, 56, 2); t(HX - 1.2, 88.75, "miRNA\n328", ha="right", va="center", fontsize=5.3, linespacing=1.1)
heat(HX, 76, HW, 9.5, 12, 56, 3); t(HX - 1.2, 80.75, "CpG\n17,694", ha="right", va="center", fontsize=5.3, linespacing=1.1)
t(HX + HW / 2, 74.6, "669 patients", ha="center", va="top", fontsize=5, color=GRAY)
for i, (lab, n) in enumerate(zip(["Luminal A", "Luminal B", "HER2-enriched", "Basal-like"], [393, 124, 38, 114])):
    xx, yy = HX - 10 + (i % 2) * 18, 69.6 - (i // 2) * 3.0
    ax.add_patch(Rectangle((xx, yy - 0.8), 1.6, 1.6, fc=SUB[i], ec="none"))
    t(xx + 2.2, yy, f"{lab} {n}", va="center", fontsize=4.6)
# 사전 조절 네트워크
mx, gx_, cx = 45, 50.5, 56
t(gx_, 110.4, "Regulatory prior", ha="center", fontsize=5.3, weight="bold")
for x_, lab, c in [(mx, "miRNA", RED), (gx_, "gene", NAVY), (cx, "CpG", TEAL)]:
    t(x_, 106.8, lab, ha="center", fontsize=4.6, color=c)
gy = np.linspace(80, 103, 6); my = np.linspace(91, 103, 3); cy = np.linspace(80, 92, 3)
for a, b in [(0, 5), (0, 3), (1, 4), (1, 2), (2, 3), (2, 0)]:
    ax.plot([mx, gx_], [my[a], gy[b]], lw=0.4, color=RED, alpha=0.8, zorder=1)
for a, b in [(0, 0), (1, 1), (1, 2), (2, 4)]:
    ax.plot([cx, gx_], [cy[a], gy[b]], lw=0.4, color=TEAL, alpha=0.8, zorder=1)
for yy in gy: ax.add_patch(Circle((gx_, yy), 0.95, fc=NAVY, ec="none", zorder=3))
for yy in my: ax.add_patch(Rectangle((mx - 0.9, yy - 0.9), 1.8, 1.8, fc=RED, ec="none", zorder=3))
for yy in cy: ax.add_patch(Rectangle((cx - 0.9, yy - 0.9), 1.8, 1.8, fc=TEAL, ec="none", zorder=3))
t(gx_, 75.6, "28,089 miRNA–gene\n10,513 CpG–gene pairs", ha="center", va="top", fontsize=4.6, linespacing=1.2)

# ======================= b. 표현 =======================
panel(62, 116, "b", "Input representations")
def mat(x, y, w, h, c, a=0.85):
    ax.add_patch(Rectangle((x, y), w, h, fc=c, ec="black", lw=0.5, alpha=a, zorder=2))
def cap(x, y, title, sub):
    t(x, y, title, ha="center", va="top", fontsize=5.4, weight="bold")
    t(x, y - 2.7, sub, ha="center", va="top", fontsize=4.5, color=GRAY, linespacing=1.2)
C1, C2 = 76, 105                                      # 두 열의 중심
# R1
mat(C1 - 5, 95, 10, 11, NAVY); cap(C1, 93.6, "R1  mRNA", "log(1+E), 2,000 genes")
# R4
mat(C2 - 9, 95, 7.5, 11, NAVY); mat(C2 - 1.5, 95, 2.6, 11, RED); mat(C2 + 1.1, 95, 7.5, 11, TEAL)
cap(C2, 93.6, "R4  Concatenation", "[mRNA | miRNA | CpG]")
# R5
mat(C1 - 10, 73.5, 7, 11, NAVY); t(C1, 79, "×", ha="center", va="center", fontsize=8)
for k in range(7): ax.add_patch(Rectangle((C1 + 3 + k, 73.5), 1, 11, fc=HEAT(0.12 + 0.11 * k), ec="none", zorder=2))
ax.add_patch(Rectangle((C1 + 3, 73.5), 7, 11, fill=False, lw=0.5, zorder=3))
t(C1 - 6.5, 85.6, "E", ha="center", fontsize=5.3); t(C1 + 6.5, 85.6, "δ", ha="center", fontsize=5.3)
cap(C1, 72.1, "R5  GAIN-BRCA δ", "log(1 + δ·E),  δ = (δ$_{miRNA}$ + δ$_{CpG}$)/2\nf(x) = (1+x)$^{-2.16}$ per regulator")
# R7
for k in range(6):
    xk = C2 - 9 + k * 2.4
    for j, c in enumerate([TEAL, RED, NAVY]):
        ax.add_patch(Rectangle((xk, 73.5 + j * 3.67), 2.0, 3.67, fc=c, ec="black", lw=0.35, alpha=0.85, zorder=2))
for j, (lab, c) in enumerate([("linked CpG", TEAL), ("linked miRNA", RED), ("expression", NAVY)]):
    t(C2 + 5.8, 75.3 + j * 3.67, lab, fontsize=4.4, va="center", color=c)
cap(C2, 72.1, "R7  Channel separation", "per gene: log E, mean linked miRNA,\nmedian linked CpG")
t(64, 63.6, "Controls: shuffled δ (×5) · fixed δ · residual · learned-weight δ · omics ablations",
  fontsize=4.6, color=GRAY, va="center")

# ======================= c. 가정 점검 (실제 자료) =======================
panel(122, 116, "c", "Testing GAIN-BRCA assumptions")
pairs = {n: pd.read_csv(RES / f"assump_pairs_{n}.csv.gz") for n in ["miRNA", "CpG"]}
v2 = pd.read_csv(RES / "assump_A1A2_v2.csv").set_index("regulator")
for i, (n, col) in enumerate([("miRNA", RED), ("CpG", TEAL)]):
    iax = fig.add_axes([(127 + i * 26.5) / W, 82 / H, 22 / W, 22 / H])
    bins = np.linspace(-0.6, 0.6, 61)
    iax.hist(pairs[n].rho_random, bins=bins, density=True, histtype="stepfilled", color=LGRAY, lw=0)
    iax.hist(pairs[n].rho, bins=bins, density=True, histtype="step", color=col, lw=0.8)
    iax.axvline(0, color="black", lw=0.4, ls=(0, (2, 2)))
    iax.set_xlim(-0.6, 0.6); iax.set_yticks([]); iax.set_xticks([-0.5, 0, 0.5])
    iax.tick_params(labelsize=4.5, length=1.5, width=0.4, pad=1)
    for s in ["top", "right", "left"]: iax.spines[s].set_visible(False)
    iax.set_title(f"A{1 + i}: {n}–gene pairs", fontsize=5.3, pad=2)
    iax.set_xlabel("Spearman ρ", fontsize=4.8, labelpad=1)
    r = v2.loc[n]
    iax.text(0.02, 0.97, f"adjusted\nmedian {r.adj_median_rho:.3f}\nnull {r.null_mean:.3f}", transform=iax.transAxes,
             ha="left", va="top", fontsize=4.2, linespacing=1.15)
ax.plot([127, 129.5], [74.2, 74.2], color=RED, lw=0.8); ax.plot([129.5, 132], [74.2, 74.2], color=TEAL, lw=0.8)
t(133, 74.2, "annotated pairs", fontsize=4.6, va="center")
ax.add_patch(Rectangle((151, 73.4), 2.4, 1.6, fc=LGRAY, ec="none")); t(154.2, 74.2, "expression-matched random", fontsize=4.6, va="center")
t(127, 70.4, "A3 decay exponent · A4 1:1 weighting · A5 gain of δ over\nshuffled δ · A6 ADASYN — evaluated inside cross-validation",
  fontsize=4.6, va="top", color=GRAY, linespacing=1.25)

# ======================= d. 분류기 =======================
panel(2, 56, "d", "Classifiers (15)")
groups = [("Paper baselines", NAVY, "Logistic regression · KNN (k = 4)\nRandom forest · DNN 300–100–25"),
          ("Penalized regression", TEAL, "Ridge · Lasso · Elastic net\nSCAD · MCP · Logistic on 50 PCs"),
          ("Bagging", LAV, "Bagged trees · Random forest (500)"),
          ("Boosting", SALMON, "AdaBoost · Gradient boosting · XGBoost")]
yy = 50.5
for name, c, items in groups:
    nl = items.count("\n") + 1; h = 4.2 + 2.7 * nl
    ax.add_patch(FancyBboxPatch((4, yy - h), 41, h, boxstyle="round,pad=0,rounding_size=1", fc="white", ec=c, lw=0.7))
    ax.add_patch(Rectangle((4, yy - h), 1.2, h, fc=c, ec="none"))
    t(6.8, yy - 1.9, name, fontsize=5.3, weight="bold", color=c, va="center")
    t(6.8, yy - 4.0, items, fontsize=4.8, va="top", linespacing=1.3)
    yy -= h + 1.8
t(24.5, yy - 0.6, "GAIN-BRCA = R5 δ + DNN", fontsize=5.2, weight="bold", ha="center", color=RED)

# ======================= e. 평가 =======================
ex = 52
panel(ex - 2, 56, "e", "Leakage-free evaluation")
ey = 45
t(ex, ey + 4.6, "Outer: stratified 5-fold × 3 repeats (identical splits for all models)", fontsize=4.9)
for r in range(3):
    for f in range(5):
        c = RED if f == (r + 1) % 5 else "#C9D3E6"
        ax.add_patch(Rectangle((ex + f * 6.0, ey + 0.4 - r * 3.1), 5.8, 2.5, fc=c, ec="white", lw=0.5))
    t(ex + 31, ey + 1.65 - r * 3.1, f"repeat {r + 1}", fontsize=4.5, va="center", color=GRAY)
ax.add_patch(Rectangle((ex + 43, ey + 0.8), 2.2, 1.5, fc="#C9D3E6", ec="none")); t(ex + 46, ey + 1.55, "train", fontsize=4.5, va="center")
ax.add_patch(Rectangle((ex + 43, ey - 1.6), 2.2, 1.5, fc=RED, ec="none")); t(ex + 46, ey - 0.85, "test", fontsize=4.5, va="center")
arrow(ex + 12, ey - 6.0, ex + 12, ey - 9.0)
t(ex, ey - 10.8, "Inner: stratified 3-fold on each outer training set", fontsize=4.9)
for f in range(3):
    for g in range(3):
        c = SALMON if g == f else "#E3E8F2"
        ax.add_patch(Rectangle((ex + g * 7.8, ey - 14.4 - f * 2.5), 7.6, 2.0, fc=c, ec="white", lw=0.5))
t(ex + 25, ey - 16.0, "choose hyperparameters\nDesign B: also choose representation", fontsize=4.6, va="center", linespacing=1.2)
t(ex, ey - 23.4, "Refit on outer training set → predict the outer test fold once", fontsize=4.8)
t(ex, ey - 26.4, "Fitted in training folds only: gene/CpG selection, scaling,\nresidual coefficients, ADASYN, tuning",
  fontsize=4.6, va="top", color=GRAY, linespacing=1.25)
t(ex, ey - 32.6, "Metrics: macro-F1 · MCC · AUROC · AUPRC · Brier · log loss · ECE", fontsize=4.8, va="top")
t(ex, ey - 35.6, "Inference: patient-level paired bootstrap · Holm correction", fontsize=4.8, va="top")

# ======================= f. 교차 검수·산출물 =======================
fx = 124
panel(fx - 2, 56, "f", "Independent replication and output")
ax.add_patch(FancyBboxPatch((fx + 9, 47.6), 32, 3.6, boxstyle="round,pad=0,rounding_size=0.8", fc="#F2F2F2", ec=GRAY, lw=0.5))
t(fx + 25, 49.4, "Common analysis brief", ha="center", va="center", fontsize=4.9)
for i, (who, c) in enumerate([("Implementation 1\n(Claude)", NAVY), ("Implementation 2\n(Codex)", TEAL)]):
    ax.add_patch(FancyBboxPatch((fx + 3 + i * 25, 37.4), 19, 7.2, boxstyle="round,pad=0,rounding_size=1", fc="white", ec=c, lw=0.7))
    t(fx + 12.5 + i * 25, 41, who, ha="center", va="center", fontsize=4.8, color=c, linespacing=1.15)
arrow(fx + 18, 47.4, fx + 13, 44.8); arrow(fx + 32, 47.4, fx + 37, 44.8)
arrow(fx + 12.5, 37.2, fx + 21, 33.6); arrow(fx + 37.5, 37.2, fx + 29, 33.6)
ax.add_patch(FancyBboxPatch((fx + 8, 29.4), 34, 4, boxstyle="round,pad=0,rounding_size=0.8", fc="white", ec="black", lw=0.5))
t(fx + 25, 31.4, "Compare estimates and assumptions", ha="center", va="center", fontsize=4.8)
arrow(fx + 25, 29.2, fx + 25, 26.4)
wx, wy, ww, wh = fx + 2, 2.5, 46, 23.5
ax.add_patch(FancyBboxPatch((wx, wy), ww, wh, boxstyle="round,pad=0,rounding_size=1", fc="white", ec="black", lw=0.6))
ax.add_patch(Rectangle((wx, wy + wh - 3.2), ww, 3.2, fc="#E8ECF4", ec="none"))
for k, c in enumerate([RED, SALMON, TEAL]): ax.add_patch(Circle((wx + 2 + k * 2, wy + wh - 1.6), 0.55, fc=c, ec="none"))
t(wx + ww / 2, wy + wh - 1.6, "GAIN-X report", ha="center", va="center", fontsize=4.9, weight="bold")
t(wx + ww / 2, wy + 17.4, "config → data checks → assumption tests → CV → HTML", ha="center", fontsize=4.3, color=GRAY)
for k, (lab, v, c) in enumerate([("knowledge prior", 0.81, NAVY), ("random prior", 0.80, LGRAY), ("concatenation", 0.85, TEAL)]):
    yb = wy + 12.2 - k * 3.6
    ax.add_patch(Rectangle((wx + 18, yb), (v - 0.70) * 140, 2.5, fc=c, ec="none"))
    t(wx + 17, yb + 1.25, lab, ha="right", va="center", fontsize=4.5)
t(wx + 18, wy + 1.5, "macro-F1 (schematic)", fontsize=4.2, color=GRAY)

OUT.mkdir(parents=True, exist_ok=True)
for ext in ["pdf", "png"]:
    fig.savefig(OUT / f"fig1_overview.{ext}", dpi=600)
print("saved", OUT / "fig1_overview.png")
