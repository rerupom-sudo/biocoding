# %% 13_procedure_figure.py — 전체 연구 절차 도식 (matplotlib, Pretendard)
# 출력: prelim/results/brca_prelim/figures/fig0_procedure.{png,pdf}
import pathlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

FONT_DIR = pathlib.Path.home() / "Library/Fonts"
for w in ["Regular", "Medium", "SemiBold", "Bold", "ExtraBold"]:
    f = FONT_DIR / f"Pretendard-{w}.otf"
    if f.exists():
        fm.fontManager.addfont(str(f))
plt.rcParams["font.family"] = "Pretendard"

NAVY, TILE, CORAL, YELLOW, GREEN, GRAY = "#1F3A5F", "#E8EFF7", "#E8735A", "#F6C445", "#4E9F6E", "#6B7280"
OUT = pathlib.Path(__file__).resolve().parent / "results/brca_prelim/figures"
fig, ax = plt.subplots(figsize=(16, 9.6))
ax.set_xlim(0, 160); ax.set_ylim(0, 96); ax.axis("off")


def box(x, y, w, h, title, body, fill=TILE, edge=NAVY, num=None, tcol=NAVY):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.8",
                                fc=fill, ec=edge, lw=1.8))
    ty = y + h - 3.2
    if num:
        ax.add_patch(plt.Circle((x + 3.2, ty), 2.1, color=edge, zorder=3))
        ax.text(x + 3.2, ty, num, ha="center", va="center", color="white", fontsize=11, weight="bold", zorder=4)
        ax.text(x + 6.4, ty, title, ha="left", va="center", fontsize=13, weight="bold", color=tcol)
    else:
        ax.text(x + 2, ty, title, ha="left", va="center", fontsize=13, weight="bold", color=tcol)
    ax.text(x + 2, ty - 3.4, body, ha="left", va="top", fontsize=9.6, color="#1d2433", linespacing=1.45)


def arrow(x1, y1, x2, y2, col=NAVY, style="-|>", ls="-"):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle=style, mutation_scale=16, lw=1.8,
                                 color=col, linestyle=ls, shrinkA=2, shrinkB=2))


ax.text(80, 93.5, "생물학 지식을 넣은 멀티오믹스 AI는 정말 생물학 덕분에 잘 맞추는가?", ha="center",
        fontsize=19, weight="bold", color=NAVY)
ax.text(80, 89.6, "GAIN-BRCA 확장 연구 절차 — 가정 점검 · 대안 모형 비교 · 분석 도구(GAIN-X)", ha="center",
        fontsize=12.5, color=GRAY)

# 1행: 자료 → 선행 논문 재현
box(3, 66, 46, 19, "자료 수집·점검", "TCGA-BRCA 669명 (Zenodo 15175435)\nmRNA 24,117 · miRNA 328 · CpG 17,694\nPAM50 4아형 · 조절 관계(miRNA 28,089쌍, CpG 10,513쌍)\nID 정렬 · 라벨 · 단위 · miRNA 이름 정규화", num="1")
box(57, 66, 46, 19, "선행 논문 이해·재현", "GAIN-BRCA: δ 변환 × DNN(300-100-25)\n공개 코드 동작 8가지 확인 (miRNA 7개만 사용 등)\n공개 코드 재현: 정확도 평균 0.805, 최고 겹 0.910\n(논문 보고 0.92 = 최고 겹 수준)", num="2")
box(111, 66, 46, 19, "연구 질문·가설", "H1 δ vs mRNA · H2 δ vs 셔플 δ\nH3 연결 vs mRNA · H4 δ vs 연결\n판정: 95% 구간 하한 > 0\n지지 / 부합하지 않음 / 근거 불충분", num="3")
arrow(49.6, 75.5, 56.4, 75.5); arrow(103.6, 75.5, 110.4, 75.5)

# 2행: 두 트랙
box(3, 31, 46, 30, "트랙 A · 가정 점검 (목적 1)", "A1 miRNA–표적 음의 관계\nA2 CpG 메틸화–발현 음의 관계\nA3 억제 크기 f(x) = (1+x)^−2.16\nA4 miRNA·CpG 1:1 무게\nA5 δ의 예측 이득 · A6 ADASYN\n보정 상관(아형·기관) + 맞춘 무작위 대조\n측정 신뢰도 민감도", fill="#FDF1EC", edge=CORAL, num="4", tcol="#9C3D27")
box(57, 31, 46, 30, "트랙 B · 표현 × 분류기 (목적 2)", "표현: R1 mRNA · R4 연결 · R5 δ · R7 채널 분리\n대조: 고정 δ · 셔플 δ ×5 · 잔차 · 무게 학습 δ\n분류기 15종\n· 논문 기준선: LR · KNN · RF · DNN\n· 회귀: 고전 LR · Ridge · Lasso · EN · SCAD · MCP\n· Bagging · RF / Boosting: AdaBoost · GBM · XGBoost", num="5")
box(111, 31, 46, 30, "검증 설계 (누수 방지)", "외부: 층화 5겹 × 3반복 (모든 조합 같은 분할)\n내부: 층화 3겹으로 하이퍼파라미터 선택\n설계 A 표현 고정 / 설계 B 중첩(표현까지 선택)\n유전자·CpG 선택, 표준화, 잔차 회귀,\nADASYN을 훈련 겹 안에서만 적합", fill="#FFF8E1", edge="#B8860B", num="6", tcol="#7A5A00")
arrow(26, 65.4, 26, 61.6); arrow(80, 65.4, 80, 61.6); arrow(134, 65.4, 134, 61.6); arrow(103.6, 46.5, 110.4, 46.5, style="<|-|>")

# 3행: 통계·교차 검수 → 산출물
box(3, 3, 46, 23, "지표·통계", "macro-F1 · 정확도 · MCC · kappa\nAUROC · AUPRC(HER2 포함)\nlog loss · Brier · ECE · 클래스별 F1\n환자 단위 짝지은 bootstrap · Holm\n보조: Nadeau–Bengio 보정 t", num="7")
box(57, 3, 46, 23, "교차 검수 (Claude × Codex)", "같은 브리프로 독립 구현·실행\n결과·가정 비교표 → 차이 원인 추적\nCodex 방법론·코드 검토 (읽기 전용)\n최종안은 연구자가 판단", fill="#EEF6F1", edge=GREEN, num="8", tcol="#2F6B47")
box(111, 3, 46, 23, "산출물·다음 단계", "GAIN-X: 설정 파일 → 자동 보고서\n“조절 관계 vs 무작위” 비교 · HTML 뷰어\n2026-12 학술제 포스터\n2027-2학기 캡스톤 디자인 경진대회\n(새 모형 GAIN-L, 다암종 LGG·UCEC·STAD)", fill="#EAF2FB", edge=NAVY, num="9")
arrow(26, 30.4, 26, 26.6, col=CORAL); arrow(80, 30.4, 80, 26.6); arrow(134, 30.4, 134, 26.6, col="#B8860B")
arrow(49.6, 14.5, 56.4, 14.5); arrow(103.6, 14.5, 110.4, 14.5)

OUT.mkdir(parents=True, exist_ok=True)
for ext in ["png", "pdf"]:
    fig.savefig(OUT / f"fig0_procedure.{ext}", dpi=300, bbox_inches="tight", facecolor="white")
print("저장:", OUT / "fig0_procedure.png")
