# %% 14_label_codex_figure.py — Codex 가 그린 아이콘 도식(글자 없음)에 번호 배지·단계 설명·제목을 얹는다 (Pretendard)
import pathlib, sys
from PIL import Image, ImageDraw, ImageFont
SRC = pathlib.Path(sys.argv[1]); DST = pathlib.Path(sys.argv[2])
F = pathlib.Path.home() / "Library/Fonts"
font = lambda w, s: ImageFont.truetype(str(F / f"Pretendard-{w}.otf"), s)
NAVY, GRAY, CORAL = (31, 58, 95), (90, 98, 112), (232, 115, 90)
icon = Image.open(SRC).convert("RGB")
W, H = icon.size
TOP, RIGHT = 120, 700
canvas = Image.new("RGB", (W + RIGHT, H + TOP), "white")
canvas.paste(icon, (0, TOP))
d = ImageDraw.Draw(canvas)
d.text(((W + RIGHT) // 2, 40), "생물학 지식을 넣은 멀티오믹스 AI는 정말 생물학 덕분에 잘 맞추는가?", fill=NAVY, font=font("Bold", 40), anchor="mm")
d.text(((W + RIGHT) // 2, 88), "GAIN-BRCA 확장 연구 절차 — 가정 점검 · 대안 모형 비교 · 분석 도구(GAIN-X)", fill=GRAY, font=font("Medium", 25), anchor="mm")
# 타일 좌상단(원본 좌표) 추정: 열 235/620/1010, 행 45/378/712
cols, rows = [235, 620, 1010], [45, 378, 712]
for i in range(9):
    x, y = cols[i % 3] + 26, rows[i // 3] + TOP + 26
    d.ellipse([x - 22, y - 22, x + 22, y + 22], fill=CORAL if i == 3 else NAVY)
    d.text((x, y), str(i + 1), fill="white", font=font("Bold", 26), anchor="mm")
steps = [("자료 수집·점검", "TCGA-BRCA 669명, mRNA·miRNA·메틸화"),
         ("선행 논문 이해·재현", "GAIN-BRCA 공개 코드 동작 확인·재현"),
         ("연구 질문·가설", "H1~H4, 판정 기준 사전 고정"),
         ("가정 점검 (목적 1)", "A1~A6: 조절 관계·변환식·가중·증강"),
         ("표현 × 분류기 (목적 2)", "표현 4종+대조군 × 분류기 15종"),
         ("검증 설계", "외부 5겹×3반복, 내부 3겹, 중첩 교차검증"),
         ("지표·통계", "F1·AUROC·AUPRC·MCC·Brier·ECE, bootstrap"),
         ("교차 검수", "Claude × Codex 독립 구현·결과 비교"),
         ("산출물·다음 단계", "GAIN-X 보고서·뷰어 → 학술제 → 경진대회")]
x0, y = W + 30, TOP + 40
for i, (t, s) in enumerate(steps):
    d.ellipse([x0, y, x0 + 40, y + 40], fill=CORAL if i == 3 else NAVY)
    d.text((x0 + 20, y + 20), str(i + 1), fill="white", font=font("Bold", 22), anchor="mm")
    d.text((x0 + 58, y + 2), t, fill=NAVY, font=font("Bold", 27))
    d.text((x0 + 58, y + 40), s, fill=GRAY, font=font("Medium", 20))
    y += 103
d.text((W + RIGHT - 20, H + TOP - 18), "일러스트: AI 생성(Codex).", fill=GRAY, font=font("Regular", 16), anchor="rb")
canvas.save(DST, dpi=(300, 300))
print("저장:", DST, canvas.size)
