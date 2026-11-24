# %% 26_present_build.py — 발표용 인터랙티브 HTML 예시 빌드 (외부 요청 없음, 대시보드 data.json·core.js 재사용)
# 출력: results/brca_prelim/presentation/deck_v1.html (16:9 슬라이드) · story_v1.html (스크롤 스토리)
import subprocess, pathlib, re, sys
H = pathlib.Path(__file__).resolve().parent; OUT = H / "results/brca_prelim/presentation"; OUT.mkdir(exist_ok=True)
data = (H / "results/brca_prelim/dashboard/data.json").read_text().replace("</", "<\\/")
core = (H / "dashboard/core.js").read_text()
import pandas as pd, json
e1 = pd.read_csv(H / "results/brca_prelim/metrics_summary.csv").query("model == 'EN'").set_index("rep").f1_macro_mean.round(6).to_dict()
def build(tpl, js, name):
    subprocess.run(["node", "--check", str(H / "presentation" / js)], check=True)
    body = (H / "presentation" / tpl).read_text().replace("/*DATA*/", data).replace("/*E1*/", json.dumps(e1)).replace("/*CORE*/", core).replace("/*DECK*/", (H / "presentation" / js).read_text())
    assert not re.search(r"TCGA[.-][A-Z0-9]{2}[.-][A-Z0-9]{4}", body)
    assert not re.search(r"https?://", re.sub(r'xmlns="http://www.w3.org/2000/svg"', "", body)), "외부 주소 포함"
    (OUT / f"artifact_{name}.html").write_text(body)
    full = '<!doctype html>\n<html lang="ko"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1, viewport-fit=cover">\n' \
           + body.replace("<style>", "<style>\n[hidden]{display:none!important}", 1).replace("</style>", "</style>\n</head><body>", 1) + "\n</body></html>\n"
    (OUT / f"{name}.html").write_text(full); print(name, round(len(full) / 1e6, 2), "MB")
for t, j, n in [("deck_template.html", "deck.js", "deck_v1"), ("story_template.html", "story.js", "story_v1")]:
    if (H / "presentation" / t).exists(): build(t, j, n)
