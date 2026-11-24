# %% 25_dashboard_build.py — 대시보드 단일 HTML 빌드 (외부 요청 없음)
# 입력: dashboard/template.html · core.js · ui.js, results/brca_prelim/dashboard/data.json (24번)
# 출력: results/brca_prelim/dashboard/BRCA_subtype_dashboard_v1.html (오프라인·노션 첨부용, 완전한 문서)
#       results/brca_prelim/dashboard/artifact_v1.html (공유 링크용 본문)
# 점검: node 로 가상 환자 6명 JS = 파이썬, ui.js·core.js 문법 검사, 환자 ID 문자열 없음
import subprocess, sys, pathlib, re
H = pathlib.Path(__file__).resolve().parent; OUT = H / "results/brca_prelim/dashboard"; V = sys.argv[1] if len(sys.argv) > 1 else "v1"
data = (OUT / "data.json").read_text()
core, ui = (H / "dashboard/core.js").read_text(), (H / "dashboard/ui.js").read_text()
for f in ["core.js", "ui.js"]:
    subprocess.run(["node", "--check", str(H / "dashboard" / f)], check=True)
r = subprocess.run(["node", str(H / "dashboard/check.js"), str(H / "dashboard/core.js"), str(OUT / "data.json")], capture_output=True, text=True)
print("node 점검", r.stdout.strip()); assert r.returncode == 0
body = (H / "dashboard/template.html").read_text()
body = body.replace("/*DATA*/", data.replace("</", "<\\/")).replace("/*CORE*/", core).replace("/*UI*/", ui)
assert not re.search(r"TCGA[.-][A-Z0-9]{2}[.-][A-Z0-9]{4}", body), "환자 ID 포함"
assert not re.search(r"https?://", re.sub(r'xmlns="http://www.w3.org/2000/svg"', "", body)), "외부 주소 포함"
(OUT / f"artifact_{V}.html").write_text(body)
full = '<!doctype html>\n<html lang="ko"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1, viewport-fit=cover">\n' \
       + body.replace("<style>", "<style>\n[hidden]{display:none!important}", 1).replace("</style>", "</style>\n</head><body>", 1) + "\n</body></html>\n"
(OUT / f"BRCA_subtype_dashboard_{V}.html").write_text(full)
print("완료", round(len(full) / 1e6, 2), "MB")
