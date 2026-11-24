# %% 06_viewer.py — 단일 HTML 결과 뷰어 (외부 요청 없음, 미리 계산한 요약만 담음)
# 사용: .venv/bin/python prelim/06_viewer.py [run_id]   출력: prelim/results/<run_id>/report.html
import sys, json, html
import numpy as np, pandas as pd
from sklearn.metrics import roc_curve, confusion_matrix
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import gainx as gx

run_id = sys.argv[1] if len(sys.argv) > 1 else "brca_prelim"
OUT = gx.ROOT / "prelim/results" / run_id
P = [f"p_{c}" for c in gx.CLASSES]
LAB = {"mrna": "R1 mRNA", "mirna": "R2 miRNA", "cpg": "R3 CpG", "concat": "R4 연결", "delta": "R5 δ 변환",
       "delta_fixed": "R5f 고정 δ", "delta_shuffled": "R6 셔플 δ", "channels": "R7 3채널", "residual": "R8 잔차", "delta_w": "R9 가중치 학습 δ",
       "mrna_cpg": "mRNA+CpG", "mrna_mirna": "mRNA+miRNA", "late_fusion": "후기 융합"}

oof = pd.read_csv(OUT / "oof_predictions.csv")
if (OUT / "oof_predictions_e7.csv").exists():        # E2 의 RF·XGB 는 E7 분류기 패널(같은 설정, 표현 4종)로 대체
    oof = oof[~oof.model.isin(["RF", "XGB"])]
for extra in ["oof_predictions_ann.csv", "oof_predictions_e3.csv", "oof_predictions_e5.csv", "oof_predictions_e6.csv", "oof_predictions_e7.csv"]:
    if (OUT / extra).exists():
        oof = pd.concat([oof, pd.read_csv(OUT / extra)], ignore_index=True)
oof["shuffle_seed"] = oof["shuffle_seed"].fillna(-1).astype(int)
base = oof[(oof.model == "EN") & oof.rep.isin(["mrna", "mirna", "cpg"])]
lf = base.groupby(["patient", "repeat", "fold", "y_true"], as_index=False)[P].mean()
lf["rep"], lf["model"], lf["shuffle_seed"] = "late_fusion", "LF", -1
oof = pd.concat([oof, lf[oof.columns]], ignore_index=True)
summ = pd.read_csv(OUT / "metrics_summary.csv")
con = pd.read_csv(OUT / "contrasts.csv")
dcat = pd.read_csv(OUT / "delta_by_category.csv")
fitlog = pd.read_csv(OUT / "fit_log.csv")

combos = []
for _, s in summ.iterrows():
    g = oof[(oof.rep == s.rep) & (oof.model == s.model) & (oof.repeat == 0)]
    if s.rep == "delta_shuffled":
        g = g[g.shuffle_seed == g.shuffle_seed.min()]
    y, pr = g.y_true.values, g[P].values
    roc = {}
    for k, c in enumerate(gx.CLASSES):
        fpr, tpr, _ = roc_curve(y == k, pr[:, k])
        idx = np.unique(np.linspace(0, len(fpr) - 1, min(len(fpr), 120)).astype(int))
        roc[c] = [[round(float(fpr[i]), 4), round(float(tpr[i]), 4)] for i in idx]
    combos.append(dict(
        rep=s.rep, model=s.model, label=f"{LAB.get(s.rep, s.rep)} · {s.model}",
        m={k: [round(float(s[f"{k}_mean"]), 4), round(float(s[f"{k}_std"]), 4)]
           for k in ["f1_macro", "balanced_acc", "auroc_macro", "brier", "accuracy"] + [f"f1_{c}" for c in gx.CLASSES]},
        cm=confusion_matrix(y, pr.argmax(1), labels=range(4)).tolist(), roc=roc))

n_class = oof[(oof.rep == "mrna") & (oof.model == "EN") & (oof.repeat == 0)].y_true.value_counts().sort_index()
DATA = dict(
    run_id=run_id, classes=gx.CLASSES, combos=combos,
    contrasts=con[["hypothesis", "contrast", "diff_f1_macro", "ci_low", "ci_high", "p_boot", "p_holm", "nb_p"]].round(4).to_dict("records"),
    class_n=[int(v) for v in n_class.values], delta_cat=dcat.round(4).to_dict("records"),
    noconv=int((~fitlog.converged.astype(bool)).sum()), n_fits=int(len(fitlog)))

page = r"""<!doctype html><html lang="ko"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>아형 분류 결과 뷰어</title><style>
:root{--bg:#fff;--fg:#1d2433;--muted:#5b6475;--line:#d9dee7;--card:#f6f8fb;--acc:#2f6fb0;--good:#2e8b57}
@media (prefers-color-scheme:dark){:root{--bg:#14171c;--fg:#e6e9ef;--muted:#9aa3b2;--line:#2c323c;--card:#1b2027;--acc:#6aa8e8;--good:#5cc28a}}
body{margin:0;background:var(--bg);color:var(--fg);font:14px/1.5 -apple-system,"Apple SD Gothic Neo","Pretendard",sans-serif}
main{max-width:1080px;margin:0 auto;padding:20px 16px 48px}h1{font-size:20px;margin:0 0 4px}h2{font-size:16px;margin:28px 0 8px}
.muted{color:var(--muted)}.row{display:flex;gap:16px;flex-wrap:wrap}.card{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:12px 14px;flex:1;min-width:280px}
select{font:inherit;padding:6px 8px;border-radius:8px;border:1px solid var(--line);background:var(--bg);color:var(--fg)}
table{border-collapse:collapse;width:100%;font-size:13px}th,td{border-bottom:1px solid var(--line);padding:5px 6px;text-align:right}th:first-child,td:first-child{text-align:left}
.kpi{font-size:22px;font-weight:700}.tbl-wrap{overflow-x:auto}svg text{fill:var(--fg);font-size:10px}
.hm td{text-align:center;cursor:pointer}.sel{outline:2px solid var(--acc)}
</style></head><body><main>
<h1>멀티오믹스 유방암 아형 분류 — 예비 결과 뷰어</h1>
<div class="muted" id="sub"></div>
<h2>조합 선택</h2>
<div class="row"><label>표현 <select id="rep"></select></label><label>학습 절차 <select id="model"></select></label></div>
<div class="row" style="margin-top:12px" id="kpis"></div>
<div class="row" style="margin-top:12px">
 <div class="card"><b>클래스별 ROC (반복 1)</b><svg id="roc" viewBox="0 0 260 230" width="100%"></svg></div>
 <div class="card"><b>혼동행렬 (반복 1, 행 = 실제, 열 = 예측)</b><div class="tbl-wrap"><table id="cm"></table></div>
  <b style="display:block;margin-top:10px">클래스별 F1 (반복 3개 평균 ± SD)</b><div class="tbl-wrap"><table id="cf1"></table></div></div>
</div>
<h2>표현 × 학습 절차 macro-F1 (칸을 누르면 선택)</h2><div class="tbl-wrap"><table class="hm" id="heat"></table></div>
<h2>사전 지정 대비 H1~H4 (Elastic-net, 환자 단위 짝지은 bootstrap)</h2><div class="tbl-wrap"><table id="con"></table></div>
<h2>δ 유전자 범주 (miRNA 이름 정리 후)</h2><div class="tbl-wrap"><table id="dcat"></table></div>
<p class="muted">지표는 반복마다 669명 전체 OOF 예측을 모아 계산한 값의 평균 ± SD(반복 3개)다. SD는 분할 변동 요약이며 표준오차가 아니다. 셔플 δ는 5개 시드의 점수 평균이며, ROC·혼동행렬은 첫 시드·첫 반복이다.</p>
</main><script>
const D=__DATA__;const C=D.classes,col=["#4e79a7","#f28e2b","#e15759","#59a14f"];
const f=(x,d=3)=>x==null?"–":Number(x).toFixed(d);const $=id=>document.getElementById(id);
$("sub").textContent=`실행 ${D.run_id} · 아형별 n ${C.map((c,i)=>c+" "+D.class_n[i]).join(" · ")} · EN 내부 적합 수렴 실패 ${D.noconv}/${D.n_fits} 작업`;
const reps=[...new Set(D.combos.map(c=>c.rep))];const labOf=r=>D.combos.find(c=>c.rep===r).label.split(" · ")[0];
reps.forEach(r=>$("rep").add(new Option(labOf(r),r)));
function models(){const r=$("rep").value,ms=D.combos.filter(c=>c.rep===r).map(c=>c.model);const cur=$("model").value;$("model").innerHTML="";ms.forEach(m=>$("model").add(new Option(m,m)));if(ms.includes(cur))$("model").value=cur;}
function draw(){const c=D.combos.find(x=>x.rep===$("rep").value&&x.model===$("model").value);if(!c)return;
 const k=[["macro-F1","f1_macro"],["Balanced acc","balanced_acc"],["macro AUROC","auroc_macro"],["Brier","brier"],["정확도","accuracy"]];
 $("kpis").innerHTML=k.map(([n,key])=>`<div class="card"><div class="muted">${n}</div><div class="kpi">${f(c.m[key][0])}</div><div class="muted">± ${f(c.m[key][1])}</div></div>`).join("");
 let s='<rect x="30" y="10" width="200" height="200" fill="none" stroke="currentColor" stroke-opacity=".3"/><line x1="30" y1="210" x2="230" y2="10" stroke="currentColor" stroke-opacity=".3" stroke-dasharray="3"/>';
 C.forEach((cl,i)=>{s+=`<polyline fill="none" stroke="${col[i]}" stroke-width="1.6" points="${c.roc[cl].map(([x,y])=>(30+200*x)+","+(210-200*y)).join(" ")}"/>`;s+=`<text x="150" y="${150+i*13}" fill="${col[i]}" style="fill:${col[i]}">${cl}</text>`;});
 s+='<text x="110" y="226">FPR</text><text x="2" y="110">TPR</text>';$("roc").innerHTML=s;
 const mx=Math.max(...c.cm.flat());$("cm").innerHTML="<tr><th></th>"+C.map(x=>`<th>${x}</th>`).join("")+"</tr>"+c.cm.map((r,i)=>`<tr><th>${C[i]}</th>`+r.map(v=>`<td style="background:rgba(47,111,176,${(v/mx*.6).toFixed(2)})">${v}</td>`).join("")+"</tr>").join("");
 $("cf1").innerHTML="<tr>"+C.map(x=>`<th>${x}</th>`).join("")+"</tr><tr>"+C.map(x=>`<td>${f(c.m["f1_"+x][0])} ± ${f(c.m["f1_"+x][1],2)}</td>`).join("")+"</tr>";
 document.querySelectorAll(".hm td[data-r]").forEach(td=>td.classList.toggle("sel",td.dataset.r===c.rep&&td.dataset.m===c.model));}
const ms=[...new Set(D.combos.map(c=>c.model))];
$("heat").innerHTML="<tr><th>표현</th>"+ms.map(m=>`<th>${m}</th>`).join("")+"</tr>"+reps.map(r=>`<tr><td>${labOf(r)}</td>`+ms.map(m=>{const c=D.combos.find(x=>x.rep===r&&x.model===m);if(!c)return"<td class='muted'>–</td>";const v=c.m.f1_macro[0];return`<td data-r="${r}" data-m="${m}" style="background:rgba(46,139,87,${Math.max(0,(v-.4)/.6*.7).toFixed(2)})">${f(v)}</td>`}).join("")+"</tr>").join("");
document.querySelectorAll(".hm td[data-r]").forEach(td=>td.onclick=()=>{$("rep").value=td.dataset.r;models();$("model").value=td.dataset.m;draw();});
$("con").innerHTML="<tr><th>가설</th><th>대비</th><th>차이</th><th>95% 구간</th><th>bootstrap p</th><th>Holm p</th><th>보조 보정 t p</th></tr>"+D.contrasts.map(x=>`<tr><td>${x.hypothesis}</td><td style="text-align:left">${x.contrast}</td><td>${f(x.diff_f1_macro)}</td><td>[${f(x.ci_low)}, ${f(x.ci_high)}]</td><td>${f(x.p_boot,4)}</td><td>${f(x.p_holm,4)}</td><td>${f(x.nb_p,4)}</td></tr>`).join("");
$("dcat").innerHTML="<tr><th>범주</th><th>유전자 수</th><th>δ 평균</th><th>환자 간 SD</th></tr>"+D.delta_cat.map(x=>`<tr><td>${x.category}</td><td>${x.n_genes}</td><td>${f(x.delta_mean)}</td><td>${f(x.delta_between_patient_sd)}</td></tr>`).join("");
$("rep").onchange=()=>{models();draw();};$("model").onchange=draw;$("rep").value="delta";models();draw();
</script></body></html>"""
(OUT / "report.html").write_text(page.replace("__DATA__", json.dumps(DATA, ensure_ascii=False)), encoding="utf-8")
print("저장:", OUT / "report.html", f"{(OUT / 'report.html').stat().st_size / 1024:.0f} KB")
