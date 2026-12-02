// ui.js — 대시보드 화면. 모든 수치는 data.json(집계)에서 읽는다.
const D = JSON.parse(document.getElementById("data").textContent);
const M = D.model, CL = D.meta.classes;
const CLC = ["var(--lumA)", "var(--lumB)", "var(--her2)", "var(--basal)"];
const CHN = ["발현", "miRNA", "CpG"], CHC = ["var(--chan-e)", "var(--chan-m)", "var(--chan-c)"];
const MET = [
  ["f1_macro", "macro-F1", 1], ["balanced_acc", "균형 정확도", 1], ["accuracy", "정확도", 1], ["mcc", "MCC", 1],
  ["kappa", "Cohen κ", 1], ["auroc_macro", "AUROC", 1], ["auprc_macro", "AUPRC", 1], ["auprc_HER2E", "AUPRC (HER2E)", 1],
  ["f1_LumA", "F1 LumA", 1], ["f1_LumB", "F1 LumB", 1], ["f1_HER2E", "F1 HER2E", 1], ["f1_Basal", "F1 Basal", 1],
  ["log_loss", "log loss", -1], ["brier", "Brier", -1], ["ece", "ECE", -1]];
const METL = Object.fromEntries(MET.map(m => [m[0], m[1]])), METD = Object.fromEntries(MET.map(m => [m[0], m[2]]));
const REPL = { channels: "R7 채널 분리", concat: "R4 연결", mrna: "R1 mRNA", delta: "R5 δ" };
const $ = s => document.querySelector(s);
const esc = s => String(s).replace(/[&<>"]/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
const f3 = v => v == null ? "–" : (+v).toFixed(3), f2 = v => v == null ? "–" : (+v).toFixed(2);
const sgn = v => (v > 0 ? "+" : v < 0 ? "−" : "") + Math.abs(v).toFixed(3);
const byId = Object.fromEntries(D.models.map(m => [m.id, m]));
const GAIN = byId["n_GAIN"];

// ---------- SVG 도우미
function lin(d0, d1, r0, r1) { const k = (r1 - r0) / ((d1 - d0) || 1); const f = v => r0 + (v - d0) * k; f.inv = p => d0 + (p - r0) / k; return f; }
function ticks(a, b, n) { const st = Math.pow(10, Math.floor(Math.log10((b - a) / n))); const err = (b - a) / n / st; const step = st * (err >= 5 ? 10 : err >= 2 ? 5 : err >= 1.5 ? 2 : 1); const out = []; for (let v = Math.ceil(a / step) * step; v <= b + 1e-9; v += step) out.push(+v.toFixed(10)); return out; }
function svgWrap(w, h, inner, label) { return `<svg viewBox="0 0 ${w} ${h}" width="${w}" role="img" aria-label="${esc(label || "")}">${inner}</svg>`; }
function legend(items) { return `<div class="legend">${items.map(([c, t]) => `<span><i style="background:${c}"></i>${esc(t)}</span>`).join("")}</div>`; }

// Keep fixed navigation outside the content area, including wrapped mobile headers.
const topHeader = document.querySelector('header.top');
function syncHeaderSpace() {
  document.documentElement.style.setProperty('--header-height', `${Math.ceil(topHeader.getBoundingClientRect().height)}px`);
}
new ResizeObserver(syncHeaderSpace).observe(topHeader);
syncHeaderSpace();

// ---------- 탭
const RENDER = {}; const done = {};
function show(tab) {
  document.querySelectorAll("nav.tabs button").forEach(b => b.setAttribute("aria-selected", b.dataset.tab === tab));
  document.querySelectorAll("section.tab").forEach(s => s.hidden = s.id !== "t-" + tab);
  if (!done[tab]) { RENDER[tab](); done[tab] = true; }
  try { history.replaceState(null, "", "#" + tab); } catch (e) { }
  syncHeaderSpace();
  window.scrollTo({ top: 0, behavior: "instant" });
}
document.querySelectorAll("nav.tabs button").forEach(b => b.addEventListener("click", () => show(b.dataset.tab)));

// ---------- 1. 요약
RENDER.overview = () => {
  const cn = D.meta.class_n, tot = D.meta.n;
  const go = (tab, label) => `<button class="ov-go" data-go="${tab}">${label} →</button>`;
  $("#t-overview").innerHTML = `
  <div class="panel ov-hero">
    <div class="eyebrow">연구 한 줄 요약</div>
    <p class="ov-lead">유전자 발현(mRNA)을 조절하는 <b>miRNA와 DNA 메틸화</b> 정보를 <b>어떤 방식으로</b> 넣어야 유방암 아형을 더 잘 분류하고, 그 근거를 <b>생물학적으로 설명</b>할 수 있을까?</p>
  </div>

  <h2 class="ov-h">1. 연구 동기</h2>
  <div class="grid g2 ov-cards">
    <div class="panel"><h3>유방암, 여성에게 가장 흔한 암</h3>
      <div class="ov-stats">
        <div><span class="ov-num">약 230만 명</span><span class="small muted">2022년 전 세계 신규 환자</span></div>
        <div><span class="ov-num">약 67만 명</span><span class="small muted">2022년 전 세계 사망</span></div>
      </div>
      <p>유방암은 전 세계 여성에게 가장 많이 진단되고 가장 많은 사망을 일으키는 암입니다<sup>[1]</sup>. 국내에서도 2022년 <b>여성 암 발생 1위</b>입니다<sup>[2]</sup>.</p></div>
    <div class="panel"><h3>같은 유방암이라도 아형마다 다르다</h3>
      <p>유방암은 유전자 발현 패턴에 따라 PAM50 <b>네 아형</b>으로 나뉘며, 아형마다 <b>재발·생존 같은 예후</b>가 크게 다릅니다<sup>[3][4]</sup>. 치료 방침도 아형을 기준으로 정합니다<sup>[5]</sup>. 그래서 아형을 정확히 분류하는 일이 치료 방향을 정하는 출발점입니다.</p></div>
  </div>
  <div class="panel ov-subtab">
    <h3>아형별 특징 · 치료 · 예후</h3>
    <table class="ov-t"><thead><tr><th>아형</th><th>특징</th><th>주요 치료</th><th>예후</th></tr></thead><tbody>
      <tr><td><b style="color:${CLC[0]}">Luminal A</b></td><td>호르몬 수용체(ER/PR) 양성, HER2 음성, 증식 낮음</td><td>호르몬 치료 중심</td><td>가장 좋음</td></tr>
      <tr><td><b style="color:${CLC[1]}">Luminal B</b></td><td>ER 양성, 증식 높음(일부 HER2 양성)</td><td>호르몬 치료 + 항암화학요법 고려</td><td>Luminal A보다 재발 위험 높음</td></tr>
      <tr><td><b style="color:${CLC[2]}">HER2</b></td><td>HER2 유전자 증폭·과발현</td><td>HER2 표적 치료 + 항암화학요법</td><td>표적 치료가 없으면 나쁨</td></tr>
      <tr><td><b style="color:${CLC[3]}">Basal</b></td><td>대부분 삼중음성(ER·PR·HER2 음성)</td><td>항암화학요법 중심, 표적 치료 선택지 적음</td><td>가장 나쁨, 조기 재발 많음</td></tr>
    </tbody></table>
    <p class="small muted" style="margin:8px 0 0">근거: 예후 [3][4], 치료 [5]. 임상에서는 면역조직화학(IHC) 기반 대리 분류를 주로 쓰며, PAM50 아형과 완전히 일치하지는 않습니다.</p>
  </div>
  <div class="grid g2 ov-cards">
    <div class="panel"><h3>발현만으로는 부족할 수 있다</h3>
      <p>mRNA 발현은 miRNA(번역·분해 억제)와 CpG 메틸화(전사 억제)의 조절을 받습니다. 이 <b>조절 정보까지 함께 쓰면</b> 아형을 더 잘 구분하고, 왜 그렇게 분류됐는지도 더 잘 설명할 수 있다는 기대가 있습니다.</p></div>
    <div class="panel"><h3>기존 방법을 검증할 필요</h3>
      <p>GAIN-BRCA(Patel 외, 2025)<sup>[6]</sup>는 조절 관계를 가중치 <b>δ</b> 하나로 요약해 mRNA에 곱하는 방식으로 높은 정확도(0.92)를 보고했습니다. 하지만 이 방식의 <b>가정</b>(조절자는 발현을 억제한다, miRNA와 CpG의 무게는 같다)과 <b>평가 방식</b>은 따로 검증되지 않았습니다.</p></div>
  </div>

  <h2 class="ov-h">2. 배경</h2>
  <div class="grid ov-bg">
    <div class="panel"><h3>사용 자료</h3>
      <p class="small">TCGA-BRCA 환자 ${tot}명 · 유전자 ${D.meta.n_genes_all.toLocaleString()}개 · miRNA ${D.meta.n_mirna}개 · CpG ${D.meta.n_cpg.toLocaleString()}개.<br>
      조절 연결(miRNA–유전자 ${D.meta.pairs.mirna.toLocaleString()}쌍, CpG–유전자 ${D.meta.pairs.cpg.toLocaleString()}쌍)은 GAIN-BRCA 공개 자료를 사용합니다.</p>
      ${CL.map((c, i) => `<div class="probrow"><span>${c} <span class="muted small">${cn[i]}명</span></span><div class="bar"><span style="width:${cn[i] / tot * 100}%;background:${CLC[i]}"></span></div><span class="mono small">${(cn[i] / tot * 100).toFixed(0)}%</span></div>`).join("")}
    </div>
    <div class="panel"><h3>조절 정보를 넣는 방식 비교</h3>
      <table class="ov-t"><tbody>
        <tr><td><b>R1</b></td><td>mRNA만 사용 (기준선)</td></tr>
        <tr><td><b>R4</b></td><td>mRNA·miRNA·CpG를 그대로 이어 붙임</td></tr>
        <tr><td><b>R5</b></td><td>GAIN-BRCA 방식: 조절 가중치 δ를 mRNA에 곱해 하나로 합침</td></tr>
        <tr class="ov-ours"><td><b>R7</b></td><td><b>제안 방식</b>: 유전자마다 mRNA · 연결 miRNA · 연결 CpG를 <b>섞지 않고 별도 채널</b>로 입력해, 모형이 각 조절의 방향과 크기를 직접 학습</td></tr>
      </tbody></table>
    </div>
  </div>

  <h2 class="ov-h">3. 연구 질문</h2>
  <div class="steps ov-q">
    <div><b>Q1 재현</b>GAIN-BRCA의 성능은 같은 환자 분할과 누수 없는 교차검증에서도 재현되는가?</div>
    <div><b>Q2 가정</b>δ의 가정(억제 방향, miRNA·CpG 1:1 무게)은 실제 데이터에서 성립하는가?</div>
    <div><b>Q3 표현·분류기</b>조절 정보를 어떤 형태로, 어떤 분류기와 함께 쓸 때 아형을 가장 잘 나누는가?</div>
    <div><b>Q4 해석</b>모형이 고른 유전자와 조절 채널은 알려진 아형 생물학과 맞는가?</div>
  </div>

  <h2 class="ov-h">4. 기대 결과</h2>
  <div class="grid g2 ov-cards">
    <div class="panel"><h3>① 공정한 성능 비교</h3>
      <p>모든 입력 방식과 분류기 15종을 <b>같은 환자 분할(5겹 × 3반복)</b>과 중첩 교차검증으로 평가해, 조절 정보를 넣는 방식이 실제로 성능을 높이는지 판단합니다.</p>${go("models", "모형 비교")}</div>
    <div class="panel"><h3>② 입력 방식에 대한 결론</h3>
      <p>δ로 합치는 방식(R5)과 채널을 분리하는 방식(R7) 중 어느 쪽이 더 나은지, 그리고 GAIN-BRCA의 가정이 성립하는지에 대한 근거를 제시합니다.</p>${go("models", "모형 비교")}</div>
    <div class="panel"><h3>③ 해석 가능한 유전자 목록</h3>
      <p>Sparse group lasso와 SHAP으로 아형별 핵심 유전자와 조절 채널을 찾고, PAM50·문헌 근거와 비교합니다. LumA와 LumB처럼 헷갈리는 아형 쌍을 무엇이 가르는지도 보여줍니다.</p>${go("genes", "유전자 해석")}</div>
    <div class="panel"><h3>④ 결과 탐색 도구</h3>
      <p>한 사람의 mRNA·miRNA·CpG 값을 넣으면 아형 확률과 그 근거를 보여주는 브라우저 기반 분류기를 만듭니다. 연구용이며 진단 목적이 아닙니다.</p>${go("tool", "아형 분류기")}</div>
  </div>
  <p class="small muted">모든 성능은 TCGA-BRCA 한 코호트 안의 교차검증 결과이며, 외부 코호트 검증은 포함하지 않습니다.</p>
  <div class="panel ov-refs"><h3>참고문헌</h3><ol>
    <li>Bray F, et al. Global cancer statistics 2022: GLOBOCAN estimates of incidence and mortality worldwide for 36 cancers in 185 countries. <i>CA Cancer J Clin</i>. 2024;74(3):229–263.</li>
    <li>보건복지부·국립암센터 중앙암등록본부. 2022년 국가암등록통계. 2024년 12월 발표.</li>
    <li>Sørlie T, et al. Gene expression patterns of breast carcinomas distinguish tumor subclasses with clinical implications. <i>PNAS</i>. 2001;98(19):10869–10874.</li>
    <li>Parker JS, et al. Supervised risk predictor of breast cancer based on intrinsic subtypes. <i>J Clin Oncol</i>. 2009;27(8):1160–1167.</li>
    <li>Goldhirsch A, et al. Strategies for subtypes—dealing with the diversity of breast cancer: highlights of the St Gallen International Expert Consensus on the Primary Therapy of Early Breast Cancer 2011. <i>Ann Oncol</i>. 2011;22(8):1736–1747.</li>
    <li>Patel JC, Shakyawar SK, Sethi S, Guda C. GAIN-BRCA: a graph-based AI-net framework for breast cancer subtype classification using multiomics data. <i>Bioinformatics Advances</i>. 2025;vbaf116.</li>
  </ol></div>`;
  $("#t-overview").querySelectorAll(".ov-go").forEach(b => b.onclick = () => show(b.dataset.go));
};

// ---------- 2. All metrics together; maxima stay inside evaluation groups.
const MS = { group:'nested', sel:null };
function metricMatrix(ms, id, highlight=true) {
  const best=Object.fromEntries(MET.map(([k,,d])=>[k, d>0 ? Math.max(...ms.map(m=>m.metrics[k]?.[0] ?? -Infinity)) : Math.min(...ms.map(m=>m.metrics[k]?.[0] ?? Infinity))]));
  return `<div class="tbl" tabindex="0" role="region" aria-label="${esc(id)} 지표 표"><table class="metric-table" data-matrix="${id}"><thead><tr><th class="l">모형</th>${MET.map(([k,n,d])=>`<th data-metric="${k}" title="${d>0?'높을수록':'낮을수록'} 좋음">${n} ${d>0?'↑':'↓'}</th>`).join('')}</tr></thead><tbody>${ms.slice().sort((a,b)=>b.metrics.f1_macro[0]-a.metrics.f1_macro[0]).map(m=>`<tr data-id="${m.id}" class="${MS.sel===m.id?'sel':''}"><td class="l">${esc(m.label)}</td>${MET.map(([k])=>{const v=m.metrics[k]?.[0],sd=m.metrics[k]?.[1];return `<td data-metric="${k}" data-value="${v}" class="${highlight && v===best[k]?'best':''}" title="평균 ${v ?? '결과 없음'} · 반복 간 SD ${sd ?? '결과 없음'}">${f3(v)}</td>`;}).join('')}</tr>`).join('')}</tbody></table></div>`;
}
RENDER.models=()=>{
  const nested=D.models.filter(m=>m.group==='nested'), r7=D.models.filter(m=>m.group==='r7');
  MS.sel=nested.slice().sort((a,b)=>b.metrics.f1_macro[0]-a.metrics.f1_macro[0])[0].id;
  $('#t-models').innerHTML=`<div class="panel"><div class="eyebrow">MODEL COMPARISON</div><h2>중첩 교차검증 분류기 15종</h2><p class="small muted">유전자 2,000개 · 외부 층화 5겹 × 3반복 · 내부 3겹에서 표현·하이퍼파라미터 선택. GAIN-BRCA는 δ 고정 기준선입니다. 값은 반복 평균이며 마우스를 올리면 SD가 보입니다.</p>${metricMatrix(nested,'nested')}</div>
  <div class="panel"><h2>R7 확장 비교</h2><p class="small muted">유전자 5,000개 · 같은 외부 5겹 × 3반복. 실제 연결·섞은 연결 및 발현만 쓰는 대조를 함께 표시합니다. 빨간 굵은 값은 각 표 안의 최고 평균(유의성 판정 아님), ↑ 높을수록 / ↓ 낮을수록 좋음.</p>${metricMatrix(r7,'r7')}</div>
  <div class="panel" id="m-detail"></div>
  <div class="panel"><h2>전체 모형 지표</h2><p class="small muted">평가 조건별로 구분합니다. 두 조건 사이의 전체 최고값은 정하지 않습니다.</p><h3>유전자 2,000개 · 중첩 비교</h3>${metricMatrix(nested,'all-nested')}<h3 style="margin-top:20px">유전자 5,000개 · R7 확장</h3>${metricMatrix(r7,'all-r7')}</div>`;
  $('#t-models').querySelectorAll('tr[data-id]').forEach(tr=>tr.onclick=()=>{MS.sel=tr.dataset.id;MS.group=byId[MS.sel].group;drawDetail(byId[MS.sel]);$('#t-models').querySelectorAll('tr[data-id]').forEach(t=>t.classList.toggle('sel',t.dataset.id===MS.sel));});
  drawDetail(byId[MS.sel]);
};

function rocSvg(m) {
  const W = 260, H = 240, L = 34, B = 30, T = 8, R = 8, x = lin(0, 1, L, W - R), y = lin(0, 1, H - B, T);
  let s = `<g class="grid">${[0, .25, .5, .75, 1].map(t => `<line x1="${x(t)}" x2="${x(t)}" y1="${T}" y2="${H - B}"/><line x1="${L}" x2="${W - R}" y1="${y(t)}" y2="${y(t)}"/>`).join("")}</g>`;
  s += [0, .5, 1].map(t => `<text x="${x(t)}" y="${H - B + 14}" text-anchor="middle">${t}</text><text x="${L - 6}" y="${y(t) + 4}" text-anchor="end">${t}</text>`).join("");
  s += `<text x="${(L + W) / 2}" y="${H - 4}" text-anchor="middle">1 − 특이도</text><text transform="translate(10 ${(H - B) / 2}) rotate(-90)" text-anchor="middle">민감도</text>`;
  s += `<line x1="${x(0)}" y1="${y(0)}" x2="${x(1)}" y2="${y(1)}" stroke="var(--line)" stroke-dasharray="3 3"/>`;
  m.roc.forEach((tp, c) => { s += `<polyline fill="none" stroke="${CLC[c]}" stroke-width="2" points="${tp.map((v, i) => `${x(i / 50).toFixed(1)},${y(v).toFixed(1)}`).join(" ")}"/>`; });
  return svgWrap(W, H, s, "아형별 ROC");
}
function cmSvg(m) {
  const n = 4, cs = 46, L = 64, T = 34, W = L + n * cs + 8, H = T + n * cs + 8;
  let s = `<text x="${L + n * cs / 2}" y="12" text-anchor="middle">예측</text><text transform="translate(10 ${T + n * cs / 2}) rotate(-90)" text-anchor="middle">실제</text>`;
  CL.forEach((c, i) => { s += `<text x="${L + i * cs + cs / 2}" y="${T - 6}" text-anchor="middle">${c}</text><text x="${L - 6}" y="${T + i * cs + cs / 2 + 4}" text-anchor="end">${c}</text>`; });
  m.cm.forEach((row, i) => { const tot = row.reduce((a, b) => a + b, 0); row.forEach((v, j) => { const p = tot ? v / tot : 0;
    s += `<rect x="${L + j * cs}" y="${T + i * cs}" width="${cs - 2}" height="${cs - 2}" rx="3" fill="${i === j ? "var(--accent)" : "var(--bad)"}" fill-opacity="${(0.08 + 0.85 * p).toFixed(2)}"/>
    <text x="${L + j * cs + cs / 2 - 1}" y="${T + i * cs + cs / 2 + 3}" text-anchor="middle" class="ink" style="font-size:11px">${(p * 100).toFixed(0)}%</text>`; }); });
  return svgWrap(W, H, s, "혼동행렬");
}
function relSvg(m) {
  const W = 240, H = 240, L = 34, B = 30, T = 8, R = 8, x = lin(0, 1, L, W - R), y = lin(0, 1, H - B, T);
  let s = `<g class="grid">${[0, .5, 1].map(t => `<line x1="${x(t)}" x2="${x(t)}" y1="${T}" y2="${H - B}"/><line x1="${L}" x2="${W - R}" y1="${y(t)}" y2="${y(t)}"/>`).join("")}</g>`;
  s += [0, .5, 1].map(t => `<text x="${x(t)}" y="${H - B + 14}" text-anchor="middle">${t}</text><text x="${L - 6}" y="${y(t) + 4}" text-anchor="end">${t}</text>`).join("");
  s += `<text x="${(L + W) / 2}" y="${H - 4}" text-anchor="middle">예측 확신도</text><text transform="translate(10 ${(H - B) / 2}) rotate(-90)" text-anchor="middle">실제 정답률</text>`;
  s += `<line x1="${x(0)}" y1="${y(0)}" x2="${x(1)}" y2="${y(1)}" stroke="var(--line)" stroke-dasharray="3 3"/>`;
  const mx = Math.max(...m.rel.map(r => r[2]));
  s += `<polyline fill="none" stroke="var(--accent)" stroke-width="1.5" points="${m.rel.map(r => `${x(r[0])},${y(r[1])}`).join(" ")}"/>`;
  s += m.rel.map(r => `<circle cx="${x(r[0])}" cy="${y(r[1])}" r="${2 + 5 * Math.sqrt(r[2] / mx)}" fill="var(--accent)" fill-opacity=".7"><title>확신도 ${f2(r[0])}, 정답률 ${f2(r[1])}, ${r[2]}명</title></circle>`).join("");
  return svgWrap(W, H, s, "보정 곡선");
}
function drawDetail(m) {
  const sel = Object.entries(m.selection || {}).sort((a, b) => b[1] - a[1]);
  $("#m-detail").innerHTML = `<h3>${esc(m.label)} <span class="chip">${m.family}</span></h3>
   <div class="controls small muted" style="margin-bottom:8px">macro-F1 ${f3(m.metrics.f1_macro[0])} · AUROC ${f3(m.metrics.auroc_macro[0])} · Brier ${f3(m.metrics.brier[0])} · ECE ${f3(m.metrics.ece[0])}</div>
   <div class="grid g3"><div><h3 class="small">아형별 ROC</h3>${rocSvg(m)}${legend(CL.map((c, i) => [CLC[i], c]))}</div>
   <div><h3 class="small">혼동행렬 (실제 행 기준 %)</h3>${cmSvg(m)}</div>
   <div><h3 class="small">보정 곡선 (점 크기 = 환자 수)</h3>${relSvg(m)}</div></div>
   ${sel.length && MS.group === "nested" ? `<p class="small" style="margin-top:8px"><b>내부 교차검증이 고른 표현</b>: ${sel.map(([r, n]) => `${REPL[r] || r} ${n}겹`).join(", ")}</p>` : ""}`;
}
function drawPairs() {
  if (MS.group !== "r7") {
    $("#m-pairs").innerHTML = `<h3>읽는 법</h3><p class="small">상위 6개(랜덤 포레스트·XGBoost·Elastic-net·GBM·Lasso·Ridge)는 macro-F1 0.852~0.863으로 서로 구분되지 않는다. XGBoost는 판별·확률 지표(AUROC·AUPRC·Brier)가, Elastic-net·Ridge는 보정 오차(ECE)가 가장 좋다. AdaBoost는 정확도는 높지만 확률이 거의 보정되지 않는다(ECE 0.59).</p>`; return;
  }
  const P = D.contrasts_r7, mets = ["f1_macro", "mcc", "auroc_macro", "auprc_macro", "log_loss", "brier", "ece"];
  const pairs = [...new Set(P.map(p => p.a + " − " + p.b))];
  let h = `<h3>지표별 차이 (환자 단위 층화 짝지은 bootstrap 1,000회, 95% 구간)</h3><div class="tbl"><table><thead><tr><th class="l">비교</th>${mets.map(m => `<th>${METL[m]}</th>`).join("")}</tr></thead><tbody>`;
  for (const pr of pairs) {
    h += `<tr><td class="l">${esc(pr)}</td>` + mets.map(m => { const r = P.find(p => p.a + " − " + p.b === pr && p.metric === m); const sig = r.lo > 0 || r.hi < 0;
      const better = sig && ((METD[m] > 0) === (r.diff > 0));
      return `<td title="[${f3(r.lo)}, ${f3(r.hi)}]">${sig ? `<span class="chip ${better ? "good" : "bad"}">${sgn(r.diff)}</span>` : `<span class="muted">${sgn(r.diff)}</span>`}</td>`; }).join("") + "</tr>";
  }
  h += `</tbody></table></div><p class="small muted" style="margin-top:6px">색칩 = 95% 구간이 0을 포함하지 않음(초록: 앞 모형이 나음, 빨강: 뒤 모형이 나음). 칸에 마우스를 올리면 구간이 보인다. log loss·Brier·ECE는 낮을수록 좋다.</p>`;
  h += `<h3 style="margin-top:14px">조절 관계를 섞은 대조 (macro-F1)</h3>` + forest(D.contrasts_links.map(c => ({ label: c.a + " − " + c.b, diff: c.diff, lo: c.lo, hi: c.hi, p: c.p })));
  $("#m-pairs").innerHTML = h;
}
function forest(items) {
  const W = 620, rowH = 24, L = 300, R = 70, T = 6, H = T + items.length * rowH + 28;
  const lo = Math.min(...items.map(i => i.lo), 0) - 0.01, hi = Math.max(...items.map(i => i.hi), 0) + 0.01, x = lin(lo, hi, L, W - R);
  let s = `<g class="grid">${ticks(lo, hi, 5).map(t => `<line x1="${x(t)}" x2="${x(t)}" y1="${T}" y2="${H - 24}"/>`).join("")}</g>` + ticks(lo, hi, 5).map(t => `<text x="${x(t)}" y="${H - 8}" text-anchor="middle">${+t.toFixed(3)}</text>`).join("");
  s += `<line x1="${x(0)}" x2="${x(0)}" y1="${T}" y2="${H - 24}" stroke="var(--ink)" stroke-dasharray="3 3"/>`;
  items.forEach((it, i) => { const y = T + i * rowH + rowH / 2, sig = it.lo > 0 || it.hi < 0;
    s += `<text x="${L - 8}" y="${y + 4}" text-anchor="end" class="ink">${esc(it.label)}</text><line x1="${x(it.lo)}" x2="${x(it.hi)}" y1="${y}" y2="${y}" stroke="${sig ? "var(--accent)" : "var(--muted)"}" stroke-width="2"/><circle cx="${x(it.diff)}" cy="${y}" r="4" fill="${sig ? "var(--accent)" : "var(--muted)"}"/>
    <text x="${W - R + 6}" y="${y + 4}">${it.p != null ? "p " + (it.p < 0.001 ? "<0.001" : f3(it.p)) : ""}</text>`; });
  return `<div class="tbl">${svgWrap(W, H, s, "차이와 95% 구간")}</div>`;
}

// ---------- 2-1. 그룹 라쏘 (group lasso · sparse group lasso)
const GLS = { cls: 0 };
const gcmp = (m, r) => D.gcmp.find(g => g.model === m && g.rep === r);
function schematicSvg() {
  // 예시 유전자 3개 × 채널 3개. 1 = 선택, 0 = 0으로 줄어듦, -1 = 그 채널 없음(연결 조절자 없음)
  const genes = ["유전자 A", "유전자 B", "유전자 C"];
  const avail = [[1, 1, 1], [1, -1, 1], [1, 1, 1]];
  const pats = { "Group lasso": [[1, 1, 1], [0, -1, 0], [1, 1, 1]], "Sparse group lasso": [[1, 0, 1], [0, -1, 0], [1, 0, 0]] };
  const cs = 34, L = 70, T = 30, gap = 40, W = L + 2 * (3 * cs) + gap + 10, H = T + 3 * cs + 8;
  let s = "";
  Object.entries(pats).forEach(([name, P], b) => {
    const x0 = L + b * (3 * cs + gap);
    s += `<text x="${x0 + 1.5 * cs}" y="12" text-anchor="middle" class="ink" style="font-weight:600">${name}</text>`;
    CHN.forEach((n, k) => { s += `<text x="${x0 + k * cs + cs / 2}" y="${T - 5}" text-anchor="middle" style="font-size:10px">${n}</text>`; });
    P.forEach((row, i) => row.forEach((v, k) => {
      const x = x0 + k * cs, y = T + i * cs;
      if (v < 0) s += `<rect x="${x + 2}" y="${y + 2}" width="${cs - 4}" height="${cs - 4}" rx="3" fill="none" stroke="var(--line)" stroke-dasharray="3 2"/><text x="${x + cs / 2}" y="${y + cs / 2 + 4}" text-anchor="middle" style="font-size:10px">없음</text>`;
      else s += `<rect x="${x + 2}" y="${y + 2}" width="${cs - 4}" height="${cs - 4}" rx="3" fill="${v ? CHC[k] : "var(--soft)"}" stroke="var(--line)"/>${v ? "" : `<text x="${x + cs / 2}" y="${y + cs / 2 + 4}" text-anchor="middle" style="font-size:10px">0</text>`}`;
    }));
  });
  genes.forEach((g, i) => { s += `<text x="${L - 8}" y="${T + i * cs + cs / 2 + 4}" text-anchor="end" class="ink">${g}</text>`; });
  return svgWrap(W, H, s, "group lasso와 sparse group lasso의 선택 방식 예시");
}
function kdistSvg(rows) {
  const W = 520, rowH = 30, L = 190, R = 50, T = 6, H = T + rows.length * rowH + 22, x = lin(0, 1, L, W - R);
  const col = ["var(--accent)", "var(--accent)", "var(--accent)"];
  let s = [0, .25, .5, .75, 1].map(t => `<text x="${x(t)}" y="${H - 6}" text-anchor="middle">${t * 100}%</text>`).join("");
  rows.forEach((r, i) => { let acc = 0; const y = T + i * rowH;
    s += `<text x="${L - 8}" y="${y + rowH / 2 + 4}" text-anchor="end" class="ink">${esc(r.label)}</text>`;
    r.k.forEach((p, j) => { s += `<rect x="${x(acc)}" y="${y + 5}" width="${Math.max(0, x(acc + p) - x(acc))}" height="${rowH - 10}" fill="${col[j]}" fill-opacity="${[0.25, 0.55, 0.9][j]}"><title>채널 ${j + 1}개 선택 ${(p * 100).toFixed(0)}%</title></rect>`; acc += p; });
    s += `<text x="${W - R + 6}" y="${y + rowH / 2 + 4}" class="mono">${(r.all * 100).toFixed(0)}%</text>`; });
  return svgWrap(W, H, s, "채널 선택 구조");
}
function heatSvg(rows, title) {
  const cs = 52, L = 132, T = 34, W = L + 3 * cs + 46, H = T + rows.length * 24 + 6;
  const m = Math.max(0.15, ...rows.flatMap(r => r.b.map(Math.abs)));
  let s = `<text x="${L}" y="12" class="ink" style="font-weight:600">${esc(title)}</text>` + CHN.map((n, k) => `<text x="${L + k * cs + cs / 2}" y="${T - 6}" text-anchor="middle">${n}</text>`).join("") + `<text x="${L + 3 * cs + 6}" y="${T - 6}">선택</text>`;
  rows.forEach((r, i) => { const y = T + i * 24;
    s += `<text x="${L - 6}" y="${y + 16}" text-anchor="end" class="ink">${esc(r.g)}${r.pam ? " *" : ""}</text>`;
    r.b.forEach((v, k) => { const x = L + k * cs;
      if (!r.av[k]) { s += `<rect x="${x + 1}" y="${y + 1}" width="${cs - 2}" height="22" fill="none" stroke="var(--line)" stroke-dasharray="3 2"/>`; return; }
      const a = Math.min(1, Math.abs(v) / m);
      s += `<rect x="${x + 1}" y="${y + 1}" width="${cs - 2}" height="22" fill="${v > 0 ? "var(--bad)" : v < 0 ? "var(--lumA)" : "var(--soft)"}" fill-opacity="${v ? (0.15 + 0.8 * a).toFixed(2) : 1}"/>
        <text x="${x + cs / 2}" y="${y + 16}" text-anchor="middle" class="ink" style="font-size:10px">${v ? sgn(v).replace(/0(?=\.)/, "") : "0"}</text>`; });
    s += `<text x="${L + 3 * cs + 6}" y="${y + 16}" class="mono" style="font-size:10.5px">${r.f}/15</text>`; });
  return svgWrap(W, H, s, title);
}
RENDER.glasso=()=>{
  const gl=gcmp('GL','channels'),sg=gcmp('SGL','channels');
  $('#t-glasso').innerHTML=`<div class="panel"><div class="eyebrow">GENE & CHANNEL SELECTION</div><h2>유전자를 고르고, 채널을 읽기</h2><div class="grid g2"><div><p><b>Group lasso:</b> 유전자 단위로 선택</p><p><b>Sparse group lasso:</b> 유전자와 그 안의 채널을 함께 선택</p><p class="small muted">실선 색상 = 선택된 채널 · 0 = 존재하지만 선택되지 않은 채널 · 점선 ‘없음’ = 연결된 조절자가 없는 채널.</p></div><div>${schematicSvg()}<p class="small muted">선택 방식 설명용 가상 예시</p></div></div></div>
  ${vsShapPanel()}
  <div class="panel"><h3>같은 조건의 예측 성능 · R7 / 유전자 5,000개</h3>${metricMatrix(['r_XGB_channels','r_EN_channels','r_GL_channels','r_SGL_channels','r_GL_channels_shuffled','r_SGL_channels_shuffled'].map(id=>byId[id]),'lasso')}</div>
  <div class="grid g2"><div class="panel"><h3>고른 유전자 안에서 채널을 몇 개 썼나</h3>${kdistSvg(['GL','SGL'].flatMap(m=>['channels','channels_shuffled'].map(r=>{const g=gcmp(m,r);return {label:(m==='GL'?'GL':'SGL')+' · '+(r==='channels'?'실제 연결':'섞은 연결'),k:g.k_dist,all:g.all_ch};})))}<p class="small muted">밝은색부터 채널 1개 / 2개 / 3개 선택. 채널이 2개 이상 있는 선택 유전자 기준. 오른쪽 = 가능한 채널을 전부 선택한 비율.</p></div>
  <div class="panel"><h3>선택 안정성 요약</h3><div class="tbl"><table><thead><tr><th class="l">방법</th><th>Jaccard</th><th>12/15 이상 선택 유전자</th><th>적합당 유전자</th></tr></thead><tbody>${[gl,sg].map(g=>`<tr><td class="l">${g.model}</td><td>${f3(g.jaccard)}</td><td>${g.stable12}</td><td>${Math.round(g.genes_per_fit)}</td></tr>`).join('')}</tbody></table></div><p class="small muted" style="margin-top:10px">선택 유전자 집합의 겹 간 일치도입니다. π는 아래 SGL 부표본 결과에서 별도로 확인합니다.</p></div></div>
  <div class="panel"><div class="controls"><h3>아형별 계수 · 상위 10개 유전자</h3><div class="seg" id="gl-cls">${CL.map((c,i)=>`<button data-i="${i}" class="${i===0?'on':''}">${c==='HER2E'?'HER2':c}</button>`).join('')}</div></div><div class="grid g2" id="gl-heat"></div><p class="chart-caption">계수: log-odds / 1 SD · 외부 15겹 평균. 점선 = 없는 채널, 0 = 저장된 계수 0, * = PAM50.</p></div>
  <div class="panel"><h3>SGL 안정성 선택 · π ≥ 0.6</h3><div class="tbl" id="gl-stab" style="max-height:420px;overflow:auto"></div><p class="small muted">전체 자료 절반 부표본 100회. π = 채널 선택 비율, 방향 = 계수 부호. 계수는 인과 효과가 아닙니다.</p></div>`;
  document.querySelectorAll('#gl-cls button').forEach(b=>b.onclick=()=>{GLS.cls=+b.dataset.i;document.querySelectorAll('#gl-cls button').forEach(x=>x.classList.toggle('on',x===b));drawGlHeat();});
  document.querySelectorAll('#vs-ex button').forEach(b=>b.onclick=()=>{VS.ex=+b.dataset.i;document.querySelectorAll('#vs-ex button').forEach(x=>x.classList.toggle('on',x===b));drawVsCard();});
  drawGlHeat();drawGlStab();drawVsCard();
};

function drawGlHeat() {
  const cls = CL[GLS.cls];
  const pick = key => D.genes.map(g => { const s = key === "gl" ? g.c[cls].gl : g.c[cls]; return { g: g.g, pam: g.pam, f: s.f, b: s.b, av: [1, g.nm > 0 ? 1 : 0, g.nc > 0 ? 1 : 0], n: Math.max(...s.b.map(Math.abs)) }; })
    .filter(r => r.f > 0).sort((a, b) => b.f - a.f || b.n - a.n).slice(0, 10);
  $("#gl-heat").innerHTML = `<div class="tbl">${heatSvg(pick("gl"), "Group lasso · " + cls)}</div><div class="tbl">${heatSvg(pick("sgl"), "Sparse group lasso · " + cls)}</div>`;
}
function drawGlStab() {
  const real = D.stab_list.filter(r => r.rep === "channels"), shuf = new Set(D.stab_list.filter(r => r.rep === "channels_shuffled").map(r => r.cls + r.gene + r.ch));
  const chk = { expression: 0, miRNA: 1, CpG: 2 };
  $("#gl-stab").innerHTML = `<table><thead><tr><th class="l">아형</th><th class="l">유전자</th><th class="l">채널</th><th>π</th><th>방향</th><th class="l">섞은 연결에도 있음</th></tr></thead><tbody>${real.map(r => `<tr style="cursor:default"><td class="l">${r.cls}</td><td class="l">${esc(r.gene)}</td><td class="l"><span style="color:${CHC[chk[r.ch]]}">■</span> ${CHN[chk[r.ch]]}</td><td>${f2(r.pi)}</td><td>${r.pos > 0.5 ? "+" : "−"}</td><td class="l">${shuf.has(r.cls + r.gene + r.ch) ? "예" : r.ch === "expression" ? "아니오" : '<span class="chip good">아니오</span>'}</td></tr>`).join("")}</tbody></table>`;
}

// ---------- SGL 이 SHAP 보다 더 알려 주는 것
const VS = { ex: 0 };
const VS_EX = [["Basal", "TFF1"], ["HER2E", "GRB7"], ["Basal", "CCDC170"], ["HER2E", "BNIPL"], ["LumA", "FOXM1"]];
function vsShapPanel() {
  return `<div class="panel"><h2>XGBoost·SHAP과 SGL, 함께 읽기</h2><div class="grid g2"><div><h3>XGBoost · SHAP</h3><p class="small">비선형 관계를 반영하는 예측과, 예측 기여도·중요도 해석</p></div><div><h3>Sparse group lasso</h3><p class="small">선형 모형에서 선택된 유전자·채널과 계수의 방향·크기 해석</p></div></div><p class="note">예측과 중요도는 XGBoost·SHAP, 계수 방향과 크기는 SGL로 함께 살펴봅니다.</p><div class="controls" style="margin-top:16px"><b class="small">같은 유전자 비교</b><div class="seg" id="vs-ex">${VS_EX.map(([c,g],i)=>`<button data-i="${i}" class="${i===0?'on':''}">${c==='HER2E'?'HER2':c} · ${g}</button>`).join('')}</div></div><div class="channel-charts" id="vs-card" style="margin-top:16px"></div></div>`;
}
function channelBars(values, available, signed, label, tips=[]) {
  const W=480,H=200,L=75,R=65,T=15,B=44,m=signed?Math.max(.05,...values.map(Math.abs)):1;
  const x=lin(signed?-m:0,m,L,W-R);let s='';
  const tt=signed?[-m,0,m]:[0,.25,.5,.75,1];
  s+=tt.map(t=>`<line x1="${x(t)}" x2="${x(t)}" y1="${T}" y2="${H-B}" stroke="var(--line)"/><text x="${x(t)}" y="${H-B+18}" text-anchor="middle">${signed?t.toFixed(3):t*100+'%'}</text>`).join('');
  s+=`<line x1="${x(0)}" x2="${x(0)}" y1="${T}" y2="${H-B}" stroke="var(--ink)"/>`;
  CHN.forEach((n,k)=>{const y=T+k*43,v=values[k];s+=`<text x="${L-10}" y="${y+22}" text-anchor="end">${n}</text>`;
    if(!available[k]){s+=`<rect x="${L+2}" y="${y+7}" width="${W-L-R-4}" height="24" fill="none" stroke="var(--line)" stroke-dasharray="4 3"/><text x="${(L+W-R)/2}" y="${y+23}" text-anchor="middle">없는 채널</text>`;return;}
    s+=`<rect x="${Math.min(x(0),x(v))}" y="${y+8}" width="${Math.abs(x(v)-x(0))}" height="23" fill="${CHC[k]}"><title>${esc(tips[k]||n)} · ${signed?sgn(v):(v*100).toFixed(2)+'%'}</title></rect><text x="${signed?W-4:x(v)+5}" y="${y+24}" text-anchor="${signed?'end':'start'}" class="mono">${signed?(v?sgn(v):'0'):(v*100).toFixed(1)+'%'}</text>`;
  });s+=`<text x="${(L+W-R)/2}" y="${H-3}" text-anchor="middle">${esc(label)}</text>`;
  return svgWrap(W,H,s,label);
}
function drawVsCard() {
  const [cls,name]=VS_EX[VS.ex],g=D.genes.find(g=>g.g===name);
  if(!g){$('#vs-card').innerHTML='<p>유전자 결과 없음</p>';return;}
  const s=g.c[cls],av=[true,g.nm>0,g.nc>0];
  $('#vs-card').innerHTML=`<div><h3>XGBoost · SHAP 채널 비중</h3><p class="small muted">${name} · ${cls} · 평균 |SHAP| ${s.shap.toFixed(4)} · 순위 ${s.rank||'결과 없음'}</p>${s.share?channelBars(s.share,av,false,'채널 기여 비중 (%)'): '<p>채널 비중 결과 없음</p>'}<p class="chart-caption">유전자 내 채널별 평균 SHAP 몫. 방향 정보는 포함하지 않습니다.</p></div>
  <div><h3>SGL · 부호 있는 계수</h3><p class="small muted">${name} · ${cls} · 유전자 선택 ${s.f}/15 · π는 막대 툴팁</p>${channelBars(s.b,av,true,'계수 (log-odds / 1 SD)',s.pi.map(p=>'안정성 π '+f2(p)))}<p class="chart-caption">외부 15겹 평균 · 선택되지 않은 겹은 0. 왼쪽 음수 / 오른쪽 양수. 저장 반올림으로 작은 계수도 0일 수 있습니다.</p></div>
  <p class="chart-caption" style="grid-column:1/-1">색상: 발현·miRNA·CpG 순서 공통. 두 그래프는 단위와 축 범위가 달라 막대 길이를 직접 비교할 수 없습니다.</p>`;
}

// ---------- 3. 가정 점검
RENDER.assump=()=>{
  const a=Object.fromEntries(D.assump.a12.map(r=>[r.regulator,r])),ex=D.student_assump||{},a3=ex.a3||[],a4=ex.a4||[];
  const stats=r=>{const x=a[r];return x?`보정 ρ 중앙값 ${f3(x.adj_median_rho)} [${f3(x.boot_lo)}, ${f3(x.boot_hi)}], 무작위 ${f3(x.null_mean)}`:'결과 없음';};
  const a3s=a3.filter(r=>r.pairs==='all_pairs').map(r=>`${r.regulator} 기울기 중앙값 ${f3(r.median_elasticity)}`).join(' · ');
  const a4s=a4.map(r=>`${r.summary==='u_miRNA'?'miRNA':'CpG'} R² 중앙값 ${f3(r.median_r2)}`).join(' · ');
  const weighted=(ex.weighted||[]).map(r=>`${r.rep==='delta_w'?'무게 학습 δ':'1:1 δ'} macro-F1 ${f3(r.f1_macro)}`).join(' / ');
  const a6s=(ex.adasyn||[]).filter(r=>r.rep==='delta').map(r=>`${r.model==='EN'?'클래스 가중':r.model==='EN-adasyn'?'ADASYN':'처리 없음'} HER2 F1 ${f3(r.f1_HER2E)}`).join(' / ');
  const defs=[
    ['A1','miRNA가 표적 발현을 낮추는가','아형·조직 공급 기관 보정 편 Spearman 상관, 발현 십분위 일치 무작위 짝 200회 및 환자 bootstrap',stats('miRNA'),'지지 약함 · 관측 연관'],
    ['A2','프로모터 CpG 메틸화가 발현을 낮추는가','A1과 같은 보정 상관·무작위 짝 비교',stats('CpG'),'음의 관측 연관 · 인과 검증 아님'],
    ['A3','억제 크기는 f(x)=(1+x)^(−1.5/ln2)를 따르는가','발현 중앙값 ≥10인 조절 짝의 log(1+발현) 대 log(1+조절자) 회귀 기울기',a3s||'결과 없음',a3.length?'기술 통계 있음 · 지수의 직접 검정은 미검증':'미검증'],
    ['A4','miRNA·CpG의 1:1 무게가 타당한가','u·v의 발현 R² 비교 + 내부 CV에서 δ 무게 선택', [a4s,weighted].filter(Boolean).join(' · ')||'결과 없음','단변량 R²만으로 1:1을 판정할 수 없음 · 이 비교에서 무게 학습 성능 이득 없음'],
    ['A5','δ가 분류를 개선하며 이득은 올바른 조절 짝 때문인가','Elastic-net에서 δ−mRNA(H1), δ−섞은 δ(H2), 환자 단위 bootstrap·Holm 보정',D.contrasts_h.filter(c=>['H1','H2'].includes(c.h)).map(c=>`${c.h}: ${sgn(c.diff)} [${f3(c.lo)}, ${f3(c.hi)}], p=${f3(c.p)}`).join(' · ')||'결과 없음','저장된 두 차이 구간 모두 0 포함 · 이득 미검출'],
    ['A6','ADASYN이 소수 아형 분류를 개선하는가','동일 표현·분할에서 클래스 가중 / ADASYN / 무처리 비교; 합성 표본은 훈련 겹 안에서만 생성',a6s||'결과 없음',a6s?'δ 표현의 평균 HER2 F1 기준 개선 없음 · 유의성 결과 없음':'미검증']
  ];
  $('#t-assump').innerHTML=`<div><div class="eyebrow">ASSUMPTION AUDIT</div><h2>가정 A1–A6 · 무엇을 확인했나</h2><p class="small muted">Python 저장 결과 기준. 직접 검정하지 않은 가정은 판정을 보류합니다.</p></div><div class="assumptions">${defs.map(([id,title,method,result,state])=>`<article class="panel assumption" data-assumption="${id}"><span class="badge-num">${id}</span><h3>${title}</h3><p class="small method"><b>확인 방법</b><br>${esc(method)}</p><p class="small"><b>결과</b><br>${esc(result)}</p><p class="small muted">${esc(state)}</p></article>`).join('')}</div>
  <div class="panel"><h3>A6 · 표현별 불균형 처리 비교</h3><div class="tbl"><table><thead><tr><th class="l">표현</th><th class="l">처리</th><th>macro-F1 ↑</th><th>HER2 F1 ↑</th></tr></thead><tbody>${(ex.adasyn||[]).map(r=>`<tr><td class="l">${r.rep==='delta'?'δ':'mRNA'}</td><td class="l">${r.model==='EN'?'클래스 가중':r.model==='EN-adasyn'?'ADASYN':'없음'}</td><td>${f3(r.f1_macro)}</td><td>${f3(r.f1_HER2E)}</td></tr>`).join('')||'<tr><td colspan="4">결과 없음</td></tr>'}</tbody></table></div></div>
  <div class="grid g2">${['miRNA','CpG'].map(r=>`<div class="panel"><h3>${r}–표적 유전자 짝의 상관 분포</h3>${histSvg(D.assump.hist[r])}${legend([['var(--accent)','주석된 조절 짝'],['var(--muted)','무작위 짝']])}</div>`).join('')}</div><div class="panel"><h3>사전 지정 가설 H1–H4</h3>${forest(D.contrasts_h.map(c=>({label:c.h+' · '+c.label,diff:c.diff,lo:c.lo,hi:c.hi,p:c.p})))}</div><p class="small muted">출처: prelim/07_assumptions.py, 07b_assumptions_null.py, 02_run.py; assump_A3_elasticity.csv, assump_A4_r2.csv, oof_predictions*.csv, contrasts.csv. 추가 분석·모형 학습 없이 저장 결과를 집계했습니다.</p>`;
};

function histSvg(h) {
  const W = 480, H = 200, L = 36, B = 30, T = 8, R = 8, e = h.edges, x = lin(e[0], e[e.length - 1], L, W - R);
  const mx = Math.max(...h.real, ...h.rand), y = lin(0, mx, H - B, T);
  let s = `<g class="grid">${[-0.8, -0.4, 0, 0.4, 0.8].map(t => `<line x1="${x(t)}" x2="${x(t)}" y1="${T}" y2="${H - B}"/>`).join("")}</g>`;
  s += [-0.8, -0.4, 0, 0.4, 0.8].map(t => `<text x="${x(t)}" y="${H - B + 14}" text-anchor="middle">${t}</text>`).join("") + `<text x="${(L + W) / 2}" y="${H - 3}" text-anchor="middle">Spearman ρ</text>`;
  const step = arr => arr.map((v, i) => `${x(e[i]).toFixed(1)},${y(v).toFixed(1)} ${x(e[i + 1]).toFixed(1)},${y(v).toFixed(1)}`).join(" ");
  s += `<polyline fill="none" stroke="var(--muted)" stroke-width="1.5" points="${step(h.rand)}"/><polyline fill="none" stroke="var(--accent)" stroke-width="2" points="${step(h.real)}"/>`;
  s += `<line x1="${x(0)}" x2="${x(0)}" y1="${T}" y2="${H - B}" stroke="var(--ink)" stroke-dasharray="3 3"/>`;
  return svgWrap(W, H, s, "상관 분포");
}

// ---------- 4. One subtype switch; every ranking stays visible.
const GS={cls:0,q:'',sel:null};
function rankedGenes(method,sort) {
  const cls=CL[GS.cls];let list=D.genes.filter(g=>!GS.q||g.g.toUpperCase().includes(GS.q));
  const st=g=>method==='gl'?g.c[cls].gl:g.c[cls];
  const key={freq:g=>-(st(g).f*10+Math.max(...st(g).b.map(Math.abs))),pi:g=>-Math.max(...g.c[cls].pi),shap:g=>g.c[cls].rank||1e9}[sort];
  if(!GS.q)list=list.filter(g=>sort==='shap'?g.c[cls].rank:sort==='pi'?Math.max(...g.c[cls].pi)>0:st(g).f>0);
  return list.sort((a,b)=>key(a)-key(b)).slice(0,60);
}
function rankingCard(method,sort,title) {
  const list=rankedGenes(method,sort),cls=CL[GS.cls];
  return `<div class="panel rank-card" data-ranking="${method}-${sort}"><h3>${title} <span class="small muted">${list.length}개</span></h3><div class="tbl rank-scroll" tabindex="0" role="region" aria-label="${esc(title)} 목록"><table><thead><tr><th>순서</th><th class="l">유전자</th>${sort==='shap'?'<th>SHAP 순위</th><th>평균 |SHAP|</th>':'<th>선택 /15</th>'+(method==='sgl'?'<th>π 최대</th>':'')}</tr></thead><tbody>${list.map((g,i)=>{const s=g.c[cls],t=method==='gl'?s.gl:s;return `<tr data-g="${esc(g.g)}" class="${g.g===GS.sel?'sel':''}"><td>${i+1}</td><td class="l">${esc(g.g)}${g.pam?' *':''} ${tagChip(g.g)}</td>${sort==='shap'?`<td>${s.rank||'–'}</td><td>${s.shap.toFixed(4)}</td>`:`<td>${t.f}</td>${method==='sgl'?`<td>${f2(Math.max(...s.pi))}</td>`:''}`}</tr>`;}).join('')}</tbody></table></div></div>`;
}
RENDER.genes=()=>{
  $('#t-genes').innerHTML=`<div class="panel"><div class="eyebrow">GENE RANKINGS</div><h2>유전자 해석 · 선택과 순위 비교</h2><p class="small muted">선택 빈도 = 외부 15겹 중 선택한 겹 수. π = SGL 절반 부표본 100회 채널 선택 비율의 최댓값. 안정성 π는 SGL에서만 제공. SHAP 순위는 XGBoost 공통 정보입니다.</p><p class="small muted">표는 기본 10행을 표시하며, 표 안에서 스크롤해 나머지 유전자를 볼 수 있습니다.</p><div class="controls"><div class="seg" id="g-cls">${CL.map((c,i)=>`<button data-i="${i}" class="${i===GS.cls?'on':''}">${c==='HER2E'?'HER2':c}</button>`).join('')}</div><input type="search" id="g-q" placeholder="유전자 찾기 (GRB7, TFF1, ESR1)" aria-label="유전자 찾기"></div></div>${bioSummaryPanel()}<div id="g-rankings" class="rank-grid"></div><div class="panel" id="g-card"></div>${pairPanel()}<div class="panel" id="g-footer"></div>`;
  document.querySelectorAll('#g-cls button').forEach(b=>b.onclick=()=>{GS.cls=+b.dataset.i;document.querySelectorAll('#g-cls button').forEach(x=>x.classList.toggle('on',x===b));drawGenes();});
  $('#g-q').oninput=e=>{GS.q=e.target.value.trim().toUpperCase();drawGenes();};
  drawGenes();drawGeneFooter();drawPair();
};
function drawGenes() {
  const first=rankedGenes('sgl','freq')[0];if(!GS.sel)GS.sel=first?.g;
  $('#g-rankings').innerHTML=rankingCard('gl','freq','Group lasso · 선택 빈도순')+rankingCard('sgl','freq','Sparse group lasso · 선택 빈도순')+rankingCard('sgl','pi','Sparse group lasso · 안정성 π순')+rankingCard('shared','shap','공통 XGBoost · SHAP 순위순');
  $('#g-rankings').querySelectorAll('tr[data-g]').forEach(tr=>tr.onclick=()=>{GS.sel=tr.dataset.g;drawGenes();});drawCard();
}
function drawCard() {
  const g=D.genes.find(g=>g.g===GS.sel);if(!g){$('#g-card').textContent='유전자 결과 없음';return;}
  const s=g.c[CL[GS.cls]],av=[true,g.nm>0,g.nc>0];
  $('#g-card').innerHTML=`<h3>${esc(g.g)} · ${CL[GS.cls]} ${g.pam?'<span class="chip">PAM50</span>':''}</h3><p class="small muted">연결 miRNA ${g.nm}개 · CpG ${g.nc}개${g.top?'':' · 최종 모형 후보 5,000 밖'}</p><div class="channel-charts"><div><h3>Group lasso · 선택 ${s.gl.f}/15</h3>${channelBars(s.gl.b,av,true,'GL 계수 (log-odds / 1 SD)')}</div><div><h3>Sparse group lasso · 선택 ${s.f}/15</h3>${channelBars(s.b,av,true,'SGL 계수 (log-odds / 1 SD)',s.pi.map(p=>'π '+f2(p)))}</div></div><p class="chart-caption">외부 15겹 평균 · 두 계수 그림의 축 범위는 각각 표시합니다. 0 = 저장된 계수 0, 점선 = 없는 채널. 계수는 조건부 연관이며 인과 효과가 아닙니다.</p>${bioBox(g.g)}`;
}
function drawGeneFooter() {
  const so=D.stab_outer.filter(r=>r.rep==='channels'),sv=D.shap_vs,co=D.collin,ss=D.stab_sel.filter(r=>r.thr===0.6);
  $('#g-footer').innerHTML=`<h3>두 해석 방법의 안정성</h3><div class="tbl"><table><thead><tr><th class="l">아형</th><th>상위 50 Jaccard SHAP</th><th>상위 50 Jaccard SGL</th><th>상위 50 겹침</th><th>PAM50 (SHAP / SGL)</th></tr></thead><tbody>${sv.map(r=>`<tr><td class="l">${r.cls}</td><td>${f3(r.jacc_top50_SHAP)}</td><td>${f3(r.jacc_top50_SGL)}</td><td>${r.overlap_top50}</td><td>${r.pam50_top50_SHAP} / ${r.pam50_top50_SGL}</td></tr>`).join('')}</tbody></table></div><ul class="find small" style="margin-top:12px"><li>외부 15겹 사이 선택 유전자 Jaccard: SGL ${f3(so.find(r=>r.model==='SGL').jaccard)}, group lasso ${f3(so.find(r=>r.model==='GL').jaccard)}.</li><li>π ≥ 0.6: 실제 연결 ${ss.find(r=>r.rep==='channels').n_features}개 특징 vs 섞은 연결 ${ss.find(r=>r.rep==='channels_shuffled').n_features}개.</li><li>miRNA 채널 열의 ${(co.find(r=>r.channel==='miRNA').frac_r99*100).toFixed(0)}%는 다른 유전자의 miRNA 채널과 상관 0.99를 넘습니다. 특정 유전자의 조절 효과로 해석하지 않습니다.</li></ul><p class="small muted" style="margin-top:10px">순위는 기존 저장 유전자 집합에서 최대 60개. 빈도 동률은 최대 |계수|로 정렬하며, 안정성·SHAP 정렬 기준은 기존 구현을 유지합니다. * = PAM50.</p>${BIO?`<p class="small muted" style="margin-top:6px">해석 주의: TCGA 아형 라벨은 PAM50 분류기로 매겨졌으므로, PAM50 유전자가 상위에 오는 것은 새 발견이라기보다 모형이 라벨 기준을 제대로 학습했다는 확인입니다. 새로 볼 만한 것은 PAM50 밖 유전자(FOXCUT·CCDC170·TOX3 등)와 메틸화 채널입니다.</p>`:''}`;
}


// ---------- 4b. 생물학적 근거 (prelim/27_gene_bio.py 집계)
const BIO = D.bio || null;
const BCLS = ['LumA','LumB','HER2','Basal'];
const EVL = { pam50: ['PAM50', 'good'], lit: ['문헌 있음', 'good'], weak: ['근거 약함', 'warn'] };
function tagChip(name) {
  const b = BIO && BIO.genes[name]; if (!b || !b.tag) return '';
  return `<span class="gtag t-${b.tag}" title="PAM50 ${esc(BIO.groups[b.tag])} 유전자군 점수와 상관 r=${f2(b.r)}">${esc(BIO.groups[b.tag])}</span>`;
}
function zCell(v) {
  const a = Math.min(1, Math.abs(v) / 2) * 70, c = v > 0 ? 'var(--bad)' : 'var(--lumA)';
  return `<td class="zc" style="background:color-mix(in srgb, ${c} ${a.toFixed(0)}%, transparent)">${v > 0 ? '+' : v < 0 ? '−' : ''}${Math.abs(v).toFixed(2)}</td>`;
}
function bioSummaryPanel() {
  if (!BIO) return '';
  const rows = Object.keys(BIO.groups).map(k => `<tr><th class="l">${tagChipRaw(k)} <span class="small muted">${BIO.group_genes[k].length}개</span></th>${BIO.group_z[k].map(zCell).join('')}</tr>`).join('');
  const cards = BIO.subtypes.map((s, i) => `<article class="bio-sub"><h3 style="color:${CLC[i]}">${s.cls}</h3><p class="axis">${esc(s.axis)}</p><ul class="small">${s.facts.map(f => `<li>${esc(f)}</li>`).join('')}</ul></article>`).join('');
  return `<div class="panel"><div class="eyebrow">BIOLOGY</div><h2>아형별 생물학 요약</h2><p class="small">PAM50 50개 유전자를 기능에 따라 네 군으로 묶고, 우리 TCGA 669명에서 아형별 평균 발현 방향(z)을 계산했습니다. 빨강 = 그 아형에서 높음, 파랑 = 낮음. 아래 순위표의 색 태그는 각 유전자가 어느 군과 함께 움직이는지 보여줍니다.</p>
  <div class="tbl"><table class="zt"><thead><tr><th class="l">PAM50 유전자군</th>${BCLS.map((c, i) => `<th style="color:${CLC[i]}">${c}</th>`).join('')}</tr></thead><tbody>${rows}</tbody></table></div>
  <div class="bio-subs">${cards}</div>
  <p class="small muted">${esc(BIO.method)} 출처: ${['P09','T12','C09'].map(k => esc(BIO.refs[k])).join(' · ')}.</p></div>`;
}
function tagChipRaw(k) { return `<span class="gtag t-${k}">${esc(BIO.groups[k])}</span>`; }
function zBars(z) {
  const W = 300, H = 112, L = 52, R = 44, x = lin(-2.5, 2.5, L, W - R); let s = '';
  s += `<line x1="${x(0)}" x2="${x(0)}" y1="4" y2="${H - 18}" stroke="var(--ink)"/>` + [-2, -1, 1, 2].map(t => `<line x1="${x(t)}" x2="${x(t)}" y1="4" y2="${H - 18}" stroke="var(--line)"/>`).join('');
  z.forEach((v, k) => { const y = 6 + k * 22, vv = Math.max(-2.5, Math.min(2.5, v)); s += `<text x="${L - 6}" y="${y + 13}" text-anchor="end">${BCLS[k]}</text><rect x="${Math.min(x(0), x(vv))}" y="${y + 2}" width="${Math.abs(x(vv) - x(0))}" height="15" fill="${CLC[k]}"/><text x="${W - 4}" y="${y + 13}" text-anchor="end" class="mono">${v > 0 ? '+' : ''}${v.toFixed(2)}</text>`; });
  s += `<text x="${(L + W - R) / 2}" y="${H - 3}" text-anchor="middle">발현 방향 z (아형 vs 나머지)</text>`;
  return svgWrap(W, H, s, '아형별 발현 방향');
}
function bioBox(name) {
  if (!BIO) return '';
  const b = BIO.genes[name];
  if (!b) return `<div class="bio-box"><h3>생물학적 근거</h3><p class="small muted">이 유전자는 TCGA 발현 자료에 없어 방향을 계산하지 못했습니다.</p></div>`;
  const ev = b.ev ? EVL[b.ev] : null, mi = (() => { const g = D.genes.find(x => x.g === name); return g && g.c[CL[GS.cls]].share && g.c[CL[GS.cls]].share[1] > 0.5; })();
  return `<div class="bio-box"><h3>생물학적 근거 ${tagChip(name)} ${ev ? `<span class="chip ${ev[1]}">${ev[0]}</span>` : '<span class="chip">문헌 미정리</span>'} ${mi ? '<span class="chip warn">miRNA 채널 주의</span>' : ''}</h3>
  <div class="bio-grid"><div>${zBars(b.z)}</div><div class="small">${b.note ? `<p><b>${esc(b.note)}</b></p>` : '<p class="muted">정리된 설명이 없습니다. 발현 방향만 참고하세요.</p>'}
  <p>LumB − LumA 직접 비교: <b class="mono">${b.dab > 0 ? '+' : ''}${f2(b.dab)} SD</b> ${Math.abs(b.dab) >= 0.8 ? '(두 루미널을 가르는 유전자)' : ''}</p>
  ${b.refs && b.refs.length ? `<p class="muted">근거: ${b.refs.map(k => esc(BIO.refs[k])).join(' · ')}</p>` : ''}
  ${mi ? '<p class="muted">이 아형에서 기여가 주로 miRNA 채널에서 나왔습니다. miRNA 채널은 유전자 사이 상관이 매우 높아 이 유전자 고유의 효과로 해석하지 않습니다.</p>' : ''}</div></div></div>`;
}
// 헷갈리는 아형 쌍: 모형 오분류(혼동 행렬)로 쌍을 고르고, 그 쌍을 가르는 PAM50 유전자군 점수와 직접 비교 유전자를 보여준다
const PS = { k: null };
const PAIR_NOTE = {
  'LumA|LumB': `<li><b>XGBoost SHAP</b>은 LumA와 LumB 모두에서 CEP55·UBE2T 같은 증식 유전자를 상위에 둡니다. 같은 축(증식)을 반대 방향으로 쓰기 때문입니다: LumA는 낮음, LumB는 높음. SHAP 크기에는 방향이 없어 두 아형에서 "같게" 보입니다.</li>
  <li><b>SGL</b>은 서로 강하게 상관된 증식 유전자 수십 개 중 하나만 고르거나 아무것도 고르지 않는 경향이 있어, 대신 CST2·MAPT-AS1(LumA)·PCSK9·GRB14·AMIGO2(LumB) 같은 다른 유전자를 고릅니다. 이들은 "증식 외에 조건부로 남는 정보" 후보이지 LumA/LumB를 정의하는 생물학은 아닙니다.</li>
  <li><b>중점:</b> (1) 아형을 정의하는 생물학은 직접 비교(오른쪽 표)와 두 모델의 공통 결과로 판단하고, (2) SGL에만 나오는 유전자는 선택 횟수(/15)·π와 부호가 LumA·LumB에서 반대인지(PCSK9, GRB14) 확인한 뒤 "추가 후보"로만 제시합니다.</li>`,
  'LumB|HER2': `<li>HER2를 틀릴 때는 대부분 <b>LumB로</b> 갑니다. 두 아형을 가장 잘 가르는 것은 HER2 앰플리콘보다 <b>루미널·ER 점수</b>입니다 (HER2는 ESR1·CCDC170이 낮음).</li>
  <li>HER2 환자 중 일부는 루미널 점수가 LumB 범위에 들어갑니다. ER도 켜져 있으면서 ERBB2가 증폭된 "루미널형 HER2+" 종양이 이렇게 보일 수 있고, TCGA 2012도 임상 HER2+의 약 절반만 HER2E로 분류된다고 보고했습니다.</li>
  <li><b>중점:</b> 이 쌍은 HER2 앰플리콘 점수(ERBB2·GRB7)와 루미널 점수를 <b>함께</b> 봐야 합니다. 둘 다 높은 환자는 경계 사례로 표시하고 단정하지 않습니다.</li>`,
};
const PAIR_GENERIC = `<li>이 쌍은 오분류가 적고, 가르는 점수의 분포도 거의 겹치지 않습니다. 틀린 소수 환자는 생물학적 중간형이라기보다 시료 문제(종양 비율, 정상 조직 섞임)나 라벨 경계일 가능성을 먼저 확인합니다 (추정이며 이 데이터로 검증하지 않음).</li>
  <li><b>중점:</b> 직접 비교 상위 유전자가 PAM50 기능군 태그와 일치하는지, XGBoost와 SGL이 같은 쪽으로 틀리는지 봅니다.</li>`;
function pairErr(id) {
  const m = D.models.find(r => r.id === id); if (!m) return null;
  const cm = m.cm, rs = cm.map(r => r.reduce((a, b) => a + b, 0));
  return (i, j) => [cm[i][j] / rs[i], cm[j][i] / rs[j]];
}
function pairList() {
  const ex = pairErr('r_XGB_channels'), es = pairErr('r_SGL_channels');
  return BIO.pairs.map(p => {
    const i = BCLS.indexOf(p.a), j = BCLS.indexOf(p.b), x = ex ? ex(i, j) : [0, 0], s = es ? es(i, j) : [0, 0];
    return { ...p, i, j, x, s, worst: Math.max(...x, ...s) };
  }).sort((u, v) => v.worst - u.worst);
}
const pct = v => (v * 100).toFixed(1) + '%';
function pairHist(p, mark) {
  const e = p.edges, W = 480, H = 200, L = 40, B = 34, T = 8, R = 10;
  const pa = p.hist_a.map(v => v / p.n[0]), pb = p.hist_b.map(v => v / p.n[1]);
  const x = lin(e[0], e[e.length - 1], L, W - R), y = lin(0, Math.max(...pa, ...pb), H - B, T);
  const step = arr => arr.map((v, i) => `${x(e[i]).toFixed(1)},${y(v).toFixed(1)} ${x(e[i + 1]).toFixed(1)},${y(v).toFixed(1)}`).join(' ');
  let s = [-2, -1, 0, 1, 2].map(t => `<line x1="${x(t)}" x2="${x(t)}" y1="${T}" y2="${H - B}" stroke="var(--line)"/><text x="${x(t)}" y="${H - B + 14}" text-anchor="middle">${t}</text>`).join('');
  s += `<polyline fill="none" stroke="${CLC[BCLS.indexOf(p.a)]}" stroke-width="2.5" points="${step(pa)}"/><polyline fill="none" stroke="${CLC[BCLS.indexOf(p.b)]}" stroke-width="2.5" points="${step(pb)}"/>`;
  if (mark != null) { const mx = x(Math.max(-2.5, Math.min(2.5, mark))); s += `<line x1="${mx}" x2="${mx}" y1="${T}" y2="${H - B}" stroke="var(--ink)" stroke-width="2" stroke-dasharray="4 3"/><text x="${mx + 4}" y="${T + 12}">이 환자</text>`; }
  s += `<text x="${(L + W) / 2}" y="${H - 3}" text-anchor="middle">PAM50 ${esc(BIO.groups[p.best])} 점수 (유전자 평균 z)</text>`;
  return svgWrap(W, H, s, `${p.a}와 ${p.b}의 ${BIO.groups[p.best]} 점수 분포`) + legend([[CLC[BCLS.indexOf(p.a)], `${p.a} (${p.n[0]}명)`], [CLC[BCLS.indexOf(p.b)], `${p.b} (${p.n[1]}명)`]]);
}
function pairPanel() {
  if (!BIO || !BIO.pairs) return '';
  const L = pairList(); if (PS.k == null) PS.k = L[0].a + '|' + L[0].b;
  const rows = L.map(p => `<tr data-pair="${p.a}|${p.b}" class="${PS.k === p.a + '|' + p.b ? 'sel' : ''}" style="cursor:pointer"><td class="l">${p.a} ↔ ${p.b}</td><td>${pct(p.x[0])} / ${pct(p.x[1])}</td><td>${pct(p.s[0])} / ${pct(p.s[1])}</td><td>${tagChipRaw(p.best)}</td></tr>`).join('');
  return `<div class="panel"><div class="eyebrow">CONFUSABLE PAIRS</div><h2>헷갈리는 아형 쌍은 무엇으로 갈리나</h2>
  <p class="small">교차검증 혼동 행렬에서 두 아형이 서로 틀린 비율이 높은 순서입니다. 행을 누르면 그 쌍을 가장 잘 가르는 PAM50 유전자군 점수와, 두 아형만 놓고 직접 비교한 유전자를 보여줍니다.</p>
  <div class="tbl"><table id="pair-tbl"><thead><tr><th class="l">아형 쌍 (A ↔ B)</th><th>XGBoost 오분류 A→B / B→A</th><th>SGL 오분류 A→B / B→A</th><th>가장 잘 가르는 유전자군</th></tr></thead><tbody>${rows}</tbody></table></div>
  <div id="pair-detail" style="margin-top:14px"></div></div>`;
}
function drawPair() {
  const el = $('#pair-detail'); if (!el) return;
  const p = pairList().find(q => q.a + '|' + q.b === PS.k); if (!p) return;
  const au = p.group_auc[p.best], dir = au >= 0.5 ? `${p.b}에서 높음` : `${p.a}에서 높음`;
  const rows = p.top.map(r => `<tr><td class="l">${esc(r.g)} ${tagChip(r.g)}</td><td>${r.d > 0 ? '+' : '−'}${f2(Math.abs(r.d))}</td><td>${f2(Math.max(r.auc, 1 - r.auc))}</td><td class="l small">${r.d > 0 ? p.b : p.a} ↑</td></tr>`).join('');
  el.innerHTML = `<div class="grid g2"><div><h3>${p.a} vs ${p.b} · ${esc(BIO.groups[p.best])} 점수</h3>${pairHist(p)}
  <p class="small">이 점수 하나로 두 아형을 가르는 AUC = <b>${f3(Math.max(au, 1 - au))}</b> (${dir}). ${p.b}의 ${pct(p.cross_b)}, ${p.a}의 ${pct(p.cross_a)}가 상대 아형의 가운데 80% 범위 안에 있어, 이 환자들이 오분류의 주된 후보입니다.</p>
  <p class="small muted">유전자군별 AUC: ${Object.entries(p.group_auc).map(([k, v]) => `${esc(BIO.groups[k])} ${f2(Math.max(v, 1 - v))}`).join(' · ')}</p></div>
  <div><h3>${p.a}와 ${p.b}만 직접 비교한 상위 유전자</h3><div class="tbl"><table><thead><tr><th class="l">유전자</th><th>차이 (SD)</th><th>AUC</th><th class="l">높은 쪽</th></tr></thead><tbody>${rows}</tbody></table></div></div></div>
  <h3 style="margin-top:12px">이 쌍을 읽는 법</h3><ul class="find small">${PAIR_NOTE[PS.k] || PAIR_GENERIC}</ul>
  <p class="small muted">근거: ${['P09','T12','C09'].map(k => esc(BIO.refs[k])).join(' · ')}. 차이 = (B 평균 − A 평균) / 두 아형 합친 SD.</p>`;
  document.querySelectorAll('#pair-tbl tr[data-pair]').forEach(tr => { tr.onclick = () => { PS.k = tr.dataset.pair; document.querySelectorAll('#pair-tbl tr[data-pair]').forEach(x => x.classList.toggle('sel', x === tr)); drawPair(); }; });
}
// 분류기 탭: 확률 1·2위 아형 쌍에서 이 환자의 위치
function patientPairBox(px, raw, ps) {
  if (!BIO || !BIO.pairs || !BIO.gstat) return '';
  const o = px.map((v, i) => [v, i]).sort((a, b) => b[0] - a[0]), [i1, i2] = [o[0][1], o[1][1]];
  const a = BCLS[Math.min(i1, i2)], b = BCLS[Math.max(i1, i2)], p = BIO.pairs.find(q => q.a === a && q.b === b); if (!p) return '';
  const gi = new Map(M.genes.map((g, i) => [g, i])); let s = 0, n = 0;
  for (const g of BIO.group_genes[p.best]) { const k = gi.get(g), st = BIO.gstat[g]; if (k == null || !st || raw.e[k] == null || Number.isNaN(raw.e[k])) continue; s += (Math.log1p(raw.e[k]) - st[0]) / st[1]; n++; }
  if (!n) return '';
  const sc = s / n, gap = o[0][0] - o[1][0], gs = ps ? Math.abs(ps[i1] - ps[i2]) : 1, close = gap < 0.3 || gs < 0.3;
  return `<div style="margin-top:14px;padding-top:12px;border-top:1px solid var(--line)"><h3>헷갈리는 쌍 점검: ${a} vs ${b} ${close ? '<span class="chip warn">경계 사례</span>' : ''}</h3>
  <p class="small">두 아형의 확률 차이: XGBoost ${(gap * 100).toFixed(0)}%p${ps ? `, SGL ${(gs * 100).toFixed(0)}%p` : ''} (둘 중 하나라도 30%p 미만이면 경계 사례). 이 환자의 PAM50 ${esc(BIO.groups[p.best])} 점수(${n}개 유전자)는 <b>${sc >= 0 ? '+' : '−'}${f2(Math.abs(sc))}</b>입니다. 아래 분포에서 점선이 어느 아형 쪽에 있는지 보세요.</p>${pairHist(p, sc)}
  <p class="small muted">점수는 모형 입력에 있는 유전자만으로 계산해 분포(전체 군 유전자 기준)와 약간 다를 수 있습니다. 유전자 해석 탭의 "헷갈리는 아형 쌍"에서 이 쌍의 상세를 볼 수 있습니다.</p></div>`;
}

// ---------- 5. 아형 분류기
const TS = { src: "v0", uploaded: null, upCol: null, whatGene: null, whatDz: 0, cm: "sgl" };
const GI = new Map(M.genes.map((g, i) => [g.toUpperCase(), i])), MI = new Map(M.mirnas.map((m, i) => [mirnaKey(m), i])), CI = new Map(M.cpgs.map((c, i) => [c, i]));
RENDER.tool = () => {
  $("#t-tool").innerHTML = `
  <div class="panel"><h2>아형 분류기 <span class="chip warn">연구용 · 진단 목적 아님</span></h2>
   <p class="small">한 사람의 mRNA(정규화 count)·miRNA(정규화 count)·CpG(β) 값을 넣으면, 669명 전체로 학습한 세 모형(XGBoost·sparse group lasso·group lasso)이 PAM50 아형 확률을 낸다. 계산은 모두 이 브라우저 안에서 하고 파일은 어디로도 보내지 않는다. 예시는 <b>가상 환자</b>(같은 아형 환자 5명 원자료의 평균, 경계 사례는 두 아형 각 3명 평균)다.</p>
   <div class="controls"><span class="small muted">예시</span><div class="seg" id="t-virt">${D.virtual.map((v, i) => `<button data-v="v${i}" class="${i === 0 ? "on" : ""}">${esc(v.name.split(" · ")[0].replace("가상 ", ""))}</button>`).join("")}</div>
    <label class="small muted" for="t-file">또는 CSV 올리기</label><input type="file" id="t-file" accept=".csv,.tsv,.txt" multiple>
    <select id="t-col" hidden aria-label="환자 열 고르기"></select></div>
   <p class="small muted" id="t-src" style="margin-top:6px"></p>
   <details class="small" style="margin-top:4px"><summary>입력 형식</summary><p class="small" style="margin-top:6px">첫 열 = 특징 이름(유전자 기호, miRNA 이름 예: hsa-mir-21, CpG 예: cg00000029), 나머지 열 = 환자. 공개 자료(Zenodo 15175435)의 mRNA_NormCount·miRNA_NormCount·methyl_NormBeta 파일 형식을 그대로 받는다. 파일 여러 개를 한 번에 고를 수 있다. 없는 특징은 학습 자료 평균으로 채운다.</p>
   <pre class="mono small" style="background:var(--soft);padding:8px;border-radius:6px;overflow-x:auto">feature,환자1
ESR1,10234.5
hsa-mir-21,48211.0
cg00000029,0.4312</pre></details></div>
  <div class="grid g2"><div class="panel" id="t-pred"></div><div class="panel" id="t-contrib"></div></div>
  <div class="panel" id="t-what"></div>`;
  document.querySelectorAll("#t-virt button").forEach(b => b.onclick = () => { TS.src = b.dataset.v; TS.whatDz = 0; document.querySelectorAll("#t-virt button").forEach(x => x.classList.toggle("on", x === b)); runTool(); });
  $("#t-file").onchange = e => readFiles([...e.target.files]);
  $("#t-col").onchange = e => { TS.upCol = e.target.value; TS.whatDz = 0; runTool(); };
  runTool();
};
function parseTable(text) {
  const lines = text.split(/\r?\n/).filter(l => l.length); if (!lines.length) return null;
  const sep = (lines[0].match(/\t/g) || []).length > (lines[0].match(/,/g) || []).length ? "\t" : ",";
  const cells = l => l.split(sep).map(s => s.replace(/^"|"$/g, "").trim());
  const head = cells(lines[0]); const known = id => GI.has(id.toUpperCase()) || MI.has(mirnaKey(id)) || CI.has(id);
  let cols, start;
  if (!known(head[0]) && head.slice(1).some(h => isNaN(+h))) { cols = head.slice(1); start = 1; } else { cols = head.slice(1).map((_, i) => "열 " + (i + 1)); start = 0; }
  if (cols.length === 1) cols = ["업로드 환자"];
  const rows = []; for (let i = start; i < lines.length; i++) { const c = cells(lines[i]); rows.push([c[0], c.slice(1).map(Number)]); }
  return { cols, rows };
}
async function readFiles(files) {
  const up = { e: {}, m: {}, c: {}, cols: new Set(), n: { e: 0, m: 0, c: 0 } };
  for (const f of files) {
    const t = parseTable(await f.text()); if (!t) continue;
    t.cols.forEach(c => up.cols.add(c));
    for (const [id, vals] of t.rows) {
      let kind, idx;
      if (GI.has(id.toUpperCase())) { kind = "e"; idx = GI.get(id.toUpperCase()); }
      else if (MI.has(mirnaKey(id))) { kind = "m"; idx = MI.get(mirnaKey(id)); }
      else if (CI.has(id)) { kind = "c"; idx = CI.get(id); } else continue;
      t.cols.forEach((col, j) => { (up[kind][col] ||= {})[idx] = vals[j]; });
    }
  }
  if (!up.cols.size) { $("#t-src").textContent = "읽을 수 있는 열이 없습니다. 첫 열이 특징 이름인지 확인하세요."; return; }
  TS.uploaded = up; TS.src = "upload"; TS.upCol = [...up.cols][0]; TS.whatDz = 0;
  const sel = $("#t-col"); sel.innerHTML = [...up.cols].map(c => `<option>${esc(c)}</option>`).join(""); sel.hidden = up.cols.size < 2;
  document.querySelectorAll("#t-virt button").forEach(x => x.classList.remove("on"));
  runTool();
}
function currentRaw() {
  if (TS.src === "upload" && TS.uploaded) {
    const u = TS.uploaded, col = TS.upCol, pick = (kind, n) => Array.from({ length: n }, (_, i) => { const v = (u[kind][col] || {})[i]; return v == null || Number.isNaN(v) ? null : v; });
    const e = pick("e", M.genes.length), m = pick("m", M.mirnas.length), c = pick("c", M.cpgs.length);
    const cnt = a => a.filter(v => v != null).length;
    return { name: "업로드: " + col, e, m, c, qc: `일치한 특징: 유전자 ${cnt(e).toLocaleString()}/${M.genes.length.toLocaleString()} · miRNA ${cnt(m)}/${M.mirnas.length} · CpG ${cnt(c).toLocaleString()}/${M.cpgs.length.toLocaleString()}. 나머지는 학습 평균으로 채웠다.`, low: cnt(e) < M.genes.length * 0.5 };
  }
  const v = D.virtual[+TS.src.slice(1)];
  return { name: v.name, e: v.e, m: v.m, c: v.c, qc: "가상 환자: 모든 특징이 채워져 있다." };
}
function probBlock(title, p, note) {
  const k = p.indexOf(Math.max(...p));
  return `<h3>${title} <span class="small muted">${note}</span></h3>${CL.map((c, i) => `<div class="probrow"><span style="${i === k ? "font-weight:600" : ""}">${c}</span><div class="bar"><span style="width:${(p[i] * 100).toFixed(1)}%;background:${CLC[i]}"></span></div><span class="mono small">${(p[i] * 100).toFixed(1)}%</span></div>`).join("")}`;
}
function runTool() {
  const raw = currentRaw(), shift = {};
  if (TS.whatGene != null && TS.whatDz) shift[TS.whatGene.gi] = TS.whatDz * TS.whatGene.sd;
  const z = columnsFromRaw(M, raw.e, raw.m, raw.c, { shiftExpr: shift });
  const px = xgbProb(M, z), sgs = sglPredict(M, z), sgg = glPredict(M, z), ps = sgs.prob, pg = sgg.prob;
  const sg = TS.cm === "gl" ? sgg : sgs, cmName = TS.cm === "gl" ? "Group lasso" : "Sparse group lasso";
  const kx = px.indexOf(Math.max(...px)), kss = ps.indexOf(Math.max(...ps)), kg = pg.indexOf(Math.max(...pg)), agree = kx === kss && kx === kg;
  const ks = TS.cm === "gl" ? kg : kss;
  $("#t-src").innerHTML = `<b>${esc(raw.name)}</b> · ${esc(raw.qc)}` + (raw.low ? ' <span class="chip bad">유전자가 절반 넘게 비어 있어 결과를 믿기 어렵다</span>' : "");
  $("#t-pred").innerHTML = probBlock("XGBoost", px, "예측 모형") + `<div style="height:12px"></div>` + probBlock("Sparse group lasso", ps, "해석 모형") + `<div style="height:12px"></div>` + probBlock("Group lasso", pg, "해석 모형 · 채널 묶음 선택") +
    `<p style="margin-top:12px">${agree ? `<span class="chip good">세 모형 일치: ${CL[kx]}</span>` : `<span class="chip warn">모형 불일치: XGBoost ${CL[kx]} · SGL ${CL[kss]} · GL ${CL[kg]}</span>`} ${Math.max(...px) < 0.6 ? '<span class="chip warn">XGBoost 확신도 60% 미만</span>' : ""}</p>${patientPairBox(px, raw, ps)}
    <p class="small muted">교차검증 성능: XGBoost macro-F1 ${f3(byId.r_XGB_channels.metrics.f1_macro[0])}, SGL ${f3(byId.r_SGL_channels.metrics.f1_macro[0])}, GL ${f3(byId.r_GL_channels.metrics.f1_macro[0])}. Luminal B 경계가 가장 어렵다(F1 ${f3(byId.r_XGB_channels.metrics.f1_LumB[0])} / ${f3(byId.r_SGL_channels.metrics.f1_LumB[0])}).</p>`;
  // 기여도: SGL 예측 아형의 계수 × 값
  const top = sg.contrib[ks].filter(d => Math.abs(d[1]) > 1e-9).sort((a, b) => Math.abs(b[1]) - Math.abs(a[1])).slice(0, 14);
  const W = 470, rowH = 20, L = 150, R = 50, T = 4, H = T + top.length * rowH + 26, m = Math.max(0.1, ...top.map(d => Math.abs(d[1]))), x = lin(-m, m, L + 48, W - R);
  let s = `<line x1="${x(0)}" x2="${x(0)}" y1="${T}" y2="${H - 22}" stroke="var(--ink)"/>` + ticks(-m, m, 4).map(t => `<text x="${x(t)}" y="${H - 8}" text-anchor="middle">${+t.toFixed(2)}</text>`).join("");
  top.forEach(([j, v], i) => { const y = T + i * rowH, ch = M.col_ch[j], gname = M.genes[M.col_gene[j]];
    s += `<text x="${L - 8}" y="${y + 14}" text-anchor="end" class="ink">${esc(gname)} · ${CHN[ch]}</text><rect x="${Math.min(x(0), x(v))}" y="${y + 3}" width="${Math.abs(x(v) - x(0))}" height="${rowH - 6}" fill="${CHC[ch]}"/><text x="${v > 0 ? x(v) + 4 : x(v) - 4}" y="${y + 14}" text-anchor="${v > 0 ? "start" : "end"}" class="mono" style="font-size:10.5px">${sgn(v)}</text>`; });
  $("#t-contrib").innerHTML = `<div class="controls" style="justify-content:space-between"><h3 style="margin:0">왜 ${CL[ks]}인가 <span class="small muted">${cmName}: 계수 × 표준화 값, 상위 ${top.length}개</span></h3>
   <div class="seg" id="t-cm"><button data-m="sgl" class="${TS.cm === "sgl" ? "on" : ""}">SGL</button><button data-m="gl" class="${TS.cm === "gl" ? "on" : ""}">GL</button></div></div>${svgWrap(W, H, s, "기여도")}${legend(CHN.map((n, k) => [CHC[k], n]))}
   <p class="small muted" style="margin-top:6px">오른쪽(+)은 ${CL[ks]} 쪽으로, 왼쪽(−)은 반대로 민다. 값은 학습 자료 평균 대비 이 환자의 위치에 계수를 곱한 것이다.</p>`;
  // 가정 바꿔 보기
  const cand = [...new Set(top.map(([j]) => M.col_gene[j]))].slice(0, 10).map(gi => { const j = M.col_gene.findIndex((g, jj) => g === gi && M.col_ch[jj] === 0); return j >= 0 ? { gi, sd: M.sd[j], name: M.genes[gi] } : null; }).filter(Boolean);
  if (!TS.whatGene || !cand.find(c => c.gi === TS.whatGene.gi)) { if (!TS.whatDz) TS.whatGene = cand[0] || null; }
  $("#t-what").innerHTML = TS.whatGene ? `<h3>가정 바꿔 보기 <span class="small muted">한 유전자의 발현만 바꾸면 세 모형이 어떻게 반응하는가</span></h3>
   <div class="controls"><select id="w-gene" aria-label="바꿀 유전자">${cand.map(c => `<option value="${c.gi}" ${c.gi === TS.whatGene.gi ? "selected" : ""}>${esc(c.name)}</option>`).join("")}</select>
   <input type="range" id="w-dz" min="-3" max="3" step="0.25" value="${TS.whatDz}" aria-label="발현 변화 (SD)" style="flex:1;min-width:160px"><span class="mono" id="w-val">${TS.whatDz > 0 ? "+" : ""}${TS.whatDz} SD</span>
   <button class="btn" id="w-reset">되돌리기</button></div>
   <p class="small muted" style="margin-top:6px">모형의 반응일 뿐 그 유전자를 바꿨을 때의 생물학적 효과가 아니다. 상관된 다른 유전자는 그대로 둔다.</p>` : "";
  document.querySelectorAll("#t-cm button").forEach(b => b.onclick = () => { TS.cm = b.dataset.m; runTool(); });
  if (TS.whatGene) {
    $("#w-gene").onchange = e => { TS.whatGene = cand.find(c => c.gi === +e.target.value); TS.whatDz = 0; runTool(); };
    $("#w-dz").oninput = e => { TS.whatDz = +e.target.value; runTool(); };
    $("#w-reset").onclick = () => { TS.whatDz = 0; runTool(); };
  }
}

// ---------- 자체 점검 · 시작
(function selfCheck() {
  let worst = 0;
  try { for (const v of D.virtual) { const z = columnsFromRaw(M, v.e, v.m, v.c); const px = xgbProb(M, z), ps = sglPredict(M, z).prob, pg = glPredict(M, z).prob; for (let c = 0; c < 4; c++) worst = Math.max(worst, Math.abs(px[c] - v.ref_xgb[c]), Math.abs(ps[c] - v.ref_sgl[c]), Math.abs(pg[c] - v.ref_gl[c])); } }
  catch (e) { worst = Infinity; }
  const el = $("#selfcheck"); const ok = worst < 1e-4;
  el.className = "badge chip " + (ok ? "good" : "bad");
  el.textContent = ok ? `자체 점검 통과: 가상 환자 ${D.virtual.length}명 JS = Python (최대 차이 ${worst.toExponential(1)})` : "자체 점검 실패: 모형 계산이 기준값과 다르다";
})();
const start = (location.hash || "").slice(1);
show(["overview", "models", "glasso", "assump", "genes", "tool"].includes(start) ? start : "overview");
