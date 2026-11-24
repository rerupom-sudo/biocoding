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

// ---------- 탭
const RENDER = {}; const done = {};
function show(tab) {
  document.querySelectorAll("nav.tabs button").forEach(b => b.setAttribute("aria-selected", b.dataset.tab === tab));
  document.querySelectorAll("section.tab").forEach(s => s.hidden = s.id !== "t-" + tab);
  if (!done[tab]) { RENDER[tab](); done[tab] = true; }
  try { history.replaceState(null, "", "#" + tab); } catch (e) { }
}
document.querySelectorAll("nav.tabs button").forEach(b => b.addEventListener("click", () => show(b.dataset.tab)));

// ---------- 1. 요약
RENDER.overview = () => {
  const nested = D.models.filter(m => m.group === "nested" && m.id !== "n_GAIN").sort((a, b) => b.metrics.f1_macro[0] - a.metrics.f1_macro[0]);
  const best = nested[0], x5 = byId["r_XGB_channels"], sgl = byId["r_SGL_channels"];
  const r7sel = nested.filter(m => (m.selection.channels || 0) >= 8).length;
  const tiles = [
    ["GAIN-BRCA 재평가", GAIN.metrics.f1_macro[0], "δ + DNN, 논문 설정. 논문 보고 정확도 0.92 → 같은 조건 " + f3(GAIN.metrics.accuracy[0])],
    ["중첩 교차검증 최고", best.metrics.f1_macro[0], best.label + " · 유전자 2,000 · 표현까지 내부 선택"],
    ["R7 + XGBoost", x5.metrics.f1_macro[0], "유전자 5,000 · 예측 모형 · AUROC " + f3(x5.metrics.auroc_macro[0])],
    ["R7 + Sparse group lasso", sgl.metrics.f1_macro[0], "해석 모형 · group lasso " + f3(byId.r_GL_channels.metrics.f1_macro[0]) + " · ECE " + f3(sgl.metrics.ece[0])]];
  const cn = D.meta.class_n, tot = D.meta.n;
  $("#t-overview").innerHTML = `
  <div class="grid g4">${tiles.map(t => `<div class="panel kpi"><div class="l">${esc(t[0])}</div><div class="v">${f3(t[1])}</div><div class="l">macro-F1 (5겹 × 3반복 평균)</div><div class="d muted">${esc(t[2])}</div></div>`).join("")}</div>
  <div class="grid g2">
    <div class="panel"><h2>핵심 결과</h2><ul class="find">
      <li><b>GAIN-BRCA의 δ 변환은 이득이 검출되지 않았다.</b> 같은 분류기에서 δ와 mRNA 단독, 무작위로 섞은 δ의 차이가 모두 0.01 이내였다.</li>
      <li><b>조절 정보는 곱셈으로 누르지 않고 채널로 나눌 때 쓸모가 있었다.</b> 분류기 15종 중 ${r7sel}종이 중첩 교차검증 안에서 R7(채널 분리)을 절반 이상의 겹에서 골랐다.</li>
      <li><b>단순한 모형이 GAIN-BRCA보다 macro-F1이 약 0.08~0.10 높았다.</b> 상위 6개 분류기(0.852~0.863)는 서로 구분되지 않았다.</li>
      <li><b>예측은 XGBoost, 해석은 sparse group lasso로 역할을 나눈다.</b> XGBoost가 15개 지표 중 대부분에서 1위였다. SHAP이 "얼마나 중요한가"를 준다면, sparse group lasso는 방향, odds 비로 읽는 크기, 작은 선택 목록, 선택 확률을 더한다 → '그룹 라쏘' 탭.</li>
      <li><b>Group lasso와 sparse group lasso는 성능이 같고 해석 방식이 다르다.</b> macro-F1 ${f3(byId.r_GL_channels.metrics.f1_macro[0])} vs ${f3(byId.r_SGL_channels.metrics.f1_macro[0])}. 채널이 2개 이상인 유전자를 고를 때 group lasso는 ${(D.gcmp.find(g => g.model === "GL" && g.rep === "channels").all_ch * 100).toFixed(0)}% 모든 채널을 함께 넣고, sparse group lasso는 ${(100 - D.gcmp.find(g => g.model === "SGL" && g.rep === "channels").all_ch * 100).toFixed(0)}%에서 필요한 채널만 골랐다 → '그룹 라쏘' 탭.</li>
      <li><b>조절 관계를 섞어도 성능은 같았다.</b> 채널의 이득은 올바른 조절 짝보다 miRNA·CpG 정보를 더 넣은 데서 왔다. 해석은 안정성 선택을 통과하고 섞은 대조에서 사라지는 채널만 쓴다.</li>
    </ul></div>
    <div class="panel"><h2>연구 흐름</h2>
      <div class="steps">
        <div><b>1 재현</b>공개 코드·자료로 GAIN-BRCA 재평가, 코드 오류 정리</div>
        <div><b>2 가정 점검</b>miRNA·CpG–발현 관계, 억제 크기, 1:1 무게, δ의 이득</div>
        <div><b>3 표현 비교</b>R1 mRNA · R4 연결 · R5 δ · R7 채널 분리 + 섞은 대조</div>
        <div><b>4 분류기 15종</b>중첩 교차검증, 표현·하이퍼파라미터 내부 선택</div>
        <div><b>5 R7 확장</b>XGBoost · group lasso · sparse group lasso · GAIN-L, 안정성 선택·SHAP</div>
        <div><b>6 도구</b>이 대시보드: 결과 탐색과 가상 환자 분류</div>
      </div>
      <h3 style="margin-top:14px">자료</h3>
      ${CL.map((c, i) => `<div class="probrow"><span>${c} <span class="muted small">${cn[i]}명</span></span><div class="bar"><span style="width:${cn[i] / tot * 100}%;background:${CLC[i]}"></span></div><span class="mono small">${(cn[i] / tot * 100).toFixed(0)}%</span></div>`).join("")}
      <p class="small muted" style="margin-top:8px">유전자 ${D.meta.n_genes_all.toLocaleString()}개 · miRNA ${D.meta.n_mirna}개 · CpG ${D.meta.n_cpg.toLocaleString()}개. 조절 짝(정규화 후) miRNA ${D.meta.pairs.mirna.toLocaleString()}쌍, CpG ${D.meta.pairs.cpg.toLocaleString()}쌍.</p>
    </div>
  </div>
  <p class="note">모든 수치는 예비 결과다. TCGA-BRCA 669명 한 자료의 교차검증이며 외부 검증은 아직 하지 않았다. 대시보드 안 수치는 분석 결과표(집계)에서 직접 읽었다.</p>`;
};

// ---------- 2. 모형 비교
const MS = { group: "nested", metric: "f1_macro", sel: null, sortKey: "f1_macro", sortDir: -1 };
RENDER.models = () => {
  $("#t-models").innerHTML = `
  <div class="panel"><div class="controls">
    <div class="seg" id="m-group"><button data-g="nested" class="on">중첩 교차검증 · 분류기 15종 (유전자 2,000)</button><button data-g="r7">R7 확장 (유전자 5,000)</button></div>
    <label class="small muted" for="m-metric">지표</label><select id="m-metric">${MET.map(m => `<option value="${m[0]}">${m[1]}${m[2] < 0 ? " (낮을수록 좋음)" : ""}</option>`).join("")}</select>
  </div>
  <p class="small muted" id="m-desc" style="margin-top:8px"></p></div>
  <div class="grid g2"><div class="panel"><h3 id="m-chart-title"></h3><div id="m-chart"></div><div id="m-legend"></div></div>
  <div class="panel" id="m-detail"></div></div>
  <div class="panel"><h3>전체 지표 <span class="small muted">(3반복 평균, 열 제목을 누르면 정렬, 굵은 값 = 그 열 최고)</span></h3><div class="tbl" id="m-table"></div></div>
  <div class="panel" id="m-pairs"></div>`;
  document.querySelectorAll("#m-group button").forEach(b => b.onclick = () => { MS.group = b.dataset.g; MS.sel = null; document.querySelectorAll("#m-group button").forEach(x => x.classList.toggle("on", x === b)); drawModels(); });
  $("#m-metric").onchange = e => { MS.metric = e.target.value; MS.sortKey = e.target.value; MS.sortDir = METD[MS.metric] > 0 ? -1 : 1; drawModels(); };
  drawModels();
};
const FAMC = { "논문 기준": "var(--muted)", "회귀": "var(--chan-e)", "앙상블": "var(--accent)", "재현": "var(--bad)", "R7 확장": "var(--accent)", "섞은 대조": "var(--chan-m)" };
function groupModels() { return D.models.filter(m => m.group === MS.group); }
function drawModels() {
  const ms = groupModels(), k = MS.metric, dir = METD[k];
  $("#m-desc").textContent = MS.group === "nested"
    ? "외부 층화 5겹 × 3반복. 표현(R1·R4·R5·R7)과 하이퍼파라미터를 내부 3겹에서 고르고 외부 겹에서 한 번만 평가했다. GAIN-BRCA는 논문 설정 그대로 δ 표현에 고정."
    : "R7 채널 분리, 훈련 겹 분산 상위 유전자 5,000개, 같은 외부 분할. 벌점은 내부 3겹에서 선택. '섞은 연결'은 조절자–프로필 대응을 무작위로 바꾼 대조다. group lasso·sparse group lasso의 채널 선택과 계수는 '그룹 라쏘' 탭에서 본다.";
  const rows = ms.slice().sort((a, b) => dir * (b.metrics[k][0] - a.metrics[k][0]));
  if (!MS.sel || !rows.find(r => r.id === MS.sel)) MS.sel = rows[0].id;
  const vals = rows.flatMap(r => [r.metrics[k][0] - (r.metrics[k][1] || 0), r.metrics[k][0] + (r.metrics[k][1] || 0)]).concat([GAIN.metrics[k][0]]);
  let lo = Math.min(...vals), hi = Math.max(...vals); const pad = (hi - lo) * 0.08 || 0.01; lo -= pad; hi += pad;
  const W = 560, rowH = 22, L = 170, R = 20, T = 8, H = T + rows.length * rowH + 30;
  const x = lin(lo, hi, L, W - R);
  let s = `<g class="grid">${ticks(lo, hi, 5).map(t => `<line x1="${x(t)}" x2="${x(t)}" y1="${T}" y2="${H - 26}"/>`).join("")}</g>`;
  s += ticks(lo, hi, 5).map(t => `<text x="${x(t)}" y="${H - 12}" text-anchor="middle">${+t.toFixed(3)}</text>`).join("");
  const gx = x(GAIN.metrics[k][0]);
  s += `<line x1="${gx}" x2="${gx}" y1="${T}" y2="${H - 26}" stroke="var(--bad)" stroke-dasharray="4 3"/><text x="${gx + 4}" y="${H - 30}" style="fill:var(--bad)">GAIN-BRCA</text>`;
  rows.forEach((r, i) => {
    const y = T + i * rowH + rowH / 2, v = r.metrics[k][0], sd = r.metrics[k][1] || 0, c = FAMC[r.family] || "var(--ink)";
    const on = r.id === MS.sel;
    s += `<g data-id="${r.id}" style="cursor:pointer"><rect x="0" y="${y - rowH / 2}" width="${W}" height="${rowH}" fill="${on ? "var(--soft)" : "transparent"}"/>
      <text x="${L - 8}" y="${y + 4}" text-anchor="end" class="${on ? "ink" : ""}">${esc(r.label)}</text>
      <line x1="${x(v - sd)}" x2="${x(v + sd)}" y1="${y}" y2="${y}" stroke="${c}" stroke-width="2"/>
      <circle cx="${x(v)}" cy="${y}" r="4.5" fill="${c}"/><text x="${Math.min(x(v + sd) + 6, W - 34)}" y="${y + 4}" class="ink mono" style="font-size:10.5px">${f3(v)}</text></g>`;
  });
  $("#m-chart-title").textContent = METL[k] + (dir < 0 ? " (낮을수록 좋음)" : "") + " · 점 = 평균, 막대 = 반복 간 SD";
  $("#m-chart").innerHTML = svgWrap(W, H, s, METL[k] + " 모형 비교");
  $("#m-chart").querySelectorAll("g[data-id]").forEach(g => g.onclick = () => { MS.sel = g.dataset.id; drawModels(); });
  const fams = [...new Set(rows.map(r => r.family))];
  $("#m-legend").innerHTML = legend(fams.map(f => [FAMC[f], f]).concat([["var(--bad)", "점선 = GAIN-BRCA (δ + DNN)"]]));
  drawTable(ms); drawDetail(byId[MS.sel]); drawPairs();
}
function drawTable(ms) {
  const cols = ["f1_macro", "balanced_acc", "mcc", "auroc_macro", "auprc_macro", "auprc_HER2E", "f1_LumB", "f1_HER2E", "log_loss", "brier", "ece"];
  const best = Object.fromEntries(cols.map(c => [c, METD[c] > 0 ? Math.max(...ms.map(m => m.metrics[c][0])) : Math.min(...ms.map(m => m.metrics[c][0]))]));
  const rows = ms.slice().sort((a, b) => MS.sortDir * (a.metrics[MS.sortKey][0] - b.metrics[MS.sortKey][0]));
  const selCol = MS.group === "nested";
  let h = `<table><thead><tr><th class="l">모형</th><th class="l">계열</th>${cols.map(c => `<th class="sort" data-k="${c}">${METL[c]}${MS.sortKey === c ? (MS.sortDir < 0 ? " ▼" : " ▲") : ""}</th>`).join("")}${selCol ? '<th class="l">고른 표현 (15겹)</th>' : ""}</tr></thead><tbody>`;
  for (const m of rows) {
    const sel = Object.entries(m.selection || {}).sort((a, b) => b[1] - a[1]).map(([r, n]) => `${REPL[r] || r} ${n}`).join(" · ");
    h += `<tr data-id="${m.id}" class="${m.id === MS.sel ? "sel" : ""}"><td class="l">${esc(m.label)}</td><td class="l muted">${m.family}</td>${cols.map(c => `<td>${m.metrics[c][0] === best[c] ? "<b>" + f3(m.metrics[c][0]) + "</b>" : f3(m.metrics[c][0])}</td>`).join("")}${selCol ? `<td class="l small">${sel}</td>` : ""}</tr>`;
  }
  $("#m-table").innerHTML = h + "</tbody></table>";
  $("#m-table").querySelectorAll("th.sort").forEach(th => th.onclick = () => { const k = th.dataset.k; MS.sortDir = MS.sortKey === k ? -MS.sortDir : (METD[k] > 0 ? -1 : 1); MS.sortKey = k; drawTable(ms); });
  $("#m-table").querySelectorAll("tbody tr").forEach(tr => tr.onclick = () => { MS.sel = tr.dataset.id; drawModels(); });
}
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
RENDER.glasso = () => {
  const gl = gcmp("GL", "channels"), sg = gcmp("SGL", "channels"), gls = gcmp("GL", "channels_shuffled"), sgs = gcmp("SGL", "channels_shuffled");
  const mGL = byId.r_GL_channels, mSG = byId.r_SGL_channels;
  const tbl = ["r_XGB_channels", "r_EN_channels", "r_GL_channels", "r_SGL_channels", "r_GL_channels_shuffled", "r_SGL_channels_shuffled"].map(i => byId[i]);
  const cols = ["f1_macro", "mcc", "auroc_macro", "auprc_macro", "auprc_HER2E", "f1_LumB", "f1_HER2E", "log_loss", "brier", "ece"];
  const pairRow = (a, b) => { const P = D.contrasts_r7.filter(p => p.a === a && p.b === b); return P.length ? `<tr style="cursor:default"><td class="l">${a} − ${b}</td>${["f1_macro", "mcc", "auroc_macro", "auprc_macro", "log_loss", "brier", "ece"].map(m => { const r = P.find(p => p.metric === m); const sig = r.lo > 0 || r.hi < 0, better = sig && ((METD[m] > 0) === (r.diff > 0)); return `<td title="[${f3(r.lo)}, ${f3(r.hi)}]">${sig ? `<span class="chip ${better ? "good" : "bad"}">${sgn(r.diff)}</span>` : `<span class="muted">${sgn(r.diff)}</span>`}</td>`; }).join("")}</tr>` : ""; };
  const links = D.contrasts_links.filter(c => /group lasso/i.test(c.a) && /섞은/.test(c.b));
  $("#t-glasso").innerHTML = `
  <div class="grid g2"><div class="panel"><h2>Group lasso와 sparse group lasso</h2>
    <p class="small">R7 표현에서 유전자 하나는 <b>발현·miRNA·CpG 채널 묶음(그룹)</b>이다. 연결된 조절자가 없으면 그 채널은 없다. 두 방법 모두 one-vs-rest 로지스틱 회귀에 벌점을 붙여 아형마다 계수를 고른다.</p>
    <div class="formula">Group lasso: λ Σ<sub>g</sub> √p<sub>g</sub> ‖w<sub>g</sub>‖₂</div>
    <div class="formula" style="margin-top:6px">Sparse group lasso: λ [ τ‖w‖₁ + (1 − τ) Σ<sub>g</sub> √p<sub>g</sub> ‖w<sub>g</sub>‖₂ ],  τ = 0.5</div>
    <p class="small" style="margin-top:8px">그룹 벌점(‖w<sub>g</sub>‖₂)은 유전자 단위로 "쓸지 말지"를 정한다. Group lasso는 그룹 벌점만 있어 유전자를 고르면 그 유전자의 채널을 모두 함께 쓴다. Sparse group lasso는 L1 벌점(‖w‖₁)을 더해 고른 유전자 안에서도 쓸모없는 채널을 0으로 만든다. 그래서 "이 유전자의 어느 오믹스가 아형을 가르는가"를 계수로 답할 수 있다.</p>
    <p class="small muted">벌점 λ = 비율 × α<sub>max</sub>(모든 계수가 0이 되는 최소값), 비율은 0.1~0.005 중 내부 3겹 macro-F1로 골랐다. 풀이: 재시작 FISTA + 활성 집합·KKT 검사.</p></div>
   <div class="panel"><h3>선택 방식 예시 <span class="small muted">(그림 설명용 가상 예)</span></h3>${schematicSvg()}${legend(CHN.map((n, k) => [CHC[k], n + " 채널 선택"]).concat([["var(--soft)", "0으로 줄어듦"]]))}
    <p class="small muted" style="margin-top:6px">점선 칸은 연결된 조절자가 없어 처음부터 없는 채널이다.</p></div></div>
  <div class="grid g4">
    <div class="panel kpi"><div class="l">macro-F1 (GL / SGL)</div><div class="v">${f3(mGL.metrics.f1_macro[0])} / ${f3(mSG.metrics.f1_macro[0])}</div><div class="d muted">차이 ${sgn(D.contrasts_r7.find(p => p.a === "Sparse group lasso" && p.b === "Group lasso" && p.metric === "f1_macro").diff)}, 구간이 0을 포함</div></div>
    <div class="panel kpi"><div class="l">채널을 전부 함께 고른 비율</div><div class="v">${(gl.all_ch * 100).toFixed(0)}% / ${(sg.all_ch * 100).toFixed(0)}%</div><div class="d muted">GL / SGL, 채널 2개 이상 유전자를 고른 경우</div></div>
    <div class="panel kpi"><div class="l">외부 겹 간 선택 유전자 Jaccard</div><div class="v">${f3(gl.jaccard)} / ${f3(sg.jaccard)}</div><div class="d muted">GL / SGL, 1이면 15겹이 같은 유전자를 고름</div></div>
    <div class="panel kpi"><div class="l">15겹 중 12겹 이상 선택된 유전자</div><div class="v">${gl.stable12} / ${sg.stable12}</div><div class="d muted">GL / SGL, 그중 PAM50 ${gl.pam50} / ${sg.pam50}개</div></div>
  </div>
  ${vsShapPanel()}
  <div class="panel"><h3>성능 (R7, 유전자 5,000, 5겹 × 3반복 평균, 굵은 값 = 열 최고)</h3><div class="tbl"><table><thead><tr><th class="l">모형</th>${cols.map(c => `<th>${METL[c]}</th>`).join("")}</tr></thead><tbody>
   ${(() => { const best = Object.fromEntries(cols.map(c => [c, METD[c] > 0 ? Math.max(...tbl.map(m => m.metrics[c][0])) : Math.min(...tbl.map(m => m.metrics[c][0]))]));
     return tbl.map(m => `<tr style="cursor:default"><td class="l">${esc(m.label)}</td>${cols.map(c => `<td>${m.metrics[c][0] === best[c] ? "<b>" + f3(m.metrics[c][0]) + "</b>" : f3(m.metrics[c][0])}</td>`).join("")}</tr>`).join(""); })()}
   </tbody></table></div>
   <h3 style="margin-top:14px">지표별 차이 (환자 단위 짝지은 bootstrap, 마우스를 올리면 95% 구간)</h3><div class="tbl"><table><thead><tr><th class="l">비교</th>${["f1_macro", "mcc", "auroc_macro", "auprc_macro", "log_loss", "brier", "ece"].map(m => `<th>${METL[m]}</th>`).join("")}</tr></thead><tbody>
   ${pairRow("Sparse group lasso", "Group lasso")}${pairRow("Group lasso", "XGBoost")}${pairRow("Sparse group lasso", "XGBoost")}${pairRow("Sparse group lasso", "Elastic-net")}</tbody></table></div>
   <p class="small muted" style="margin-top:6px">조절 관계를 섞은 대조(macro-F1): ${links.map(c => `${c.a} − ${c.b} ${sgn(c.diff)} [${f3(c.lo)}, ${f3(c.hi)}]`).join(" · ")}. 두 방법 모두 올바른 조절 짝의 이득은 검출되지 않았다.</p></div>
  <div class="grid g2"><div class="panel"><h3>고른 유전자 안에서 채널을 몇 개 썼나</h3>
    ${kdistSvg([{ label: "Group lasso · 실제 연결", k: gl.k_dist, all: gl.all_ch }, { label: "Sparse group lasso · 실제 연결", k: sg.k_dist, all: sg.all_ch }, { label: "Group lasso · 섞은 연결", k: gls.k_dist, all: gls.all_ch }, { label: "Sparse group lasso · 섞은 연결", k: sgs.k_dist, all: sgs.all_ch }])}
    ${legend([["color-mix(in srgb, var(--accent) 25%, transparent)", "채널 1개"], ["color-mix(in srgb, var(--accent) 55%, transparent)", "채널 2개"], ["color-mix(in srgb, var(--accent) 90%, transparent)", "채널 3개"]])}
    <p class="small muted" style="margin-top:6px">채널이 2개 이상 있는 유전자가 선택된 경우(외부 15겹 × 아형)만 센다. 오른쪽 숫자 = 가능한 채널을 전부 고른 비율. Group lasso는 구조상 항상 100%다.</p></div>
   <div class="panel"><h3>0이 아닌 계수의 채널 몫과 안정성</h3><div class="tbl"><table><thead><tr><th class="l">모형 · 연결</th><th>벌점 비율</th><th>0 아닌 계수</th><th>적합당 유전자</th><th>Jaccard</th><th>12/15 이상</th><th>발현 / miRNA / CpG 몫</th></tr></thead><tbody>
    ${[gl, gls, sg, sgs].map(g => `<tr style="cursor:default"><td class="l">${g.model === "GL" ? "Group lasso" : "Sparse group lasso"} · ${g.rep === "channels" ? "실제" : "섞은"}</td><td>${g.penalty}</td><td>${g.nnz}</td><td>${Math.round(g.genes_per_fit)}</td><td>${f3(g.jaccard)}</td><td>${g.stable12}</td><td>${g.share.map(f2).join(" / ")}</td></tr>`).join("")}
    </tbody></table></div>
    <p class="small muted" style="margin-top:6px">벌점 비율·0 아닌 계수는 15겹 중앙값(아형 4개 합). 조절 채널(miRNA·CpG)의 몫은 실제 연결과 섞은 연결이 비슷하다. 채널 계수를 조절 효과로 읽을 근거는 약하다는 뜻이다.</p></div></div>
  <div class="panel"><div class="controls" style="justify-content:space-between"><h3 style="margin:0">아형별 효과 크기: 같은 아형에서 두 방법이 고른 상위 10개 유전자</h3>
    <div class="seg" id="gl-cls">${CL.map((c, i) => `<button data-i="${i}" class="${i === 0 ? "on" : ""}">${c}</button>`).join("")}</div></div>
    <div class="grid g2" id="gl-heat" style="margin-top:10px"></div>
    <p class="small muted">칸 = 외부 15겹 평균 계수(1 SD 당 log-odds, 선택되지 않은 겹은 0). 빨강 = 그 아형 쪽, 파랑 = 반대쪽, 점선 = 없는 채널, * = PAM50 유전자. Group lasso는 고른 유전자의 모든 채널에 계수가 붙고, sparse group lasso는 일부 채널만 남는다.</p></div>
  <div class="panel"><h3>안정성 선택 (sparse group lasso, 전체 669명 절반 부표본 100회, π ≥ 0.6)</h3><div class="tbl" id="gl-stab" style="max-height:420px;overflow:auto"></div>
    <p class="small muted" style="margin-top:6px">π = 100회 중 그 (아형, 유전자, 채널)이 0이 아닌 비율. 방향 = 계수가 양수인 비율. '섞은 연결에도 있음'이 아니오인 조절 채널이 해석 후보다.</p></div>
  <div class="panel"><h3>해석 정리</h3><div class="tbl"><table><thead><tr><th class="l">질문</th><th class="l">Group lasso</th><th class="l">Sparse group lasso</th></tr></thead><tbody>
    ${[["예측 성능", `macro-F1 ${f3(mGL.metrics.f1_macro[0])}, XGBoost보다 낮음`, `macro-F1 ${f3(mSG.metrics.f1_macro[0])}, group lasso와 차이 없음`],
       ["어떤 유전자가 중요한가", "유전자 단위로 답함", "유전자 단위로 답함"],
       ["그 유전자의 어느 오믹스가 중요한가", "답하지 못함: 채널을 항상 함께 고름", `답함: ${(100 - sg.all_ch * 100).toFixed(0)}%에서 일부 채널만 고름`],
       ["선택이 겹마다 같은가", `Jaccard ${f3(gl.jaccard)}`, `Jaccard ${f3(sg.jaccard)}, 안정성 선택으로 보완`],
       ["채널 계수를 조절 효과로 읽을 수 있나", "섞은 대조와 채널 몫이 비슷해 근거 약함", "같음. 섞은 대조에서 사라지는 안정 특징만 해석 후보"]].map(r => `<tr style="cursor:default"><td class="l">${r[0]}</td><td class="l" style="white-space:normal">${r[1]}</td><td class="l" style="white-space:normal">${r[2]}</td></tr>`).join("")}
    </tbody></table></div>
    <p class="small" style="margin-top:8px"><b>권장</b>: 예측은 XGBoost, 해석은 sparse group lasso. Group lasso는 같은 성능에 채널 정보가 덜 나와 해석 모형으로도 sparse group lasso에 밀린다.</p></div>`;
  document.querySelectorAll("#gl-cls button").forEach(b => b.onclick = () => { GLS.cls = +b.dataset.i; document.querySelectorAll("#gl-cls button").forEach(x => x.classList.toggle("on", x === b)); drawGlHeat(); });
  drawGlHeat(); drawGlStab(); drawVsCard();
  document.querySelectorAll("#vs-ex button").forEach(b => b.onclick = () => { VS.ex = +b.dataset.i; document.querySelectorAll("#vs-ex button").forEach(x => x.classList.toggle("on", x === b)); drawVsCard(); });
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
  const sc = D.shap_cmp, ss = D.stab_sel.find(r => r.rep === "channels" && r.thr === 0.6), sg = gcmp("SGL", "channels");
  const sv = D.shap_vs, jS = sv.map(r => r.jacc_top50_SHAP), jG = sv.map(r => r.jacc_top50_SGL), pS = sv.map(r => r.pam50_top50_SHAP), pG = sv.map(r => r.pam50_top50_SGL);
  const rng = a => `${f2(Math.min(...a))}~${f2(Math.max(...a))}`, rngi = a => `${Math.min(...a)}~${Math.max(...a)}`;
  const rows = [
    ["방향", "평균 |SHAP|은 크기만 준다. 방향은 의존도 그림을 따로 봐야 하고, 비선형이면 한 부호로 요약되지 않는다.", "계수 부호가 아형·채널마다 바로 방향을 준다.", `안정 특징 ${ss.n_features}개 모두 100회 중 95% 이상 같은 부호`, 1],
    ["크기의 단위", "XGBoost 그 아형 출력(margin) 기여의 평균. 자료 분포와 모형 구조에 따라 바뀌어 다른 연구와 비교하기 어렵다.", "1 SD 당 일대다(그 아형 대 나머지) 하위모형의 log-odds. exp(계수) = 그 하위모형의 odds 비.", "Basal의 TFF1 CpG +0.52 → 1 SD 높을 때 ‘Basal 대 나머지’ odds ×1.68", 1],
    ["몇 개를 고르나", `모형이 쓴 거의 모든 유전자에 0 아닌 값(아형마다 중앙값 약 ${Math.round(sc.shap_nonzero)}개). 중요도 80%를 채우는 데 ${sc.shap_80}개라 자를 기준을 따로 정해야 한다.`, `0과 0 아님으로 직접 고른다(아형마다 중앙값 ${sc.sgl_genes}개).`, "작은 유전자 목록이 바로 나온다", 1],
    ["유전자 안의 채널", `어느 채널을 썼는지는 SHAP도 보인다(상위 유전자의 가장 큰 채널 몫 평균 ${(sc.shap_maxshare * 100).toFixed(0)}%).`, `채널마다 부호 있는 조건부 효과를 함께 준다. 같은 유전자의 "조절자 ↑, 발현 ↓" 패턴을 읽을 수 있다.`, "TFF1·SLC44A4·BNIPL: CpG +, 발현 − / CCDC170: miRNA +, 발현 −", 1],
    ["불확실성", `순위의 겹 간 일치로만 본다(상위 50 Jaccard ${rng(jS)}).`, `안정성 선택이 특징마다 선택 확률 π와 부호 일관성을 준다(상위 50 Jaccard ${rng(jG)}).`, `π ≥ 0.6 특징 ${ss.n_features}개, 조절 채널 ${ss.n_miRNA + ss.n_CpG}개`, 1],
    ["무엇을 설명하나", "블랙박스 XGBoost의 사후 설명", "계수가 곧 모형이라 근사가 없다", "", 1],
    ["SHAP이 나은 점", `비선형·상호작용을 반영하고, 예측력이 높은 모형을 설명한다(macro-F1 ${f3(byId.r_XGB_channels.metrics.f1_macro[0])}). 상위 50에 PAM50 유전자가 더 많다(${rngi(pS)}개).`, `선형·가법 가정. 성능이 낮고(${f3(byId.r_SGL_channels.metrics.f1_macro[0])}), 상관된 유전자 중 하나만 남겨 PAM50이 덜 잡힌다(${rngi(pG)}개).`, "두 방법을 함께 쓰는 이유", 0]];
  return `<div class="panel"><h2>Sparse group lasso가 SHAP보다 더 알려 주는 것</h2>
    <p class="small">기존 논문처럼 XGBoost 같은 모형을 SHAP으로 해석하면 "어떤 유전자가 얼마나 중요한가"를 얻는다. Sparse group lasso는 여기에 <b>방향, 해석 가능한 단위의 크기, 작은 선택 목록, 선택의 불확실성</b>을 더한다. 반대로 비선형 효과와 예측력은 XGBoost·SHAP 쪽이 낫다. 그래서 예측과 순위는 XGBoost·SHAP, 방향과 크기는 sparse group lasso로 나눠 읽는다.</p>
    <div class="tbl"><table><thead><tr><th class="l">정보</th><th class="l">XGBoost SHAP (전역 요약: 평균 |SHAP|)</th><th class="l">Sparse group lasso</th><th class="l">이 자료의 근거</th></tr></thead><tbody>
    ${rows.map(r => `<tr style="cursor:default"><td class="l"><b>${r[0]}</b></td><td class="l small" style="white-space:normal;min-width:220px">${esc(r[1])}</td><td class="l small" style="white-space:normal;min-width:220px">${r[4] ? '<span class="chip good">더 줌</span> ' : ""}${esc(r[2])}</td><td class="l small" style="white-space:normal;min-width:180px">${esc(r[3])}</td></tr>`).join("")}
    </tbody></table></div>
    <div class="controls" style="margin-top:14px"><b class="small">같은 유전자, 두 방법이 주는 정보</b><div class="seg" id="vs-ex">${VS_EX.map(([c, g], i) => `<button data-i="${i}" class="${i === 0 ? "on" : ""}">${c} · ${g}</button>`).join("")}</div></div>
    <div class="grid g2" id="vs-card" style="margin-top:10px"></div></div>`;
}
function drawVsCard() {
  const [cls, gname] = VS_EX[VS.ex], g = D.genes.find(x => x.g === gname); if (!g) { $("#vs-card").innerHTML = ""; return; }
  const s = g.c[cls], av = [1, g.nm > 0, g.nc > 0], stb = D.stab_list.filter(r => r.rep === "channels" && r.cls === cls && r.gene === gname);
  const chk = { expression: 0, miRNA: 1, CpG: 2 }, st = [null, null, null]; stb.forEach(r => st[chk[r.ch]] = r);
  const share = s.share || [0, 0, 0];
  const left = `<div><h3>XGBoost SHAP</h3>
    <p class="small">${cls} 예측에서 평균 |SHAP| <b class="mono">${s.shap ? s.shap.toFixed(4) : "–"}</b>, 순위 <b>${s.rank || "–"}</b>위 (5,000개 유전자 중)</p>
    ${CHN.map((n, k) => `<div class="probrow"><span>${n}${av[k] ? "" : ' <span class="muted small">(없음)</span>'}</span><div class="bar"><span style="width:${(share[k] * 100).toFixed(0)}%;background:${CHC[k]}"></span></div><span class="mono small">${(share[k] * 100).toFixed(0)}%</span></div>`).join("")}
    <p class="small muted" style="margin-top:8px">알 수 있는 것: 중요한 정도와 어느 채널에서 왔는지. 높을 때 ${cls} 쪽인지 반대인지는 이 요약에 없다.</p></div>`;
  const right = `<div><h3>Sparse group lasso</h3>
    <div class="tbl"><table><thead><tr><th class="l">채널</th><th>계수 (1 SD)</th><th>odds 비</th><th>15겹 선택</th><th>안정성 π · 부호 일관</th></tr></thead><tbody>
    ${CHN.map((n, k) => { const b = s.b[k]; return `<tr style="cursor:default"><td class="l"><span style="color:${CHC[k]}">■</span> ${n}</td><td>${av[k] ? (b ? `<b style="color:${b > 0 ? "var(--bad)" : "var(--lumA)"}">${sgn(b)}</b>` : "0") : "없음"}</td><td>${av[k] && b ? "×" + Math.exp(b).toFixed(2) : "–"}</td><td>${av[k] ? s.f + "/15" : "–"}</td><td>${st[k] ? `${f2(st[k].pi)} · ${(Math.max(st[k].pos, 1 - st[k].pos) * 100).toFixed(0)}%` : (av[k] ? f2(s.pi[k]) : "–")}</td></tr>`; }).join("")}
    </tbody></table></div>
    <p class="small" style="margin-top:8px">${CHN.map((n, k) => av[k] && s.b[k] ? `${n}이 1 SD 높으면 ‘${cls} 대 나머지’ odds가 ×${Math.exp(s.b[k]).toFixed(2)}` : null).filter(Boolean).join(", ") || "선택된 채널 없음"} (다른 특징 고정, 15겹 평균).</p>
    <p class="small muted">15겹 선택은 유전자 단위(어느 채널이든 0이 아닌 겹 수), π는 전체 자료 부표본 100회에서 그 채널이 선택된 비율.</p></div>`;
  $("#vs-card").innerHTML = left + right;
}
// ---------- 3. 가정 점검
RENDER.assump = () => {
  const a = Object.fromEntries(D.assump.a12.map(r => [r.regulator, r]));
  const verdict = [
    ["A1", "miRNA가 표적 발현을 낮춘다", `보정 ρ 중앙값 ${f3(a.miRNA.adj_median_rho)} [${f3(a.miRNA.boot_lo)}, ${f3(a.miRNA.boot_hi)}] vs 무작위 짝 ${f3(a.miRNA.null_mean)}`, "지지 약함", "warn"],
    ["A2", "CpG 메틸화가 발현을 낮춘다", `보정 ρ 중앙값 ${f3(a.CpG.adj_median_rho)} [${f3(a.CpG.boot_lo)}, ${f3(a.CpG.boot_hi)}] vs 무작위 짝 ${f3(a.CpG.null_mean)}`, "지지 (관측 연관)", "good"],
    ["A3", "억제 크기 f(x) = (1+x)^−2.16", "관측 발현의 회귀 기울기는 변환식 지수의 직접 검정이 아니다", "판정 보류", ""],
    ["A4", "miRNA·CpG 1:1 무게", "무게를 학습한 δ 0.805 vs 1:1 δ 0.810, 고른 무게가 분할마다 0 또는 1로 불안정", "성능 영향 없음", ""],
    ["A5", "δ가 분류를 개선하고 그 이득은 올바른 짝 때문", "δ − mRNA, δ − 섞은 δ 모두 구간이 0을 포함 (아래 H1·H2)", "검출되지 않음", "bad"],
    ["A6", "ADASYN이 소수 아형을 개선", "HER2E F1 클래스 가중 0.757 / ADASYN 0.750 / 없음 0.778", "개선 검출되지 않음", "bad"]];
  $("#t-assump").innerHTML = `
  <div class="panel"><h2>GAIN-BRCA의 가정과 점검 결과</h2><div class="tbl"><table><thead><tr><th class="l">가정</th><th class="l">내용</th><th class="l">핵심 수치</th><th class="l">판정</th></tr></thead><tbody>
    ${verdict.map(v => `<tr style="cursor:default"><td class="l"><b>${v[0]}</b></td><td class="l">${v[1]}</td><td class="l small" style="white-space:normal;min-width:260px">${esc(v[2])}</td><td class="l"><span class="chip ${v[4]}">${v[3]}</span></td></tr>`).join("")}
  </tbody></table></div><p class="small muted" style="margin-top:6px">ρ: 아형과 조직 공급 기관을 보정한 편 Spearman 상관. 무작위 짝은 발현 십분위를 맞춰 200회 뽑았다. 구간은 환자 단위 bootstrap.</p></div>
  <div class="grid g2">${["miRNA", "CpG"].map(r => `<div class="panel"><h3>${r}–표적 유전자 짝의 상관 분포 <span class="small muted">(${D.assump.hist[r].n.toLocaleString()}쌍)</span></h3>${histSvg(D.assump.hist[r])}${legend([["var(--accent)", "주석된 조절 짝"], ["var(--muted)", "무작위 짝"]])}</div>`).join("")}</div>
  <div class="panel"><h3>사전 지정 가설 H1~H4 (Elastic-net 공통, macro-F1 차이, Holm 보정 p)</h3>${forest(D.contrasts_h.map(c => ({ label: c.h + " · " + c.label.replace("delta_shuffled", "섞은 δ").replace("delta", "δ").replace("concat", "연결").replace(/mrna/g, "mRNA"), diff: c.diff, lo: c.lo, hi: c.hi, p: c.p })))}
  <p class="small muted">H1·H2: δ는 mRNA 단독, 섞은 δ와 구분되지 않는다. H3: 단순 연결은 mRNA보다 낫다. H4: δ는 연결보다 나쁘다.</p></div>`;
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

// ---------- 4. 유전자 해석
const GS = { cls: 0, sort: "sgl", q: "", sel: null, mdl: "sgl" };
RENDER.genes = () => {
  const so = D.stab_outer.filter(r => r.rep === "channels"), sv = D.shap_vs, co = D.collin, ss = D.stab_sel.filter(r => r.thr === 0.6);
  $("#t-genes").innerHTML = `
  <div class="panel"><h2>유전자 해석: sparse group lasso와 XGBoost SHAP</h2>
   <p class="small">Sparse group lasso는 아형마다 "이 유전자의 발현·miRNA·CpG 채널이 1 SD 오를 때 그 아형 대 나머지의 log-odds"를 준다(다른 특징을 고정한 one-vs-rest 계수, 외부 15겹 평균, 선택되지 않은 겹은 0). SHAP은 XGBoost 예측에서 그 유전자의 평균 기여 크기다. <b>선택 빈도</b>는 15번의 외부 적합 중 그 유전자가 고른 횟수, <b>안정성 π</b>는 전체 자료 절반 부표본 100회에서 그 채널이 선택된 비율이다.</p>
   <div class="controls"><div class="seg" id="g-cls">${CL.map((c, i) => `<button data-i="${i}" class="${i === 0 ? "on" : ""}">${c}</button>`).join("")}</div>
   <div class="seg" id="g-sort"><button data-s="sgl" class="on">선택 빈도순</button><button data-s="pi">안정성 π순</button><button data-s="shap">SHAP 순위순</button></div>
   <div class="seg" id="g-mdl"><button data-m="sgl" class="on">계수: Sparse group lasso</button><button data-m="gl">계수: Group lasso</button></div>
   <input type="search" id="g-q" placeholder="유전자 찾기 (예: GRB7, TFF1, ESR1)" aria-label="유전자 찾기"></div></div>
  <div class="grid g2"><div class="panel"><h3 id="g-list-title"></h3><div class="tbl" id="g-list" style="max-height:520px;overflow:auto"></div></div>
   <div class="panel genecard" id="g-card"></div></div>
  <div class="grid g2"><div class="panel"><h3 id="g-scatter-title"></h3><div id="g-scatter"></div>${legend([["var(--accent)", "PAM50 유전자"], ["var(--muted)", "그 밖의 유전자"]])}</div>
   <div class="panel"><h3>두 해석 방법의 안정성</h3><div class="tbl"><table><thead><tr><th class="l">아형</th><th>상위 50 Jaccard SHAP</th><th>상위 50 Jaccard SGL</th><th>상위 50 겹침</th><th>PAM50 (SHAP / SGL)</th></tr></thead><tbody>
     ${sv.map(r => `<tr style="cursor:default"><td class="l">${r.cls}</td><td>${f3(r.jacc_top50_SHAP)}</td><td>${f3(r.jacc_top50_SGL)}</td><td>${r.overlap_top50}</td><td>${r.pam50_top50_SHAP} / ${r.pam50_top50_SGL}</td></tr>`).join("")}</tbody></table></div>
     <ul class="find small" style="margin-top:10px">
      <li>외부 15겹 사이 선택 유전자 Jaccard: SGL ${f3(so.find(r => r.model === "SGL").jaccard)}, group lasso ${f3(so.find(r => r.model === "GL").jaccard)}.</li>
      <li>안정성 선택 π ≥ 0.6: 실제 연결 ${ss.find(r => r.rep === "channels").n_features}개 특징(조절 채널 ${ss.find(r => r.rep === "channels").n_miRNA + ss.find(r => r.rep === "channels").n_CpG}개) vs 섞은 연결 ${ss.find(r => r.rep === "channels_shuffled").n_features}개(조절 채널 ${ss.find(r => r.rep === "channels_shuffled").n_miRNA + ss.find(r => r.rep === "channels_shuffled").n_CpG}개).</li>
      <li>miRNA 채널 열의 ${(co.find(r => r.channel === "miRNA").frac_r99 * 100).toFixed(0)}%가 다른 유전자의 miRNA 채널과 상관 0.99를 넘는다. 연결 miRNA 목록이 비슷한 유전자끼리 같은 신호를 나눠 가지므로, miRNA 계수를 특정 유전자의 조절 효과로 읽으면 안 된다.</li></ul></div></div>`;
  document.querySelectorAll("#g-cls button").forEach(b => b.onclick = () => { GS.cls = +b.dataset.i; document.querySelectorAll("#g-cls button").forEach(x => x.classList.toggle("on", x === b)); drawGenes(); });
  document.querySelectorAll("#g-sort button").forEach(b => b.onclick = () => { GS.sort = b.dataset.s; document.querySelectorAll("#g-sort button").forEach(x => x.classList.toggle("on", x === b)); drawGenes(); });
  $("#g-q").oninput = e => { GS.q = e.target.value.trim().toUpperCase(); drawGenes(); };
  document.querySelectorAll("#g-mdl button").forEach(b => b.onclick = () => { GS.mdl = b.dataset.m; document.querySelectorAll("#g-mdl button").forEach(x => x.classList.toggle("on", x === b)); drawGenes(); });
  drawGenes();
};
function gstat(g, c) { const s = g.c[CL[c]]; return GS.mdl === "gl" ? Object.assign({}, s, { f: s.gl.f, b: s.gl.b }) : s; }
const MDLN = () => GS.mdl === "gl" ? "Group lasso" : "Sparse group lasso";
function drawGenes() {
  const c = GS.cls, cls = CL[c];
  let list = D.genes.filter(g => !GS.q || g.g.toUpperCase().includes(GS.q));
  const key = { sgl: g => -(gstat(g, c).f * 10 + Math.max(...gstat(g, c).b.map(Math.abs))), pi: g => -Math.max(...gstat(g, c).pi), shap: g => gstat(g, c).rank || 1e9 }[GS.sort];
  if (!GS.q) list = list.filter(g => GS.sort === "shap" ? gstat(g, c).rank : GS.sort === "pi" ? Math.max(...gstat(g, c).pi) > 0 : gstat(g, c).f > 0);
  list.sort((a, b) => key(a) - key(b)); list = list.slice(0, 60);
  if (!GS.sel || !D.genes.find(g => g.g === GS.sel)) GS.sel = list.length ? list[0].g : null;
  $("#g-list-title").textContent = `${cls} · ${MDLN()} 계수 · 상위 ${list.length}개` + (GS.q ? ` ('${GS.q}' 검색)` : "");
  const bcell = v => v ? `<span style="color:${v > 0 ? "var(--bad)" : "var(--lumA)"}">${sgn(v).replace(/0(?=\.)/, "")}</span>` : `<span class="muted">·</span>`;
  $("#g-list").innerHTML = `<table><thead><tr><th class="l">유전자</th><th>선택</th><th>발현 b</th><th>miRNA b</th><th>CpG b</th><th>π 최대</th><th>SHAP 순위</th></tr></thead><tbody>${list.map(g => { const s = gstat(g, c);
    return `<tr data-g="${esc(g.g)}" class="${g.g === GS.sel ? "sel" : ""}"><td class="l">${esc(g.g)} ${g.pam ? '<span class="chip">PAM50</span>' : ""}</td><td>${s.f}/15</td><td>${bcell(s.b[0])}</td><td>${bcell(s.b[1])}</td><td>${bcell(s.b[2])}</td><td>${f2(Math.max(...s.pi))}</td><td>${s.rank || "–"}</td></tr>`; }).join("")}</tbody></table>`;
  $("#g-list").querySelectorAll("tbody tr").forEach(tr => tr.onclick = () => { GS.sel = tr.dataset.g; drawGenes(); });
  drawCard(); drawScatter();
}
function drawCard() {
  const g = D.genes.find(x => x.g === GS.sel); if (!g) { $("#g-card").innerHTML = "<p class='muted'>유전자를 고르세요.</p>"; return; }
  const W = 460, H = 214, L = 70, R = 10, T = 18, B = 40;
  const BB = c => GS.mdl === "gl" ? g.c[c].gl.b : g.c[c].b;
  const all = CL.flatMap(c => BB(c)), m = Math.max(0.2, ...all.map(Math.abs)), x = lin(-m, m, L, W - R), rh = (H - T - B) / 4;
  let s = `<g class="grid">${ticks(-m, m, 4).map(t => `<line x1="${x(t)}" x2="${x(t)}" y1="${T}" y2="${H - B}"/>`).join("")}</g>` + ticks(-m, m, 4).map(t => `<text x="${x(t)}" y="${H - B + 14}" text-anchor="middle">${+t.toFixed(2)}</text>`).join("");
  s += `<line x1="${x(0)}" x2="${x(0)}" y1="${T}" y2="${H - B}" stroke="var(--ink)"/>`;
  CL.forEach((c, i) => { const y0 = T + i * rh; s += `<text x="${L - 8}" y="${y0 + rh / 2 + 4}" text-anchor="end" style="fill:${CLC[i]};font-weight:600">${c}</text>`;
    BB(c).forEach((v, k) => { const y = y0 + 4 + k * (rh - 8) / 3, hgt = (rh - 8) / 3 - 1; s += `<rect x="${Math.min(x(0), x(v))}" y="${y}" width="${Math.abs(x(v) - x(0))}" height="${hgt}" fill="${CHC[k]}"><title>${c} ${CHN[k]} ${f3(v)}</title></rect>`; }); });
  s += `<text x="${(L + W) / 2}" y="${H - 2}" text-anchor="middle">${MDLN()} · log-odds / 1 SD (15겹 평균)</text>`;
  $("#g-card").innerHTML = `<h3>${esc(g.g)} ${g.pam ? '<span class="chip">PAM50</span>' : ""} ${g.top ? "" : '<span class="chip warn">최종 모형 후보 5,000 밖</span>'}</h3>
   <p class="small muted">연결된 miRNA ${g.nm}개 · 연결된 CpG ${g.nc}개</p>
   ${svgWrap(W, H, s, g.g + " 채널별 효과")}${legend(CHN.map((n, k) => [CHC[k], n + " 채널"]))}
   <div class="tbl" style="margin-top:10px"><table><thead><tr><th class="l">아형</th><th>SGL 선택</th><th>GL 선택</th><th>π 발현 / miRNA / CpG</th><th>SHAP 중요도</th><th>SHAP 순위</th><th>SHAP 몫 발현 / miRNA / CpG</th></tr></thead><tbody>
   ${CL.map(c => { const s2 = g.c[c]; return `<tr style="cursor:default"><td class="l">${c}</td><td>${s2.f}/15</td><td>${s2.gl.f}/15</td><td>${s2.pi.map(f2).join(" / ")}</td><td>${s2.shap ? s2.shap.toFixed(4) : "–"}</td><td>${s2.rank || "–"}</td><td>${s2.share ? s2.share.map(f2).join(" / ") : "–"}</td></tr>`; }).join("")}
   </tbody></table></div>
   <p class="note" style="margin-top:10px">계수는 관측 자료의 조건부 연관이며 인과 효과가 아니다. 상관이 높은 유전자가 많으면 그중 하나에 계수가 몰리고 나머지는 0이 될 수 있다.</p>`;
}
function drawScatter() {
  const c = GS.cls, pts = D.genes.map(g => ({ g: g.g, pam: g.pam, x: gstat(g, c).shap, y: gstat(g, c).f })).filter(p => p.x > 0 || p.y > 0);
  const W = 480, H = 290, L = 40, B = 40, T = 10, R = 24, mx = Math.max(...pts.map(p => p.x)), x = lin(0, Math.sqrt(mx), L, W - R), y = lin(0, 15, H - B, T);
  let s = `<g class="grid">${[0, 5, 10, 15].map(t => `<line x1="${L}" x2="${W - R}" y1="${y(t)}" y2="${y(t)}"/>`).join("")}</g>` + [0, 5, 10, 15].map(t => `<text x="${L - 6}" y="${y(t) + 4}" text-anchor="end">${t}</text>`).join("");
  s += [0.25, 0.5, 1].map(f => f * mx).map(v => `<text x="${x(Math.sqrt(v))}" y="${H - B + 14}" text-anchor="middle">${v.toFixed(3)}</text>`).join("");
  s += `<text x="${(L + W) / 2}" y="${H - 2}" text-anchor="middle">SHAP 중요도 (제곱근 척도)</text><text transform="translate(11 ${(H - B) / 2}) rotate(-90)" text-anchor="middle">선택 빈도 (/15)</text>`;
  let hash = 0; const jit = n => { hash = (hash * 9301 + 49297) % 233280; return (hash / 233280 - 0.5) * n; };
  for (const p of pts.sort((a, b) => a.pam - b.pam)) {
    const on = p.g === GS.sel;
    s += `<circle data-g="${esc(p.g)}" cx="${x(Math.sqrt(p.x)).toFixed(1)}" cy="${(y(p.y) + jit(8)).toFixed(1)}" r="${on ? 6 : p.pam ? 4 : 3}" fill="${p.pam ? "var(--accent)" : "var(--muted)"}" fill-opacity="${on ? 1 : p.pam ? .85 : .35}" stroke="${on ? "var(--ink)" : "none"}" style="cursor:pointer"><title>${esc(p.g)}: SGL ${p.y}/15, SHAP ${p.x.toFixed(4)}</title></circle>`;
  }
  $("#g-scatter-title").textContent = `${CL[c]} · SHAP과 ${MDLN()}이 같은 유전자를 고르는가`;
  $("#g-scatter").innerHTML = svgWrap(W, H, s, "SHAP 대 SGL");
  $("#g-scatter").querySelectorAll("circle").forEach(cn => cn.onclick = () => { GS.sel = cn.dataset.g; drawGenes(); });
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
    `<p style="margin-top:12px">${agree ? `<span class="chip good">세 모형 일치: ${CL[kx]}</span>` : `<span class="chip warn">모형 불일치: XGBoost ${CL[kx]} · SGL ${CL[kss]} · GL ${CL[kg]}</span>`} ${Math.max(...px) < 0.6 ? '<span class="chip warn">XGBoost 확신도 60% 미만</span>' : ""}</p>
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

// ---------- 6. 모형 정보·한계
RENDER.about = () => {
  $("#t-about").innerHTML = `<div class="grid g2">
  <div class="panel"><h2>모형 정보</h2><div class="tbl"><table><tbody>
   ${[["자료", `TCGA-BRCA ${D.meta.n}명 (Zenodo 15175435), 라벨 PAM50 아형 4개`],
      ["표현", "R7 채널 분리: 유전자마다 [log(1 + 발현), 연결 miRNA log(1 + count) 평균, 연결 CpG β 중앙값]. 연결이 없으면 그 채널 없음"],
      ["유전자 후보", "학습 자료 분산 상위 5,000개 (교차검증에서는 훈련 겹마다 다시 선택)"],
      ["XGBoost", D.meta.xgb_params], ["Sparse group lasso", D.meta.sgl_params], ["Group lasso", D.meta.gl_params],
      ["학습", "대시보드의 세 모형은 669명 전체로 다시 적합한 최종 모형. 성능 수치는 교차검증(5겹 × 3반복) 값"],
      ["점검", "빌드할 때 node 로 가상 환자 6명의 JS 계산을 파이썬과 비교, 열 때 같은 비교를 다시 한다"],
      ["작성", D.meta.built]].map(r => `<tr style="cursor:default"><td class="l muted" style="white-space:nowrap">${r[0]}</td><td class="l" style="white-space:normal">${esc(r[1])}</td></tr>`).join("")}
  </tbody></table></div></div>
  <div class="panel"><h2>한계</h2><ul class="find">
   <li>First, TCGA-BRCA 한 자료 안의 교차검증이다. 다른 기관·측정 플랫폼 자료로 외부 검증하지 않았다.</li>
   <li>Second, 입력 단위가 학습 자료와 같아야 한다(DESeq2 정규화 count, β). 다른 정규화 자료는 값이 어긋나 결과가 틀릴 수 있다.</li>
   <li>Third, 라벨인 PAM50 아형 자체가 유전자 발현으로 정해졌다. 특히 Luminal A/B 경계는 라벨 불확실성이 크다(PAM50 유전자만 쓴 모형도 macro-F1 0.813).</li>
   <li>Fourth, group lasso·sparse group lasso 계수는 상관이 높은 특징 사이에서 불안정하다. 해석은 안정성 선택을 통과한 특징으로 한정한다.</li>
   <li>Fifth, 조절 관계를 섞은 대조와 성능이 같아, 채널 계수를 조절 효과로 읽을 근거는 약하다.</li>
   <li>Finally, 가상 환자는 실제 환자의 평균 프로필이라 실제 환자보다 분류가 쉽다. 진단·치료 결정에 쓰지 않는다.</li></ul></div></div>`;
};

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
show(["overview", "models", "glasso", "assump", "genes", "tool", "about"].includes(start) ? start : "overview");
