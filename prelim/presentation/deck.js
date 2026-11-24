// deck.js — 슬라이드 넘기기(→/←/Space, #번호), 단계 표시(.fr data-step), 발표자 노트(N), 슬라이드별 인터랙티브 그림
const D = JSON.parse(document.getElementById("data").textContent), M = D.model, CL = D.meta.classes;
const $ = s => document.querySelector(s), $$ = s => [...document.querySelectorAll(s)];
const f3 = v => (+v).toFixed(3), sgn = v => (v > 0 ? "+" : v < 0 ? "−" : "") + Math.abs(v).toFixed(3);
const CLC = ["var(--lumA)", "var(--lumB)", "var(--her2)", "var(--basal)"], CHN = ["발현", "miRNA", "CpG"], CHC = ["var(--chan-e)", "var(--chan-m)", "var(--chan-c)"];
const byId = Object.fromEntries(D.models.map(m => [m.id, m])), GAIN = byId.n_GAIN;
const esc = s => String(s).replace(/[&<>"]/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));

// ---------- 무대 크기
function fit() { const s = Math.min(innerWidth / 1280, innerHeight / 720) * 0.96; $("#stage").style.transform = `scale(${s})`; }
addEventListener("resize", fit); fit();

// ---------- 넘기기
const slides = $$(".slide"); let cur = 0, step = 0;
const maxStep = i => Math.max(0, ...[...slides[i].querySelectorAll(".fr")].map(e => +e.dataset.step));
const INIT = {}; const inited = {};
function render() {
  slides.forEach((s, i) => s.classList.toggle("on", i === cur));
  slides[cur].querySelectorAll(".fr").forEach(e => e.classList.toggle("show", +e.dataset.step <= step));
  $("#pnum").textContent = `${cur + 1} / ${slides.length}`;
  $("#prog").style.width = `${(cur + 1) / slides.length * 100}%`;
  $("#notes").textContent = slides[cur].dataset.notes || "";
  if (INIT[cur] && !inited[cur]) { INIT[cur](); inited[cur] = true; }
  if (STEPHOOK[cur]) STEPHOOK[cur](step);
  try { history.replaceState(null, "", "#" + (cur + 1)); } catch (e) { }
}
function go(d) {
  if (d > 0 && step < maxStep(cur)) step++;
  else if (d < 0 && step > 0) step--;
  else { const n = Math.min(slides.length - 1, Math.max(0, cur + d)); if (n !== cur) { cur = n; step = d > 0 ? 0 : maxStep(cur); } }
  render();
}
addEventListener("keydown", e => {
  if (["ArrowRight", "PageDown", " "].includes(e.key)) { e.preventDefault(); go(1); }
  else if (["ArrowLeft", "PageUp"].includes(e.key)) { e.preventDefault(); go(-1); }
  else if (e.key === "Home") { cur = 0; step = 0; render(); } else if (e.key === "End") { cur = slides.length - 1; step = maxStep(cur); render(); }
  else if (e.key.toLowerCase() === "n") $("#notes").classList.toggle("on");
});
$("#next").onclick = () => go(1); $("#prev").onclick = () => go(-1); $("#nbtn").onclick = () => $("#notes").classList.toggle("on");
let tx = null; addEventListener("touchstart", e => tx = e.touches[0].clientX, { passive: true });
addEventListener("touchend", e => { if (tx == null) return; const dx = e.changedTouches[0].clientX - tx; if (Math.abs(dx) > 50) go(dx < 0 ? 1 : -1); tx = null; });

// ---------- 그림 도우미: 가로 막대 (값이 바뀌면 폭이 움직인다)
function bars(el, rows, lo, hi, ref, fmt) {
  fmt = fmt || f3;
  if (el.children.length !== rows.length) el.innerHTML = rows.map(() => `<div class="brow"><span></span><div class="btrack"><span></span></div><span class="mono"></span></div>`).join("");
  rows.forEach((r, i) => {
    const row = el.children[i]; row.children[0].innerHTML = r.label; row.children[2].textContent = fmt(r.value);
    const sp = row.children[1].firstElementChild; sp.style.background = r.color || "var(--accent)";
    requestAnimationFrame(() => sp.style.width = `${Math.max(0, Math.min(1, (r.value - lo) / (hi - lo))) * 100}%`);
    row.children[1].querySelectorAll(".ref").forEach(x => x.remove());
    if (ref != null) { const d = document.createElement("i"); d.className = "ref"; d.style.left = `${(ref - lo) / (hi - lo) * 100}%`; row.children[1].appendChild(d); }
  });
}
function seg(el, items, onPick, init) {
  el.innerHTML = items.map(([k, t]) => `<button data-k="${k}" class="${k === init ? "on" : ""}">${t}</button>`).join("");
  el.querySelectorAll("button").forEach(b => b.onclick = e => { e.stopPropagation(); el.querySelectorAll("button").forEach(x => x.classList.toggle("on", x === b)); onPick(b.dataset.k); });
}
const STEPHOOK = {};

// ---------- 슬라이드 4: 재현
INIT[3] = () => { $("#r1-acc").textContent = f3(GAIN.metrics.accuracy[0]); $("#r1-f1").textContent = f3(GAIN.metrics.f1_macro[0]); };
const R1 = () => [{ label: "논문 보고 (시험 67명 1회)", value: 0.92, color: "var(--muted)" }, { label: "공개 코드 · 50겹 최고", value: 0.910, color: "var(--warn)" },
  { label: "공개 코드 · 50겹 평균", value: 0.805, color: "var(--warn)" }, { label: "같은 조건 재평가", value: GAIN.metrics.accuracy[0], color: "var(--accent)" }];
[1, 2, 3].forEach(i => { const e = document.createElement("i"); e.className = "fr"; e.dataset.step = i; e.hidden = true; slides[3].appendChild(e); });
STEPHOOK[3] = st => bars($("#r1-bars"), R1().map((r, i) => i <= st ? r : Object.assign({}, r, { value: 0.5 })), 0.5, 1, null, v => v <= 0.5 ? "" : f3(v));

// ---------- 슬라이드 5: H1~H4
INIT[4] = () => {
  const H = D.contrasts_h, lab = { H1: "δ − mRNA", H2: "δ − 섞은 δ", H3: "연결 − mRNA", H4: "δ − 연결" };
  $("#h1").textContent = sgn(H[0].diff); $("#h2").textContent = sgn(H[1].diff); $("#h3").textContent = sgn(H[2].diff);
  const W = 560, rowH = 58, L = 150, R = 20, x = v => L + (v + 0.08) / 0.16 * (W - L - R);
  let s = `<line x1="${x(0)}" x2="${x(0)}" y1="0" y2="${H.length * rowH}" stroke="#14202c" stroke-dasharray="4 3"/>`;
  [-0.05, 0, 0.05].forEach(t => s += `<text x="${x(t)}" y="${H.length * rowH + 22}" text-anchor="middle" font-size="15" fill="#5b6876">${t}</text>`);
  H.forEach((h, i) => { const y = i * rowH + rowH / 2, sig = h.lo > 0 || h.hi < 0, c = sig ? "#0e6b70" : "#8a96a3";
    s += `<text x="${L - 12}" y="${y + 6}" text-anchor="end" font-size="18" fill="#14202c">${h.h} ${lab[h.h]}</text><line x1="${x(h.lo)}" x2="${x(h.hi)}" y1="${y}" y2="${y}" stroke="${c}" stroke-width="4"/><circle cx="${x(h.diff)}" cy="${y}" r="8" fill="${c}"/>`; });
  $("#forest").innerHTML = `<svg viewBox="0 0 ${W} ${H.length * rowH + 30}" width="100%">${s}</svg>`;
};

// ---------- 슬라이드 6: 분류기 15종, 지표 전환
const MET = [["f1_macro", "macro-F1", 1, 0.65, 0.9], ["mcc", "MCC", 1, 0.6, 0.85], ["auroc_macro", "AUROC", 1, 0.88, 0.99], ["auprc_macro", "AUPRC", 1, 0.75, 0.95], ["brier", "Brier ↓", -1, 0.1, 0.35], ["ece", "ECE ↓", -1, 0, 0.2]];
INIT[5] = () => {
  const ms = D.models.filter(m => m.group === "nested");
  const best = ms.filter(m => m.id !== "n_GAIN").sort((a, b) => b.metrics.f1_macro[0] - a.metrics.f1_macro[0])[0];
  $("#r3-best").textContent = `${best.label} ${f3(best.metrics.f1_macro[0])} vs GAIN-BRCA ${f3(GAIN.metrics.f1_macro[0])}`;
  $("#r3-r7").textContent = ms.filter(m => (m.selection.channels || 0) >= 8).length;
  const draw = k => { const [key, , dir, lo, hi] = MET.find(m => m[0] === k);
    const rows = ms.slice().sort((a, b) => dir * (b.metrics[key][0] - a.metrics[key][0])).map(m => ({ label: m.id === "n_GAIN" ? "<b>GAIN-BRCA (δ + DNN)</b>" : esc(m.label), value: m.metrics[key][0], color: m.id === "n_GAIN" ? "var(--bad)" : m.family === "논문 기준" ? "#8a96a3" : "var(--accent)" }));
    $("#r3-bars").innerHTML = ""; bars($("#r3-bars"), rows, lo, hi, GAIN.metrics[key][0]); };
  seg($("#r3-met"), MET.map(m => [m[0], m[1]]), draw, "f1_macro"); draw("f1_macro");
  $("#r3-bars").style.gap = "4px"; $("#r3-bars").classList.add("dense");
};

// ---------- 슬라이드 7: 그룹 라쏘
INIT[6] = () => {
  const g = (m, r) => D.gcmp.find(x => x.model === m && x.rep === r), gl = g("GL", "channels"), sg = g("SGL", "channels");
  $("#g-gl").textContent = f3(byId.r_GL_channels.metrics.f1_macro[0]); $("#g-sgl").textContent = f3(byId.r_SGL_channels.metrics.f1_macro[0]);
  $("#g-all").textContent = `${(gl.all_ch * 100).toFixed(0)}% vs ${(sg.all_ch * 100).toFixed(0)}%`;
  const ids = [["r_XGB_channels", "XGBoost", "var(--accent)"], ["r_EN_channels", "Elastic-net", "#8a96a3"], ["r_GL_channels", "Group lasso", "var(--chan-m)"], ["r_SGL_channels", "Sparse group lasso", "var(--chan-c)"], ["r_GL_channels_shuffled", "Group lasso · 섞은 연결", "#c9b08a"], ["r_SGL_channels_shuffled", "Sparse GL · 섞은 연결", "#b9a8d6"]];
  const draw = k => { const [key, , , lo, hi] = MET.find(m => m[0] === k); bars($("#g-bars"), ids.map(([i, l, c]) => ({ label: l, value: byId[i].metrics[key][0], color: c })), lo, hi, null); };
  seg($("#g-met"), MET.slice(0, 4).map(m => [m[0], m[1]]), draw, "f1_macro"); draw("f1_macro");
  const k = (lab, d, c) => `<div class="brow" style="grid-template-columns:170px 1fr"><span>${lab}</span><div style="display:flex;height:26px;border-radius:3px;overflow:hidden">${d.map((p, j) => `<div title="채널 ${j + 1}개 ${(p * 100).toFixed(0)}%" style="width:${p * 100}%;background:${c};opacity:${[0.3, 0.6, 0.95][j]};color:#fff;font-size:13px;display:grid;place-items:center">${p > 0.08 ? j + 1 + "개 " + (p * 100).toFixed(0) + "%" : ""}</div>`).join("")}</div></div>`;
  $("#g-k").innerHTML = `<div class="bars">${k("Group lasso", gl.k_dist, "var(--chan-m)")}${k("Sparse group lasso", sg.k_dist, "var(--chan-c)")}</div>`;
};

// ---------- 슬라이드 8: SGL vs SHAP
const EX = [["Basal", "TFF1"], ["HER2E", "GRB7"], ["Basal", "CCDC170"], ["HER2E", "BNIPL"]];
INIT[7] = () => {
  const draw = i => { const [cls, gn] = EX[+i], g = D.genes.find(x => x.g === gn), s = g.c[cls], av = [1, g.nm > 0, g.nc > 0], sh = s.share || [0, 0, 0];
    const st = D.stab_list.filter(r => r.rep === "channels" && r.cls === cls && r.gene === gn);
    const parts = CHN.map((n, k) => av[k] && s.b[k] ? `${n} 1 SD ↑ → ‘${cls} 대 나머지’ odds ×${Math.exp(s.b[k]).toFixed(2)}` : null).filter(Boolean);
    $("#v-lead").innerHTML = `${cls}의 <b>${gn}</b>: SHAP 순위 <b>${s.rank}위</b>(중요도의 ${(Math.max(...sh) * 100).toFixed(0)}%가 ${CHN[sh.indexOf(Math.max(...sh))]}). Sparse group lasso는 <b>${parts.join(", ")}</b>.`;
    $("#v-body").innerHTML = `<div class="card"><h3>XGBoost SHAP</h3><p class="small">평균 |SHAP| ${s.shap.toFixed(4)} · 5,000개 중 ${s.rank}위</p><div class="bars">${CHN.map((n, k) => `<div class="brow" style="grid-template-columns:110px 1fr 60px"><span>${n}${av[k] ? "" : " (없음)"}</span><div class="btrack"><span style="width:${sh[k] * 100}%;background:${CHC[k]}"></span></div><span class="mono">${(sh[k] * 100).toFixed(0)}%</span></div>`).join("")}</div><p class="small" style="margin-top:12px">중요한 정도와 채널은 보이지만, 높을 때 ${cls} 쪽인지 반대인지는 이 요약에 없다.</p></div>
      <div class="card"><h3>Sparse group lasso</h3><div class="bars">${CHN.map((n, k) => { const b = s.b[k]; return `<div class="brow" style="grid-template-columns:110px 1fr 90px"><span>${n}</span><div class="btrack" style="background:linear-gradient(90deg,#e6ebf0 50%,#dde3ea 50%)">${av[k] && b ? `<span style="position:absolute;height:100%;left:${b > 0 ? 50 : 50 + b / 0.7 * 50}%;width:${Math.abs(b) / 0.7 * 50}%;background:${b > 0 ? "var(--bad)" : "var(--lumA)"}"></span>` : ""}</div><span class="mono">${av[k] ? (b ? sgn(b) : "0") : "없음"}</span></div>`; }).join("")}</div>
      <p class="small" style="margin-top:12px">1 SD 당 log-odds(15겹 평균) · 15겹 중 ${s.f}회 선택 · 안정성 π ${st.map(r => CHN[{ expression: 0, miRNA: 1, CpG: 2 }[r.ch]] + " " + r.pi.toFixed(2)).join(", ") || "0.6 미만"}</p></div>`; };
  seg($("#v-ex"), EX.map(([c, g], i) => [String(i), `${c} · ${g}`]), draw, "0"); draw(0);
};

// ---------- 슬라이드 9: 가상 환자 분류
INIT[8] = () => {
  const draw = i => { const v = D.virtual[+i], z = columnsFromRaw(M, v.e, v.m, v.c);
    const P = [["XGBoost", xgbProb(M, z)], ["Sparse group lasso", sglPredict(M, z).prob], ["Group lasso", glPredict(M, z).prob]];
    $("#d-prob").innerHTML = `<h3>${esc(v.name)}</h3>` + P.map(([n, p]) => `<p class="small" style="margin:8px 0 4px"><b style="color:var(--ink)">${n}</b> → ${CL[p.indexOf(Math.max(...p))]}</p><div class="bars">${CL.map((c, k) => `<div class="brow" style="grid-template-columns:80px 1fr 64px;font-size:14px"><span>${c}</span><div class="btrack" style="height:14px"><span style="background:${CLC[k]}"></span></div><span class="mono">${(p[k] * 100).toFixed(1)}%</span></div>`).join("")}</div>`).join("");
    $("#d-prob").querySelectorAll(".bars").forEach((b, j) => b.querySelectorAll(".btrack span").forEach((s, k) => requestAnimationFrame(() => s.style.width = (P[j][1][k] * 100) + "%")));
    const sg = sglPredict(M, z), ks = sg.prob.indexOf(Math.max(...sg.prob));
    const top = sg.contrib[ks].sort((a, b) => Math.abs(b[1]) - Math.abs(a[1])).slice(0, 8), mx = Math.max(...top.map(t => Math.abs(t[1])));
    $("#d-why").innerHTML = `<h3>왜 ${CL[ks]}인가 · sparse group lasso 기여 상위 8</h3><div class="bars">${top.map(([j, v]) => `<div class="brow" style="grid-template-columns:170px 1fr 64px;font-size:15px"><span>${esc(M.genes[M.col_gene[j]])} · ${CHN[M.col_ch[j]]}</span><div class="btrack" style="background:linear-gradient(90deg,#e6ebf0 50%,#dde3ea 50%)"><span style="position:absolute;height:100%;left:${v > 0 ? 50 : 50 - Math.abs(v) / mx * 50}%;width:${Math.abs(v) / mx * 50}%;background:${CHC[M.col_ch[j]]}"></span></div><span class="mono">${sgn(v)}</span></div>`).join("")}</div><p class="small" style="margin-top:10px">오른쪽(+) = ${CL[ks]} 쪽. 계수 × 표준화 값.</p>`; };
  seg($("#d-pat"), D.virtual.map((v, i) => [String(i), v.name.replace("가상 ", "")]), draw, "0"); draw(0);
};

// ---------- 슬라이드 12: 결론 수치
INIT[11] = () => { $("#c1").textContent = f3(GAIN.metrics.f1_macro[0]); $("#c2").textContent = f3(byId.r_XGB_channels.metrics.f1_macro[0]);
  $("#c3").textContent = (100 - D.gcmp.find(g => g.model === "SGL" && g.rep === "channels").all_ch * 100).toFixed(0) + "%"; };

// ---------- 시작
const h = parseInt((location.hash || "").slice(1)); if (h >= 1 && h <= slides.length) cur = h - 1;
render();
