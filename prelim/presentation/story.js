// story.js — 스크롤 단계마다 오른쪽 그림을 바꾼다 (IntersectionObserver). 막대 행 수를 고정해 폭·색만 움직인다
const D = JSON.parse(document.getElementById("data").textContent), E1 = JSON.parse(document.getElementById("e1").textContent);
const byId = Object.fromEntries(D.models.map(m => [m.id, m])), GAIN = byId.n_GAIN;
const f3 = v => (+v).toFixed(3), N = 8;
document.getElementById("s1").textContent = "정확도 " + f3(GAIN.metrics.accuracy[0]);
document.getElementById("s4").textContent = f3(byId.r_XGB_channels.metrics.f1_macro[0]);
const vr = document.getElementById("vr");
vr.innerHTML = Array.from({ length: N }, () => `<div class="r"><span class="lab"></span><div class="bt"><span></span><i class="mk" hidden></i></div><span class="v"></span></div>`).join("");
const tff = D.genes.find(g => g.g === "TFF1").c.Basal;
const nested = D.models.filter(m => m.group === "nested" && m.id !== "n_GAIN").sort((a, b) => (b.selection.channels || 0) - (a.selection.channels || 0)).slice(0, 8);
const C = { a: "var(--accent)", g: "var(--gray)", b: "var(--bad)", w: "var(--warn)" };
const STATES = [
  { t: "정확도", s: "논문 보고값", lo: 0.5, hi: 1, rows: [["논문 보고", 0.92, C.g]] },
  { t: "정확도", s: "논문 보고 vs 다시 잰 값", lo: 0.5, hi: 1, rows: [["논문 보고", 0.92, C.g], ["공개 코드 · 50겹 최고", 0.910, C.w], ["공개 코드 · 50겹 평균", 0.805, C.w], ["같은 조건 재평가", GAIN.metrics.accuracy[0], C.b]] },
  { t: "macro-F1 (Elastic-net 공통)", s: "표현만 바꿨을 때", lo: 0.7, hi: 0.9, rows: [["R1 mRNA", E1.mrna, C.g], ["R6 섞은 δ", E1.delta_shuffled, C.g], ["R5 δ (GAIN-BRCA)", E1.delta, C.b], ["R4 연결", E1.concat, C.a], ["R7 채널 분리", E1.channels, C.a]] },
  { t: "R7을 고른 겹 수 (15겹 중)", s: "중첩 교차검증, 표현을 안쪽에서 선택", lo: 0, hi: 15, fmt: v => v.toFixed(0), rows: nested.map(m => [m.label, m.selection.channels || 0, C.a]) },
  { t: "macro-F1 (R7, 유전자 5,000)", s: "예측 모형 비교 · 회색 = 조절 짝을 섞은 대조", lo: 0.7, hi: 0.9, rows: [["XGBoost", byId.r_XGB_channels.metrics.f1_macro[0], C.a], ["Elastic-net", byId.r_EN_channels.metrics.f1_macro[0], C.a], ["Group lasso", byId.r_GL_channels.metrics.f1_macro[0], C.a], ["Group lasso · 섞은", byId.r_GL_channels_shuffled.metrics.f1_macro[0], C.g], ["Sparse group lasso", byId.r_SGL_channels.metrics.f1_macro[0], C.a], ["Sparse GL · 섞은", byId.r_SGL_channels_shuffled.metrics.f1_macro[0], C.g], ["GAIN-BRCA (참고)", GAIN.metrics.f1_macro[0], C.b]] },
  { t: "Basal · TFF1", s: "위: SHAP 채널 몫(%) · 아래: sparse group lasso odds 비(1 SD 당)", lo: 0, hi: 2, fmt: (v, r) => r[3] || v.toFixed(2),
    rows: [["SHAP · 발현 몫", tff.share[0] * 2, "var(--chan-e)", (tff.share[0] * 100).toFixed(0) + "%"], ["SHAP · CpG 몫", tff.share[2] * 2, "var(--chan-c)", (tff.share[2] * 100).toFixed(0) + "%"],
           ["SGL · 발현 odds 비", Math.exp(tff.b[0]), "var(--lumA)", "×" + Math.exp(tff.b[0]).toFixed(2), 1], ["SGL · CpG odds 비", Math.exp(tff.b[2]), "var(--bad)", "×" + Math.exp(tff.b[2]).toFixed(2), 1]],
    n: "SHAP은 중요도와 채널까지, sparse group lasso는 방향과 크기를 준다. 세로선 = odds 비 ×1(효과 없음), 왼쪽이면 Basal에서 멀어지는 쪽. 몫 막대는 0~100%." },
  { t: "정리", s: "예측은 XGBoost, 해석은 sparse group lasso", lo: 0.7, hi: 0.9, rows: [["GAIN-BRCA", GAIN.metrics.f1_macro[0], C.b], ["R7 + sparse group lasso", byId.r_SGL_channels.metrics.f1_macro[0], C.a], ["R7 + XGBoost", byId.r_XGB_channels.metrics.f1_macro[0], C.a]] }];
function setState(i) {
  const st = STATES[i]; document.getElementById("vt").textContent = st.t; document.getElementById("vs").textContent = st.s; document.getElementById("vn").textContent = st.n || "";
  [...vr.children].forEach((row, k) => { const r = st.rows[k]; row.hidden = !r; if (!r) return;
    row.children[0].textContent = r[0]; row.children[0].title = r[0]; row.children[2].textContent = st.fmt ? st.fmt(r[1], r) : f3(r[1]);
    const mk = row.children[1].querySelector(".mk"); mk.hidden = !r[4]; mk.style.left = `${(1 - st.lo) / (st.hi - st.lo) * 100}%`;
    const sp = row.children[1].firstElementChild; sp.style.background = r[2]; sp.style.width = `${Math.max(0, Math.min(1, (r[1] - st.lo) / (st.hi - st.lo))) * 100}%`; });
  document.querySelectorAll(".step").forEach(s => s.classList.toggle("on", +s.dataset.s === i));
}
const io = new IntersectionObserver(es => es.forEach(e => { if (e.isIntersecting) setState(+e.target.dataset.s); }), { rootMargin: "-45% 0px -45% 0px" });
document.querySelectorAll(".step").forEach(s => io.observe(s));
setState(0);
