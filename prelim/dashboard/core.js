// core.js — 대시보드 모형 계산 (브라우저와 node 빌드 점검이 같은 코드를 쓴다)
// 원자료(정규화 count, β) → R7 채널 열(표준화) → XGBoost 확률 · sparse group lasso 확률·기여도
function mirnaKey(s) { return String(s).trim().toLowerCase().replace(/-?[35]p$/, ""); }

function median(a) {
  const s = Float64Array.from(a).sort(); const n = s.length; if (!n) return 0;
  return n % 2 ? s[(n - 1) / 2] : (s[n / 2 - 1] + s[n / 2]) / 2;
}

// e: 유전자 count (model.genes 순서), m: miRNA count (model.mirnas), c: CpG β (model.cpgs). NaN·null → 학습 평균
function columnsFromRaw(M, e, m, c, opt) {
  const le = M.genes.map((_, i) => (e[i] == null || Number.isNaN(e[i])) ? M.imp_e[i] : Math.log1p(e[i]));
  const lm = M.mirnas.map((_, i) => (m[i] == null || Number.isNaN(m[i])) ? M.imp_m[i] : Math.log1p(m[i]));
  const cb = M.cpgs.map((_, i) => (c[i] == null || Number.isNaN(c[i])) ? M.imp_c[i] : c[i]);
  if (opt && opt.shiftExpr) for (const [gi, dz] of Object.entries(opt.shiftExpr)) le[gi] += dz;
  const u = M.links_mi.map(l => l.length ? l.reduce((s, k) => s + lm[k], 0) / l.length : 0);
  const v = M.links_cg.map(l => l.length ? median(l.map(k => cb[k])) : 0);
  const ch = [le, u, v];
  const z = new Float64Array(M.col_gene.length);
  for (let j = 0; j < z.length; j++) z[j] = (ch[M.col_ch[j]][M.col_gene[j]] - M.mu[j]) / M.sd[j];
  return z;
}

function softmax(a) { const mx = Math.max(...a); const e = a.map(x => Math.exp(x - mx)); const s = e.reduce((p, q) => p + q, 0); return e.map(x => x / s); }

function xgbProb(M, z) {
  const T = M.xgb.trees, mg = M.xgb.base.slice();
  for (let t = 0; t < T.length; t++) {
    const nodes = T[t]; let k = 0;
    while (nodes[k][0] >= 0) k = Math.fround(z[nodes[k][0]]) < Math.fround(nodes[k][1]) ? nodes[k][2] : nodes[k][3];
    mg[t % 4] += nodes[k][1];
  }
  return softmax(mg);
}

// 희소 선형 one-vs-rest (sparse group lasso · group lasso 공용). 반환: prob(정규화 확률), contrib[c] = [[열, 계수 × z], ...]
function sglPredict(M, z) { return linPredict(M.sgl, z); }
function glPredict(M, z) { return linPredict(M.gl, z); }
function linPredict(S, z) {
  const raw = [], contrib = [];
  for (let c = 0; c < 4; c++) {
    let s = S.b[c]; const cc = [];
    for (const [j, w] of S.w[c]) { const v = w * z[j]; s += v; cc.push([j, v]); }
    raw.push(1 / (1 + Math.exp(-s))); contrib.push(cc);
  }
  const t = raw.reduce((p, q) => p + q, 0);
  return { prob: raw.map(x => x / t), contrib };
}

if (typeof module !== "undefined") module.exports = { mirnaKey, median, columnsFromRaw, xgbProb, sglPredict, glPredict, linPredict, softmax };
