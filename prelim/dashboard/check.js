// check.js — 빌드 점검: node 로 가상 환자 6명을 계산해 파이썬 기준값과 비교
const fs = require("fs"); const core = require(process.argv[2]);
const D = JSON.parse(fs.readFileSync(process.argv[3], "utf8")); const M = D.model;
let worst = 0;
for (const v of D.virtual) {
  const z = core.columnsFromRaw(M, v.e, v.m, v.c);
  const px = core.xgbProb(M, z), ps = core.sglPredict(M, z).prob, pg = core.glPredict(M, z).prob;
  for (let c = 0; c < 4; c++) worst = Math.max(worst, Math.abs(px[c] - v.ref_xgb[c]), Math.abs(ps[c] - v.ref_sgl[c]), Math.abs(pg[c] - v.ref_gl[c]));
}
console.log(JSON.stringify({ virtual: D.virtual.length, max_abs_diff: worst }));
process.exit(worst < 1e-4 ? 0 : 1);
