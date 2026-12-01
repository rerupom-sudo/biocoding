// ---------- 2. All metrics together; maxima stay inside evaluation groups.
const MS = { sel:null };
function metricMatrix(ms, id, highlight=true, selection=null) {
  const best=Object.fromEntries(MET.map(([k,,d])=>[k, d>0 ? Math.max(...ms.filter(m=>m.id!=='n_GAIN').map(m=>m.metrics[k]?.[0] ?? -Infinity)) : Math.min(...ms.filter(m=>m.id!=='n_GAIN').map(m=>m.metrics[k]?.[0] ?? Infinity))]));
  return `<div class="tbl" tabindex="0" role="region" aria-label="${esc(id)} 지표 표"><table class="metric-table" data-matrix="${id}"><thead><tr><th class="l">모형</th>${selection ? '<th class="l">입력 선택 횟수</th>' : ''}${MET.map(([k,n,d])=>`<th data-metric="${k}" title="${d>0?'높을수록':'낮을수록'} 좋음">${n} ${d>0?'↑':'↓'}</th>`).join('')}</tr></thead><tbody>${ms.slice().sort((a,b)=>b.metrics.f1_macro[0]-a.metrics.f1_macro[0]).map(m=>`<tr data-id="${m.id}" class="${MS.sel===m.id?'sel':''}"><td class="l">${esc(m.label)}</td>${selection ? `<td class="l">${selection(m)}</td>` : ''}${MET.map(([k])=>{const v=m.metrics[k]?.[0],sd=m.metrics[k]?.[1];return `<td data-metric="${k}" data-value="${v}" class="${highlight && m.id!=='n_GAIN' && v===best[k]?'best':''}" title="평균 ${v ?? '결과 없음'} · 반복 간 SD ${sd ?? '결과 없음'}">${f3(v)}</td>`;}).join('')}</tr>`).join('')}</tbody></table></div>`;
}
const compareReps = [
  ['mrna', 'R1', 'var(--lumA)'],
  ['concat', 'R4', 'var(--lumB)'],
  ['delta', 'R5', 'var(--her2)'],
  ['channels', 'R7', 'var(--basal)'],
];
const noComparison = '<p class="small muted">해당 조건의 평가 결과가 아직 없습니다.</p>';

const comparisonData = /* COMPARISON_DATA */ null;
const repeatColors = ['#007f87', '#a94624', '#8056a6'];

function scoreAxes(values, { left, right, top, bottom }) {
  const min = Math.min(...values), max = Math.max(...values);
  const pad = Math.max(0.01, (max - min) * 0.1);
  const lo = min - pad, hi = max + pad;
  const y = lin(lo, hi, bottom, top);
  const grid = ticks(lo, hi, 5).map(t =>
    `<line x1="${left}" x2="${right}" y1="${y(t)}" y2="${y(t)}" stroke="var(--line)"/><text x="${left - 8}" y="${y(t) + 4}" text-anchor="end">${+t.toFixed(3)}</text>`).join('');
  return { y, grid };
}

function foldDistribution(models, metric) {
  const groups = models.map(model => comparisonData.inputs[model.id].folds);
  const { y, grid } = scoreAxes(groups.flatMap(g => g.map(r => r[metric])),
    { left: 56, right: 628, top: 16, bottom: 205 });
  let chart = grid;
  groups.forEach((group, i) => {
    const x = 127 + 143 * i;
    const sorted = group.map(row => row[metric]).sort((a, b) => a - b);
    const quantile = p => {
      const pos = (sorted.length - 1) * p, low = Math.floor(pos), high = Math.ceil(pos);
      return sorted[low] + (sorted[high] - sorted[low]) * (pos - low);
    };
    const q1 = quantile(.25), q3 = quantile(.75), iqr = q3 - q1;
    const inside = sorted.filter(v => q1 - 1.5 * iqr <= v && v <= q3 + 1.5 * iqr);
    const low = y(inside[0]), high = y(inside.at(-1));
    chart += `<path d="M${x} ${high}V${low} M${x-13} ${high}h26 M${x-13} ${low}h26" stroke="var(--muted)" fill="none"/>
      <rect x="${x-29}" y="${y(q3)}" width="58" height="${y(q1)-y(q3)}" fill="var(--soft)" stroke="var(--muted)"/>
      <line x1="${x-29}" x2="${x+29}" y1="${y(quantile(.5))}" y2="${y(quantile(.5))}" stroke="var(--ink)"/>
      <text x="${x}" y="226" class="ink" text-anchor="middle">${esc(models[i].label)}</text>`;
    chart += group.map(row => {
      const px = x + (row.repeat - 1) * 18 + (row.fold - 2) * 2.8;
      return `<circle data-fold-score cx="${px}" cy="${y(row[metric])}" r="3.7" fill="${repeatColors[row.repeat]}" stroke="var(--bg)" stroke-width="0.8"><title>${esc(models[i].label)} · 반복 ${row.repeat+1}, fold ${row.fold+1} · ${f3(row[metric])}</title></circle>`;
    }).join('');
  });
  return svgWrap(640, 238, chart, METL[metric] + ' 외부 fold별 점수 분포')
    + legend(repeatColors.map((color, i) => [color, '반복 ' + (i + 1)]));
}

function deltaChart(models) {
  const items = models.map(m => ({label: m.label, id: m.id, values: comparisonData.inputs[m.id].delta}));
  const min = Math.min(0, ...items.flatMap(m => m.values)), max = Math.max(0, ...items.flatMap(m => m.values));
  const lo = min - .008, hi = max + .008, x = lin(lo, hi, 148, 438);
  const signed = v => (v > 0 ? '+' : '') + f3(v);
  const tickLabels = [...new Set([0, ...ticks(lo, hi, 5)])].sort((a, b) => a - b);
  let chart = tickLabels.map(t => `<line x1="${x(t)}" x2="${x(t)}" y1="10" y2="140" stroke="${t===0 ? 'var(--ink)' : 'var(--line)'}" ${t===0 ? 'stroke-dasharray="4 3"' : ''}/><text x="${x(t)}" y="159" text-anchor="middle">${signed(t)}</text>`).join('');
  items.forEach(({label, id, values: [diff, lower, upper]}, i) => {
    const y = 25 + i * 32, reference = id === 'input_delta';
    const color = lower > 0 ? 'var(--accent)' : 'var(--muted)';
    chart += `<text x="138" y="${y+4}" text-anchor="end" class="ink">${esc(label)}${reference ? ' (기준)' : ''}</text>
      ${reference ? '' : `<line x1="${x(lower)}" x2="${x(upper)}" y1="${y}" y2="${y}" stroke="${color}" stroke-width="2"/>`}
      <circle cx="${x(diff)}" cy="${y}" r="4.5" fill="${color}"/>
      <text x="451" y="${y+4}" class="ink">${signed(diff)}${reference ? '' : ` [${signed(lower)}, ${signed(upper)}]`}</text>`;
  });
  return svgWrap(640, 172, chart, 'R5 대비 macro-F1 차이와 95% 신뢰구간');
}

function classifierOrder(models, metric) {
  return models.slice().sort((a,b) => METD[metric] * (b.metrics[metric][0] - a.metrics[metric][0]));
}

function classifierMeans(models, metric, width) {
  const sorted = classifierOrder(models, metric);
  const bounds = sorted.flatMap(m => {
    const [mean, sd] = m.metrics[metric];
    return [mean - sd, mean + sd];
  });
  const low = Math.min(...bounds), high = Math.max(...bounds);
  const pad = Math.max(.005, (high - low) * .09);
  const left = width < 450 ? 128 : 174, right = width - 91;
  const height = sorted.length * 31 + 42;
  const x = lin(low - pad, high + pad, left, right);
  let chart = ticks(low - pad, high + pad, width < 450 ? 2 : 5).map(t =>
    `<line x1="${x(t)}" x2="${x(t)}" y1="10" y2="${height-43}" stroke="var(--line)"/>
      <text x="${x(t)}" y="${height-24}" text-anchor="middle">${f3(t)}</text>`).join('');
  sorted.forEach((m, i) => {
    const [mean, sd] = m.metrics[metric];
    const y = 17 + i * 31, focus = m.id === 'fixed_XGBoost';
    const color = focus ? 'var(--accent)' : 'var(--muted)';
    const lo = x(mean - sd), hi = x(mean + sd), value = `${f3(mean)} ± ${f3(sd)}`;
    chart += `<g data-classifier-mean="${m.id}" data-mean="${mean}">
      <title>${esc(m.label)} · ${METL[metric]} · ${value}</title>
      <text x="${left-7}" y="${y+4}" text-anchor="end" style="fill:${color};font-weight:${focus?700:400}">${esc(m.label)}</text>
      <path d="M${lo} ${y}H${hi} M${lo} ${y-4}v8 M${hi} ${y-4}v8" fill="none" stroke="${color}"/>
      <circle cx="${x(mean)}" cy="${y}" r="4.5" fill="${color}"/>
      <text x="${width-2}" y="${y+4}" text-anchor="end" style="fill:${color};font-weight:${focus?700:400}">${value}</text>
    </g>`;
  });
  chart += `<text x="${(left+right)/2}" y="${height-5}" text-anchor="middle">${METL[metric]}</text>`;
  return svgWrap(width, height, chart, METL[metric] + ' 분류기별 평균과 표본 SD');
}

function classifierDistribution(models, metric, width) {
  const sorted = classifierOrder(models, metric);
  const rows = sorted.flatMap(m => comparisonData.fixedFolds[m.id]);
  const values = rows.map(row => row[metric]);
  const lo = Math.min(...values), hi = Math.max(...values);
  const pad = Math.max(.01,(hi-lo)*.08);
  const left = width < 450 ? 128 : 174, right = width - 23, height = 38 + sorted.length * 32;
  const x = lin(lo-pad,hi+pad,left,right);
  let chart = ticks(lo-pad,hi+pad,width < 450 ? 3 : 6).map(t =>
    `<line x1="${x(t)}" x2="${x(t)}" y1="12" y2="${height-42}" stroke="var(--line)"/><text x="${x(t)}" y="${height-23}" text-anchor="middle">${f3(t)}</text>`).join('');
  sorted.forEach((m,i) => {
    const group = comparisonData.fixedFolds[m.id];
    const v = group.map(row => row[metric]).sort((a,b) => a-b);
    const q = p => {
      const j = p*(v.length-1), a = Math.floor(j);
      return v[a] + (v[Math.ceil(j)]-v[a])*(j-a);
    };
    const q1=q(.25), q3=q(.75), spread=q3-q1;
    const inside=v.filter(n => n>=q1-1.5*spread && n<=q3+1.5*spread);
    const y=18+i*32, focus=m.id==='fixed_XGBoost';
    const stroke=focus?'var(--accent)':'var(--muted)';
    chart += `<g data-classifier="${m.id}" data-mean="${m.metrics[metric][0]}">
      <text x="${left-7}" y="${y+4}" class="${focus?'':'ink'}" style="fill:${focus?'var(--accent)':'var(--ink)'};font-weight:${focus?700:400}" text-anchor="end">${esc(m.label)}</text>
      <path d="M${x(inside[0])} ${y}H${x(inside.at(-1))} M${x(inside[0])} ${y-6}v12 M${x(inside.at(-1))} ${y-6}v12" stroke="${stroke}" fill="none"/>
      <rect x="${x(q1)}" y="${y-8}" width="${Math.max(0.6,x(q3)-x(q1))}" height="16" stroke="${stroke}" fill="var(--soft)"/>
      <line x1="${x(q(.5))}" x2="${x(q(.5))}" y1="${y-8}" y2="${y+8}" stroke="${stroke}" stroke-width="2"/>
      ${group.map(row => `<circle data-classifier-fold cx="${x(row[metric])}" cy="${y+(row.repeat-1)*6+(row.fold-2)*.48}" r="3.6" fill="${repeatColors[row.repeat]}" stroke="var(--bg)" stroke-width=".7"><title>${esc(m.label)} · 반복 ${row.repeat+1}, fold ${row.fold+1} · ${f3(row[metric])}</title></circle>`).join('')}
    </g>`;
  });
  chart += `<text x="${(left+right)/2}" y="${height-4}" text-anchor="middle">${METL[metric]}</text>`;
  return svgWrap(width,height,chart,METL[metric]+' 분류기별 성능 분포')
    + legend(repeatColors.map((color,i) => [color,'반복 '+(i+1)]));
}

const trendSeries = {
  ann:['논문 기반 δ+ANN','#a63f2e'],
  delta:['δ+XGBoost','#185e9d'],
  r7:['R7+XGBoost','#14735c']
};

function followUpTrend(series, label, width) {
  const entries=Object.entries(series);
  const points=entries.flatMap(([,p])=>p);
  const counts=[...new Set(points.map(p=>p.genes))].sort((a,b)=>a-b);
  const left = 62, right = width - 23;
  const {y,grid}=scoreAxes(points.flatMap(p=>[p.mean-p.sd,p.mean+p.sd]),{left,right,top:18,bottom:246});
  const x=lin(counts[0],counts.at(-1),left,right);
  const shown=width < 560 ? counts.filter((k,i)=>i===0 || i===counts.length-1 || k===2000 || k===3500) : counts;
  let chart=grid;
  chart+=shown.map(k=>`<text x="${x(k)}" y="267" text-anchor="middle">${k.toLocaleString('ko-KR')}</text>`).join('');
  chart+=`<text x="${(left+right)/2}" y="292" text-anchor="middle">유전자 수</text><text x="13" y="133" text-anchor="middle" transform="rotate(-90 13 133)">macro-F1</text>`;
  for (const [key, rows] of entries) {
    const [name,color]=trendSeries[key];
    chart+=`<polyline fill="none" stroke="${color}" stroke-width="2" points="${rows.map(p=>`${x(p.genes)},${y(p.mean)}`).join(' ')}"/>`;
    chart+=rows.map(({genes,mean,sd})=>{
      const a=x(genes), b=y(mean+sd), c=y(mean-sd);
      return `<path d="M${a} ${b}V${c} M${a-4} ${b}h8 M${a-4} ${c}h8" fill="none" stroke="${color}"/>
        <circle data-trend-gene="${genes}" data-series="${key}" cx="${a}" cy="${y(mean)}" r="4.3" fill="${color}"><title>${name} · ${genes.toLocaleString('ko-KR')}개 · ${f3(mean)} ± ${f3(sd)}</title></circle>`;
    }).join('');
  }
  return svgWrap(width,300,chart,label)
    + legend(entries.map(([key])=>[trendSeries[key][1],trendSeries[key][0]]));
}

function selectionEvidence(models) {
  const ordered=models.slice().sort((a,b)=>b.metrics.f1_macro[0]-a.metrics.f1_macro[0]);
  const xgb=ordered.find(m=>m.id==='fixed_XGBoost');
  const [mean,sd]=xgb.metrics.f1_macro;
  const leader=ordered[0];
  const rank=1+ordered.filter(m=>m.metrics.f1_macro[0]>mean).length;
  return `R7·2,000개 고정 조건에서 XGBoost의 macro-F1은 ${f3(mean)} ± ${f3(sd)}, 15개 중 ${rank}위였습니다. ${rank>1?`최고 관측 평균은 ${esc(leader.label)}의 ${f3(leader.metrics.f1_macro[0])}였습니다. `:''}저장된 결과에서 후속 분석에 사용된 모형은 XGBoost입니다. 선정 이유를 명시한 기록은 확인되지 않았습니다. 순위는 이 조건에서 관측한 평균의 순서입니다.`;
}

function inputMetrics(models, metrics, first='입력 방식', id='input-all-metrics') {
  if (!models.length || !metrics.length) return noComparison;
  const best = Object.fromEntries(metrics.map(([key,,direction]) => {
    const values = models.map(m => m.metrics[key]?.[0]).filter(Number.isFinite);
    return [key, (direction > 0 ? Math.max : Math.min)(...values)];
  }));
  return `<div class="tbl" tabindex="0" role="region" aria-label="${first}별 전체 평가지표"><table class="metric-table" data-matrix="${id}">
    <thead><tr><th class="l" scope="col">${first}</th>${metrics.map(([key,label,direction]) => `<th scope="col" data-metric="${key}">${label} ${direction > 0 ? '↑' : '↓'}</th>`).join('')}</tr></thead>
    <tbody>${models.map(m => `<tr data-compare-id="${m.id}"><th class="l" scope="row">${esc(m.label)}</th>${metrics.map(([key]) => {
      const [mean, sd] = m.metrics[key] || [];
      if (!Number.isFinite(mean)) return '<td>–</td>';
      return `<td data-metric="${key}" data-value="${mean}" class="${mean === best[key] ? 'best' : ''}"${id === 'r7-fixed-metrics' ? ` title="평균 ${f3(mean)} · 반복 간 SD ${f3(sd)}"` : ''}>${f3(mean)}${Number.isFinite(sd) ? ' ± ' + f3(sd) : ''}</td>`;
    }).join('')}</tr>`).join('')}</tbody>
  </table></div>`;
}

function selectionSummary(model) {
  const counts = D.compare_selection[model.id];
  if (!counts) return '<span class="small muted">선택 기록 없음</span>';
  const label = compareReps.map(([key,name]) => name + ' ' + (counts[key] || 0)).join(' · ');
  return `<div class="selection-summary" title="${esc(label)}"><div class="selection-track" role="img" aria-label="${esc(label)}">${compareReps.map(([key,,color]) => `<span style="width:${100*(counts[key]||0)/15}%;background:${color}"></span>`).join('')}</div><span class="small">R7 ${counts.channels || 0}/15회</span><span class="small muted">${esc(label)}</span></div>`;
}

RENDER.models=()=>{
  const nested = D.models.filter(m => m.group === 'nested' && m.id !== 'n_GAIN')
    .map(m => ({...m, metrics: comparisonData.nestedMetrics[m.id]}));
  const fixedR7 = D.compare_fixed_r7.map(m=>({...m,metrics:comparisonData.fixedMetrics[m.id]}));
  const available = key => fixedR7.every(m => m.metrics[key]?.every(Number.isFinite));
  const modelById = {...byId, ...Object.fromEntries([...fixedR7, ...nested].map(m => [m.id,m]))};
  const metrics = MET.filter(([key]) => D.compare_inputs.some(m => Number.isFinite(m.metrics[key]?.[0])));
  MS.sel = nested.slice().sort((a,b) => b.metrics.f1_macro[0] - a.metrics.f1_macro[0])[0]?.id;
  $('#t-models').innerHTML=`
  <div class="panel"><h2>1. 같은 분류기에서 입력 방식 비교</h2>
    <p class="small muted">Elastic-net · 유전자 2,000개 · TCGA 공통 환자 분할 · 외부 5겹 × 3반복</p>
    <div class="controls"><label for="input-metric">평가지표</label><select id="input-metric">${metrics.map(([key,label]) => `<option value="${key}">${label}</option>`).join('')}</select></div>
    <h3>외부 fold별 점수 분포</h3>
    <p>외부 fold별 점수 분포에서 같은 분류기의 입력별 중앙값과 점수 변동을 비교합니다.</p>
    <p class="small muted" aria-live="polite" id="input-best"></p>
    <div class="tbl" id="input-result"></div>
    <p class="small muted">입력별 실제 외부 시험 fold 점수 15개입니다. 학습 환자가 겹치므로 15점을 독립 실험으로 해석할 수 없습니다. 상자는 사분위 범위, 수염은 1.5 IQR 이내 관측 범위입니다.</p>
    <div class="input-metrics">
      <h3>입력 방식별 전체 평가지표</h3>
      <p class="small muted">반복마다 fold 5개의 외부 시험 예측 669건을 합쳐 점수를 계산했습니다. 표의 평균 ± SD는 이 세 반복 점수의 평균과 표본 표준편차입니다. 그래프의 외부 fold별 집계와 단위가 다릅니다.</p>
      ${inputMetrics(D.compare_inputs, metrics)}
    </div>
    <details><summary>입력과 튜닝 조건</summary><p>R1은 log1p(mRNA), R4는 이에 log1p(miRNA)와 훈련 겹 분산 상위 2,000개 CpG β를 연결한 입력, R5는 정리한 δ를 적용한 log1p(δ × mRNA), R7은 mRNA와 연결 miRNA·CpG 요약을 각각 입력합니다. 입력별로 동일한 내부 층화 3겹에서 C = 0.01, 0.1, 1, 10, 100 중 평균 macro-F1으로 선택했습니다. 혼합비 0.5와 클래스 균형 가중을 고정했습니다.</p></details>
  </div>
  <div class="panel"><h2>2. 기준선 대비 macro-F1 차이와 95% 신뢰구간</h2>
    <p>같은 Elastic-net에서 R5 δ를 기준으로 입력을 바꿨을 때 macro-F1이 얼마나 달라지는지 보여줍니다.</p>
    <div class="tbl">${deltaChart(D.compare_inputs)}</div>
    <p id="improvement-result"></p>
    <details><summary>기준선과 신뢰구간의 계산 방법</summary>
      <p>입력 비교 기준은 <b>R5 δ + Elastic-net</b>입니다. 프로젝트의 GAIN-BRCA 재평가 기준선은 <b>정리한 R5 δ + 논문 설정 DNN</b>입니다. 정리한 δ 구현은 miRNA 이름을 정규화하고 유전자마다 조절자 변환을 독립적으로 산술 평균합니다. 공개 코드의 역사적 재현(E0)은 전체 자료 MinMax와 10겹 × 5반복을 사용했습니다.</p>
      <p>Δ는 입력별 3반복 평균 macro-F1에서 R5의 평균을 뺀 점수 차이입니다. 같은 환자·반복·외부 fold의 예측을 짝지었습니다. 아형별로 환자를 복원 추출하고 동일 환자 표본을 두 방법과 세 반복에 함께 적용해 Δ를 2,000번 계산했습니다. 가로선은 2.5–97.5 백분위수입니다. 저장된 분할과 적합 모형에 조건부인 환자 표본 변동을 추정합니다. 재학습과 새 분할에 따른 변동은 포함되지 않습니다. 구간은 비교별 95%이며 다중비교 보정과 유의성 검정은 적용하지 않았습니다.</p>
      <p>자료는 claude/oof_fixed.csv입니다. 프로젝트의 다른 대비표는 별도 실험의 예측을 사용합니다. 구현은 gainx.bootstrap_contrast를 재사용합니다.</p>
    </details>
  </div>
  <div class="panel"><h2>3. R7 입력·유전자 2,000개에서 15개 분류기의 성능 비교</h2>
    <p>동일한 R7 입력과 환자 분할에서 분류기별 예측 성능과 변동을 비교합니다. 유전자 2,000개는 공통 비교 조건이며, 최적 유전자 수로 확정한 값은 아닙니다.</p>
    <p><strong>어떤 근거로 XGBoost를 후속 분석 대상으로 선정했는가?</strong></p>
    <h3>분류기별 평균 ± SD</h3>
    <div class="controls"><label for="classifier-metric">평가지표</label><select id="classifier-metric">${MET.map(([k,label])=>`<option value="${k}" ${available(k)?'':'disabled'}>${label}${available(k)?'':' · 집계 결과 없음'}</option>`).join('')}</select></div>
    <div id="classifier-means"></div>
    <p class="small muted">점은 반복별 OOF 성능의 평균, 오차막대는 세 반복의 표본 SD입니다. SD는 신뢰구간이 아닙니다. 강조 색은 후속 분석에 사용한 XGBoost를 나타냅니다.</p>
    <details><summary>성능 분포 자세히 보기</summary>
      <div id="classifier-distribution"></div>
      <p class="small muted">점은 외부 시험 fold별 점수입니다. 상자 안 선은 중앙값, 상자는 사분위 범위이며 수염은 1.5 IQR 범위 안의 관측값까지 표시합니다. 학습 환자가 겹치므로 15개 점을 독립적인 실험으로 해석할 수 없습니다.</p>
    </details>
    <h3>분류기별 전체 평가지표</h3>
    <p class="small muted">박스플롯은 fold별 분포입니다. 표는 반복마다 외부 시험 환자 669명의 예측을 모아 계산한 반복별 OOF 지표의 평균 ± 표본 SD입니다.</p>
    ${inputMetrics(fixedR7.slice().sort((a,b)=>b.metrics.f1_macro[0]-a.metrics.f1_macro[0]), MET, '모형', 'r7-fixed-metrics')}
    <h3>XGBoost 선정 근거</h3><p>${selectionEvidence(fixedR7)}</p>
    <p class="small muted">작은 평균 차이와 상자의 모양은 통계적 우위를 판단하는 근거로 사용하지 않았습니다.</p>
  </div>
  <div class="panel"><h2>4. 후속 분석: 유전자 수와 입력 방식에 따른 성능 변화</h2>
    <h3>같은 XGBoost에서 입력 방식에 따른 성능 변화</h3>
    <p><strong>XGBoost를 유지하고 입력 방식을 바꾸면 성능이 달라지는가?</strong></p>
    <div id="follow-up-xgb"></div>
    <p class="small muted">점은 반복별 OOF macro-F1의 평균입니다. 오차막대는 반복 간 표본 SD이며 신뢰구간이 아닙니다. 500~5,000개의 열 지점에서 비교했습니다. 유전자 수에 따라 두 입력의 관측 평균 순서가 바뀌어 R7의 추가 개선은 일관되지 않았습니다.</p>
    <h3>세 분석 조합의 유전자 수별 성능 비교</h3>
    <div id="follow-up-three"></div>
    <p class="small muted">공통 평가 조건에서 재평가한 논문 기반 방법을 포함합니다. 세 조합의 실제 결과가 모두 있는 500~5,000개를 표시했습니다. 점은 평균, 오차막대는 반복 간 표본 SD이며 신뢰구간이 아닙니다. 이 범위에서 두 XGBoost 조합의 관측 평균은 각 지점의 δ+ANN 평균보다 높았습니다. 관측 최고점은 탐색 결과입니다.</p>
    <div class="tbl"><table><thead><tr><th scope="col" class="l">비교</th><th scope="col" class="l">확인하는 내용</th></tr></thead><tbody>
      <tr><td class="l">δ+ANN ↔ R7+XGBoost</td><td class="l">전체 분석 방식을 바꾸면 성능이 달라지는가?</td></tr>
      <tr><td class="l">δ+ANN ↔ δ+XGBoost</td><td class="l">δ 입력에서 분류·학습 절차를 바꾸면 성능이 달라지는가?</td></tr>
      <tr><td class="l">δ+XGBoost ↔ R7+XGBoost</td><td class="l">XGBoost에서 입력 방식을 바꾸면 성능이 달라지는가?</td></tr>
    </tbody></table></div>
    <p>ANN과 XGBoost 사이에는 분류기 외에도 스케일링과 클래스 가중치의 차이가 있으므로, 관측 차이는 분류·학습 절차 전체에 해당합니다.</p>
    <details><summary>평가 조건과 계산 방법</summary>
      <p>TCGA-BRCA 환자 669명의 동일한 외부 5겹 × 3반복 분할을 사용했습니다. 같은 fold와 유전자 수에서 훈련 환자의 log1p(mRNA) 분산 순위 상위 유전자 목록과 입력 순서를 공유합니다. 전처리는 각 외부 훈련 fold에서 학습합니다. 선은 실제 유전자 수에 배치한 측정 지점을 연결합니다.</p>
      <p>3절은 고정 R7·2,000개 Python 실험입니다. 후보 설정이 있는 모형은 내부 층화 3겹에서 튜닝했습니다. 4절은 별도 실험의 고정 설정입니다. XGBoost는 트리 300개, 깊이 4, 학습률 0.1, subsample 0.8, colsample_bytree 0.5, 시드 0과 훈련 fold의 클래스 균형 가중을 사용했습니다. 두 입력에서 훈련 기준으로 상수 열을 제거하고 표준화했습니다.</p>
      <p>δ+ANN은 유전자 수마다 새로 학습한 Dense 300→100→25→4 모형입니다. 은닉층 ReLU, 출력 Softmax, Adam, sparse categorical cross-entropy, 20 epoch, batch size 10, 시드 20261130을 사용했습니다. 훈련 fold에서 MinMaxScaler를 적합했고 클래스 가중치는 사용하지 않았습니다. δ는 프로젝트의 논문 기반 변환입니다.</p>
      <p>각 반복에서 외부 시험 fold 다섯 개의 환자별 예측을 모아 지표를 계산하고, 세 반복 점수의 평균과 표본 SD를 구했습니다.</p>
      <p class="small muted">3절은 claude/parts/oof_*.csv의 외부 시험 예측과 claude/results_fixed_all.csv의 반복 지표를 사용했습니다. 4절은 brca_delta_r7_xgb_5000_20261128과 brca_three_way_gene_count_20261130의 저장 결과를 사용했습니다.</p>
    </details>
  </div>
  <div class="panel"><h2>5. 분류기+입력 선택 절차의 성능</h2>
    <p>각 분류기가 입력과 설정을 내부에서 선택했을 때 전체 절차의 성능은 어떤가?</p>
    <p class="small muted">각 행은 분류기와 입력 선택을 합친 절차의 성능입니다. 후보가 있는 모형은 설정도 내부에서 선택했습니다.</p>
    <details><summary>평가 조건</summary><p class="small muted">Python · 유전자 2,000개 · 외부 층화 5겹 × 3반복 · 내부 층화 3겹의 평균 macro-F1으로 R1·R4·R5·R7 및 탐색 대상 설정을 선택합니다. 막대는 외부 15겹에서 최종 선택된 입력의 횟수입니다.</p></details>
    ${metricMatrix(nested,'nested',true,selectionSummary)}
    <div id="m-detail"></div>
  </div>`;

  const inputs = D.compare_inputs;
  const aboveZero = inputs.filter(m => comparisonData.inputs[m.id].delta[1] > 0);
  $('#improvement-result').textContent = aboveZero.length
    ? '조건부 95% 구간 전체가 0보다 높은 입력은 ' + aboveZero.map(m => m.label).join(', ') + '입니다.'
    : '조건부 95% 구간 전체가 0보다 높은 입력은 없었습니다.';
  const picker = $('#input-metric');
  function renderSelectedMetric() {
    const key = picker.value;
    const direction = METD[key];
    const best = (direction > 0 ? Math.max : Math.min)(...inputs.map(m => m.metrics[key][0]));
    const leaders = inputs.filter(m => m.metrics[key][0] === best).map(m => m.label);
    $('#input-best').textContent = `${METL[key]} 평균이 가장 좋은 입력은 ${leaders.join(', ')} (${f3(best)})입니다.`;
    $('#input-result').innerHTML = foldDistribution(inputs, key);
    if (available(key)) {
      classifierPicker.value=key;
      renderClassifier();
    }
  }
  const classifierPicker = $('#classifier-metric');
  const means = $('#classifier-means');
  const distribution = $('#classifier-distribution');
  let renderedClassifier;
  const renderClassifier = () => {
    const key = classifierPicker.value, width = means.clientWidth;
    const state = key + ':' + width;
    if (!width || state === renderedClassifier) return;
    renderedClassifier = state;
    means.innerHTML = classifierMeans(fixedR7,key,width);
    distribution.innerHTML = fixedR7.every(m => comparisonData.fixedFolds[m.id]?.length === 15
      && comparisonData.fixedFolds[m.id].every(row => Number.isFinite(row[key])))
      ? classifierDistribution(fixedR7,key,width) : noComparison;
  };
  classifierPicker.addEventListener('change',renderClassifier);
  new ResizeObserver(renderClassifier).observe(means);
  for (const [id, label] of [
    ['xgb','같은 XGBoost에서 입력 방식에 따른 성능 변화'],
    ['three','세 분석 조합의 유전자 수별 성능 비교']
  ]) {
    const el = $(`#follow-up-${id}`);
    let renderedWidth;
    const render = () => {
      const width = el.clientWidth;
      if (!width || width === renderedWidth) return;
      renderedWidth = width;
      el.innerHTML = followUpTrend(comparisonData.followUp[id],label,width);
    };
    new ResizeObserver(render).observe(el);
    render();
  }
  picker.addEventListener('change', renderSelectedMetric);
  renderSelectedMetric();
  for (const table of $('#t-models').querySelectorAll('table[data-matrix]')) {
    const detail = '#m-detail';
    table.querySelectorAll('tr[data-id]').forEach(row => row.onclick = () => {
      const model = modelById[row.dataset.id];
      const panel = $(detail).parentElement;
      panel.querySelectorAll('tr[data-id]').forEach(r => r.classList.toggle('sel', r === row));
      if (/_(RF|RF_paper)$/.test(model.id)) {
        $(detail).replaceChildren();
      } else {
        drawDetail(model, detail);
      }
    });
  }
  if (MS.sel) drawDetail(modelById[MS.sel]);
};
