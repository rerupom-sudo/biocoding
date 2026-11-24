# %% 24_dashboard_data.py — 대시보드용 집계 자료 + 최종 모형(669명 전체 적합) + 가상 환자 → dashboard/data.json
# 개인 단위 자료(환자 ID, 개인 예측)는 넣지 않는다. ROC·혼동행렬·보정곡선은 집계값만.
# 최종 모형: R7 채널(분산 상위 5,000 유전자) 위 XGBoost(18번과 같은 설정)와 sparse group lasso(벌점 0.02 × α_max, 17번 풀이기).
# 가상 환자: 같은 아형 환자 5명의 원자료 평균(경계 사례는 두 아형 각 3명 평균). 실제 환자가 아니다.
import os
for v in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"]:
    os.environ.setdefault(v, "4")
import sys, json, importlib.util
import numpy as np, pandas as pd, xgboost as xgb
from sklearn.metrics import roc_curve, confusion_matrix
from sklearn.utils.class_weight import compute_sample_weight
sys.path.insert(0, os.path.dirname(__file__))
import gainx as gx
spec = importlib.util.spec_from_file_location("gl", os.path.join(os.path.dirname(__file__), "17_group_lasso.py"))
gl = importlib.util.module_from_spec(spec); spec.loader.exec_module(gl)

ROOT = gx.ROOT; R = ROOT / "prelim/results/brca_prelim"; G5 = R / "glasso"; CMP = ROOT / "compare/20261028_nested_cv/claude"
OUT = R / "dashboard"; OUT.mkdir(exist_ok=True)
P = [f"p_{c}" for c in gx.CLASSES]
D, PRE, Y = gl.D, gl.PRE, gl.Y
GENES = np.array(D["genes"])
r3 = lambda x: None if x is None or (isinstance(x, float) and np.isnan(x)) else round(float(x), 4)

# %% 1. 모형별 집계 지표
NAME = {"LR_paper": "논문 LR", "KNN_paper": "논문 KNN (k = 4)", "RF_paper": "논문 RF (100)", "DNN": "논문 DNN",
        "LR_PCA50": "고전 로지스틱 (PCA 50)", "Ridge": "Ridge", "Lasso": "Lasso", "ElasticNet": "Elastic-net",
        "SCAD": "SCAD", "MCP": "MCP", "Bagging": "Bagging", "RF": "랜덤 포레스트 (500)", "AdaBoost": "AdaBoost",
        "GBM": "GBM", "XGBoost": "XGBoost"}
FAMILY = {"LR_paper": "논문 기준", "KNN_paper": "논문 기준", "RF_paper": "논문 기준", "DNN": "논문 기준",
          "LR_PCA50": "회귀", "Ridge": "회귀", "Lasso": "회귀", "ElasticNet": "회귀", "SCAD": "회귀", "MCP": "회귀",
          "Bagging": "앙상블", "RF": "앙상블", "AdaBoost": "앙상블", "GBM": "앙상블", "XGBoost": "앙상블"}
GRID = np.linspace(0, 1, 51)


def summarize(df, label):
    """df: patient, repeat, y_true, p_* (한 모형). 반복별 지표 → 평균·SD, ROC(평균 TPR), 혼동행렬(평균 건수), 보정곡선."""
    pid = np.sort(df.patient.unique()); per, rocs, cms, rel = [], [], [], []
    for r, g in df.groupby("repeat"):
        g = g.set_index("patient").loc[pid]; y = g.y_true.values.astype(int)
        Pr = g[P].values; Pr = Pr / Pr.sum(1, keepdims=True)
        per.append(gx.full_metrics(y, Pr))
        rocs.append([np.interp(GRID, *roc_curve(y == c, Pr[:, c])[:2]) for c in range(4)])
        cms.append(confusion_matrix(y, Pr.argmax(1), labels=range(4)))
        rel.append((Pr.max(1), Pr.argmax(1) == y))
    m = pd.DataFrame(per)
    conf = np.concatenate([a for a, _ in rel]); hit = np.concatenate([b for _, b in rel])
    bins = np.minimum((conf * 10).astype(int), 9)
    return dict(label=label, n_rep=len(per),
                metrics={k: [round(float(m[k].mean()), 6), round(float(m[k].std()), 6)] for k in m.columns},   # 표시 반올림은 화면에서 한 번만
                roc=[[r3(v) for v in np.mean([rc[c] for rc in rocs], 0)] for c in range(4)],
                cm=np.round(np.mean(cms, 0), 2).tolist(),
                rel=[[r3(conf[bins == b].mean()), r3(hit[bins == b].mean()), int((bins == b).sum() / len(per))]
                     for b in range(10) if (bins == b).any()])


models = []
on = pd.read_csv(CMP / "oof_nested.csv")
sel = pd.read_csv(CMP / "nested_selection.csv")
for k, g in on.groupby("classifier"):
    s = summarize(g, NAME[k])
    s.update(id=f"n_{k}", group="nested", family=FAMILY[k],
             selection=sel[sel.classifier == k].representation.value_counts().to_dict())
    models.append(s)
of = pd.read_csv(CMP / "oof_fixed.csv")
s = summarize(of[(of.representation == "delta") & (of.classifier == "DNN")], "GAIN-BRCA (δ + DNN)")
s.update(id="n_GAIN", group="nested", family="재현", selection={"delta": 15}); models.append(s)
R7NAME = {"XGB|channels": "XGBoost", "EN|channels": "Elastic-net", "SGL|channels": "Sparse group lasso",
          "GL|channels": "Group lasso", "gainl|R7": "GAIN-L", "linear_expr|R7": "선형 분류층 (발현만)",
          "EN|channels_shuffled": "Elastic-net · 섞은 연결", "SGL|channels_shuffled": "Sparse group lasso · 섞은 연결",
          "GL|channels_shuffled": "Group lasso · 섞은 연결", "gainl_shuffled|R7": "GAIN-L · 섞은 연결"}
o1 = pd.read_csv(G5 / "oof.csv"); o1["key"] = o1.model + "|" + o1.rep
o2 = pd.read_csv(R / "gainl/oof.csv"); o2["key"] = o2.model + "|R7"
o3 = pd.read_csv(G5 / "oof_xgb.csv"); o3["key"] = "XGB|channels"
for k, g in pd.concat([o1, o2, o3]).groupby("key"):
    s = summarize(g, R7NAME[k]); s.update(id="r_" + k.replace("|", "_"), group="r7", family="섞은 대조" if "shuffled" in k else "R7 확장")
    models.append(s)
print("모형", len(models))

# %% 2. 대비·가정 점검
ct = pd.read_csv(R / "contrasts.csv")
contrasts_h = [dict(h=r.hypothesis, label=r.contrast, diff=r3(r.diff_f1_macro), lo=r3(r.ci_low), hi=r3(r.ci_high), p=r3(r.p_holm))
               for r in ct.itertuples()]
pairs = pd.read_csv(G5 / "r7_metrics_pairs.csv")
contrasts_r7 = [dict(a=r.A, b=r.B, metric=r.metric, diff=r3(r.diff), lo=r3(r.lo), hi=r3(r.hi)) for r in pairs.itertuples()]
sc = pd.read_csv(G5 / "summary_contrasts.csv")
contrasts_links = [dict(a=R7NAME.get(r.a, r.a), b=R7NAME.get(r.b, r.b), diff=r3(r.diff), lo=r3(r.lo), hi=r3(r.hi), p=r3(r.p_holm))
                   for r in sc.itertuples()]
a12 = pd.read_csv(R / "assump_A1A2_v2.csv")
hist = {}
for reg in ["miRNA", "CpG"]:
    pr = pd.read_csv(R / f"assump_pairs_{reg}.csv.gz")
    edges = np.linspace(-0.8, 0.8, 41)
    hist[reg] = dict(edges=[r3(e) for e in edges], n=len(pr),
                     real=np.histogram(pr.rho.clip(-0.8, 0.8), edges, density=True)[0].round(3).tolist(),
                     rand=np.histogram(pr.rho_random.clip(-0.8, 0.8), edges, density=True)[0].round(3).tolist())
assump = dict(a12=[{k: (r3(v) if not isinstance(v, str) else v) for k, v in r.items()} for r in a12.to_dict("records")], hist=hist)

# %% 3. 유전자 해석표 (SGL 외부 15겹 · 안정성 선택 · SHAP)
PAM50 = set(open(ROOT / "prelim/08_pam50_ceiling.py").read().split('"""')[1].split())
sg = pd.read_csv(G5 / "summary_sgl_genes.csv")
st = pd.read_csv(G5 / "stability.csv"); st = st[st.rep == "channels"]
sh = pd.read_csv(G5 / "shap_gene_importance.csv")
shm = sh.groupby(["cls", "gene"]).agg(imp=("importance", "sum"), se=("share_expression", "mean"),
                                       sm=("share_miRNA", "mean"), sc=("share_CpG", "mean")).reset_index()
shm["imp"] /= 15
shm["rank"] = shm.groupby("cls").imp.rank(ascending=False, method="min").astype(int)
coef_all = pd.read_csv(G5 / "coef.csv")
def gene_table(model):
    d = coef_all[(coef_all.model == model) & (coef_all.rep == "channels")]
    f = d.groupby(["cls", "gene"]).split.nunique().rename("freq")
    bm = d.pivot_table(index=["cls", "gene"], columns="channel", values="coef", aggfunc=lambda c: c.sum() / 15).fillna(0)
    return bm.join(f).reset_index()
glt = gene_table("GL")
keep = set(glt[glt.freq >= 3].gene) | set(sg[sg.freq >= 3].gene) | set(shm[shm["rank"] <= 100].gene) | set(st[st.pi >= 0.3].gene) | (PAM50 & set(GENES))
gidx = {g: i for i, g in enumerate(GENES)}
deg_mi = np.asarray(D["A_mi"].sum(1)).ravel(); deg_cg = np.asarray(D["A_cg"].sum(1)).ravel()
Gall = gx.top_var(D["logE"], np.arange(len(Y)), 5000); in5000 = set(GENES[Gall])
genes_tab = []
for g in sorted(keep):
    row = dict(g=g, pam=g in PAM50, nm=int(deg_mi[gidx[g]]), nc=int(deg_cg[gidx[g]]), top=g in in5000, c={})
    for c in gx.CLASSES:
        a = sg[(sg.gene == g) & (sg.cls == c)]; b = shm[(shm.gene == g) & (shm.cls == c)]; s_ = st[(st.gene == g) & (st.cls == c)]
        pis = {ch: r3(s_[s_.channel == ch].pi.iloc[0]) if (s_.channel == ch).any() else 0 for ch in ["expression", "miRNA", "CpG"]}
        row["c"][c] = dict(f=int(a.freq.iloc[0]) if len(a) else 0,
                           b=[r3(a[f"b_{ch}"].iloc[0]) if len(a) and f"b_{ch}" in a else 0 for ch in ["expression", "miRNA", "CpG"]],
                           pi=[pis["expression"], pis["miRNA"], pis["CpG"]],
                           shap=r3(b.imp.iloc[0]) if len(b) else 0, rank=int(b["rank"].iloc[0]) if len(b) else None,
                           share=[r3(b.se.iloc[0]), r3(b.sm.iloc[0]), r3(b.sc.iloc[0])] if len(b) else None)
        q = glt[(glt.gene == g) & (glt.cls == c)]
        row["c"][c]["gl"] = dict(f=int(q.freq.iloc[0]) if len(q) else 0,
                                 b=[r3(q[ch].iloc[0]) if len(q) and ch in q else 0 for ch in ["expression", "miRNA", "CpG"]])
    genes_tab.append(row)
print("유전자 표", len(genes_tab))
stab_outer = pd.read_csv(G5 / "summary_stability_outer.csv").round(3).to_dict("records")
shap_vs = pd.read_csv(G5 / "summary_shap_vs_sgl.csv").round(3).to_dict("records")
collin = pd.read_csv(G5 / "summary_channel_collinearity.csv").round(3).to_dict("records")
stab_sel = pd.read_csv(G5 / "summary_stability_selection.csv").round(3).to_dict("records")

# %% 3-1. group lasso · sparse group lasso 비교 요약
selc = pd.read_csv(G5 / "selection.csv")
n_av = 1 + (deg_mi > 0).astype(int) + (deg_cg > 0).astype(int)
share = pd.read_csv(G5 / "summary_channel_share.csv")
gcmp = []
for (mdl, rep), d in coef_all[coef_all.model.isin(["GL", "SGL"])].groupby(["model", "rep"]):
    k = d.groupby(["split", "cls", "gene"]).channel.nunique().reset_index(name="k")
    k["av"] = k.gene.map(lambda g: int(n_av[gidx[g]]))
    mm = k[k.av >= 2]
    so = pd.read_csv(G5 / "summary_stability_outer.csv").query("model == @mdl and rep == @rep").iloc[0]
    sh_ = share.query("model == @mdl and rep == @rep").iloc[0]
    sl = selc.query("model == @mdl and rep == @rep")
    gcmp.append(dict(model=mdl, rep=rep, penalty=r3(sl.best.median()), nnz=int(sl.n_nonzero.median()),
                     genes_per_fit=r3(so.genes_per_fit), jaccard=r3(so.jaccard), stable12=int(so.stable_ge12), pam50=int(so.pam50_in_stable),
                     all_ch=r3((mm.k == mm.av).mean()), k_dist=[r3((mm.k == j).mean()) for j in (1, 2, 3)], n_multi=int(len(mm)),
                     share=[r3(sh_.expression), r3(sh_.miRNA), r3(sh_.CpG)]))
stab_all = pd.read_csv(G5 / "stability.csv")
stab_list = [dict(rep=r.rep, cls=r.cls, gene=r.gene, ch=r.channel, pi=r3(r.pi), pos=r3(r.sign_pos))
             for r in stab_all[stab_all.pi >= 0.6].sort_values(["rep", "cls", "pi"], ascending=[True, True, False]).itertuples()]
# SHAP 과 SGL 의 정보 비교 수치 (외부 15겹 × 아형)
sgl_c = coef_all[(coef_all.model == "SGL") & (coef_all.rep == "channels")]
cum80 = sh.sort_values("importance", ascending=False).groupby(["split", "cls"]).importance.apply(lambda v: int((v.cumsum() / v.sum() <= 0.8).sum() + 1))
top50 = sh[sh.groupby(["split", "cls"]).importance.rank(ascending=False) <= 50]
top50 = top50[top50.gene.map(lambda g: n_av[gidx[g]] >= 2)]
shap_cmp = dict(shap_nonzero=float(sh.groupby(["split", "cls"]).size().median()), shap_80=float(cum80.median()),
                sgl_genes=float(sgl_c.groupby(["split", "cls"]).gene.nunique().median()),
                shap_maxshare=r3(top50[["share_expression", "share_miRNA", "share_CpG"]].max(1).mean()))
print("SHAP 비교", shap_cmp)
print("GL·SGL 비교", [(g["model"], g["rep"], g["all_ch"]) for g in gcmp])

# %% 4. 최종 모형: 669명 전체 적합
ALL = np.arange(len(Y))
rp = gx.Rep("channels", D, PRE, top_genes=5000).fit(ALL)
nG = len(rp.G); kept = np.where(rp.keep)[0]; col_gene, col_ch = kept % nG, kept // nG   # 열 j → (G 안의 위치, 채널)
X = rp.transform(ALL)
xm = xgb.XGBClassifier(n_estimators=300, max_depth=4, learning_rate=0.1, subsample=0.8, colsample_bytree=0.5,
                       n_jobs=8, random_state=0, eval_metric="mlogloss")
xm.fit(X, Y, sample_weight=compute_sample_weight("balanced", Y))
bst = xm.get_booster()
cfg = json.loads(bst.save_config())
base = cfg["learner"]["learner_model_param"]["base_score"]
base = json.loads(base) if base.startswith("[") else [float(base)] * 4
base = [float(b) for b in np.atleast_1d(base)]
trees = []
def flat(node, out):
    i = len(out); out.append(None)
    if "leaf" in node:
        out[i] = [-1, float(node["leaf"]), 0, 0, 0]
    else:
        f = int(node["split"][1:]); thr = float(node["split_condition"])
        kids = {k["nodeid"]: k for k in node["children"]}
        out[i] = [f, thr, 0, 0, 0]
        yes = flat(kids[node["yes"]], out); no = flat(kids[node["no"]], out)
        out[i][2], out[i][3] = yes, no
        out[i][4] = yes if node["missing"] == node["yes"] else no
    return i
for t in bst.get_dump(dump_format="json"):
    nodes = []; flat(json.loads(t), nodes); trees.append(nodes)
# 기준점 점검: 여백(margin)을 직접 계산해 xgboost 와 비교
def xgb_margin(Xr):
    M = np.tile(np.array(base, float), (len(Xr), 1)) if len(base) == 4 else np.zeros((len(Xr), 4))
    for t, nodes in enumerate(trees):
        c = t % 4
        for i, x in enumerate(Xr):
            k = 0
            while nodes[k][0] >= 0:
                k = nodes[k][2] if np.float32(x[nodes[k][0]]) < np.float32(nodes[k][1]) else nodes[k][3]
            M[i, c] += nodes[k][1]
    return M
m_ref = bst.predict(xgb.DMatrix(X[:20]), output_margin=True)
m_my = xgb_margin(X[:20])
if np.abs(m_ref - m_my).max() > 1e-4:   # base_score 가 확률 척도로 저장된 판(3.x)이면 logit 으로 바꿔 다시 확인
    base = list(np.log(np.array(base)) if len(base) == 4 else base)
    m_my = xgb_margin(X[:20])
print("XGB 여백 최대 차이", np.abs(m_ref - m_my).max())
assert np.abs(m_ref - m_my).max() < 1e-4

# SGL: 17번 design 과 같은 정렬(유전자 → 채널), 같은 경로 풀이
order = np.lexsort((col_ch, col_gene)); gl_sorted = col_gene[order]
ptr = np.r_[0, np.flatnonzero(np.diff(gl_sorted)) + 1, len(order)].astype(np.int32)
LAM = {m: float(selc.query("model == @m and rep == 'channels'").best.median()) for m in ["SGL", "GL"]}
def lin_export(mdl):
    W, B = gl.fit_ovr(mdl, LAM[mdl], X[:, order], Y, ptr)
    Wc = np.zeros_like(W); Wc[:, order] = W                 # 원래 열 순서로
    out = dict(b=[round(float(b), 6) for b in B], w=[[[int(j), round(float(Wc[c, j]), 6)] for j in np.flatnonzero(Wc[c])] for c in range(4)])
    print(mdl, "벌점", LAM[mdl], "0 아닌 계수", [len(w) for w in out["w"]])
    return out
sgl, glm = lin_export("SGL"), lin_export("GL")

# 원자료 → 열 계산에 필요한 연결 정보
Ai, Ac = D["A_mi"].tocsr(), D["A_cg"].tocsr()
mi_need = sorted({int(j) for g in rp.G for j in Ai.indices[Ai.indptr[g]:Ai.indptr[g + 1]]})
cg_need = sorted({int(j) for g in rp.G for j in Ac.indices[Ac.indptr[g]:Ac.indptr[g + 1]]})
mi_pos = {j: k for k, j in enumerate(mi_need)}; cg_pos = {j: k for k, j in enumerate(cg_need)}
links_mi = [[mi_pos[int(j)] for j in Ai.indices[Ai.indptr[g]:Ai.indptr[g + 1]]] for g in rp.G]
links_cg = [[cg_pos[int(j)] for j in Ac.indices[Ac.indptr[g]:Ac.indptr[g + 1]]] for g in rp.G]
logMI = np.log1p(D["MI"]); CGm = D["CG"]
model = dict(genes=GENES[rp.G].tolist(), mirnas=[D["mirnas"][j] for j in mi_need], cpgs=[D["cpgs"][j] for j in cg_need],
             links_mi=links_mi, links_cg=links_cg, col_gene=col_gene.tolist(), col_ch=col_ch.tolist(),
             mu=[round(float(v), 6) for v in rp.mu], sd=[round(float(v), 6) for v in rp.sd],
             imp_e=[round(float(v), 5) for v in D["logE"][:, rp.G].mean(0)],
             imp_m=[round(float(v), 5) for v in logMI[:, mi_need].mean(0)],
             imp_c=[round(float(v), 5) for v in CGm[:, cg_need].mean(0)],
             xgb=dict(base=[float(b) for b in base], trees=trees), sgl=sgl, gl=glm)

def columns_from_raw(e_cnt, m_cnt, c_beta):
    """JS 와 같은 계산 (원자료 → 표준화 열). 입력은 model 의 genes/mirnas/cpgs 순서. NaN → 학습 평균."""
    le = np.where(np.isnan(e_cnt), model["imp_e"], np.log1p(np.nan_to_num(e_cnt)))
    lm = np.where(np.isnan(m_cnt), model["imp_m"], np.log1p(np.nan_to_num(m_cnt)))
    cb = np.where(np.isnan(c_beta), model["imp_c"], c_beta)
    u = np.array([lm[l].mean() if l else 0.0 for l in links_mi]); v = np.array([np.median(cb[l]) if l else 0.0 for l in links_cg])
    raw = np.stack([le, u, v])[col_ch, col_gene]
    return (raw - np.array(model["mu"])) / np.array(model["sd"])

# 파이프라인 일치 점검: 실제 환자 3명(저장하지 않음)으로 Rep.transform 과 비교 (반올림 전 값)
for i in [0, 100, 500]:
    xc = columns_from_raw(D["E"][i, rp.G], D["MI"][i, mi_need], CGm[i, cg_need])
    assert np.abs(xc - X[i]).max() < 1e-3, np.abs(xc - X[i]).max()
print("원자료 → 열 계산 일치")

# %% 5. 가상 환자
rng = np.random.default_rng(20261029)
SPEC = [("가상 A · LumA형", {0: 5}), ("가상 B · LumB형", {1: 5}), ("가상 C · HER2E형", {2: 5}), ("가상 D · Basal형", {3: 5}),
        ("가상 E · LumA/LumB 경계", {0: 3, 1: 3}), ("가상 F · HER2E/LumB 경계", {2: 3, 1: 3})]
virt = []
def sgl_prob(x, S=None):
    S = S or sgl
    z = np.array([sum(w * x[j] for j, w in S["w"][c]) + S["b"][c] for c in range(4)])
    p = 1 / (1 + np.exp(-z)); return p / p.sum()
def xgb_prob(x):
    m = xgb_margin(x[None])[0]; e = np.exp(m - m.max()); return e / e.sum()
for name, mix in SPEC:
    idx = np.concatenate([rng.choice(np.where(Y == c)[0], k, replace=False) for c, k in mix.items()])
    e = np.round(D["E"][idx][:, rp.G].mean(0), 2); m = np.round(D["MI"][idx][:, mi_need].mean(0), 2); cb = np.round(CGm[idx][:, cg_need].mean(0), 4)
    x = columns_from_raw(e, m, cb)
    virt.append(dict(name=name, e=e.tolist(), m=m.tolist(), c=cb.tolist(),
                     ref_xgb=[round(float(v), 6) for v in xgb_prob(x)], ref_sgl=[round(float(v), 6) for v in sgl_prob(x)], ref_gl=[round(float(v), 6) for v in sgl_prob(x, glm)]))
    print(name, "XGB", np.round(virt[-1]["ref_xgb"], 3), "SGL", np.round(virt[-1]["ref_sgl"], 3), "GL", np.round(virt[-1]["ref_gl"], 3))

meta = dict(n=int(len(Y)), class_n=np.bincount(Y).tolist(), classes=gx.CLASSES, n_genes_all=len(GENES),
            n_mirna=len(D["mirnas"]), n_cpg=len(D["cpgs"]), pairs=D["n_pairs"], built="2026-10-29",
            xgb_params="n_estimators 300, max_depth 4, learning_rate 0.1, subsample 0.8, colsample_bytree 0.5, 클래스 균형 가중",
            sgl_params=f"one-vs-rest 로지스틱, L1:그룹 = 0.5:0.5, 벌점 {LAM['SGL']} × α_max (외부 겹 선택값 중앙값)",
            gl_params=f"one-vs-rest 로지스틱, 그룹 벌점만, 벌점 {LAM['GL']} × α_max (외부 겹 선택값 중앙값)")
data = dict(meta=meta, models=models, contrasts_h=contrasts_h, contrasts_r7=contrasts_r7, contrasts_links=contrasts_links,
            assump=assump, genes=genes_tab, stab_outer=stab_outer, shap_vs=shap_vs, collin=collin, stab_sel=stab_sel,
            model=model, virtual=virt, gcmp=gcmp, stab_list=stab_list, shap_cmp=shap_cmp)
s = json.dumps(data, ensure_ascii=False, separators=(",", ":"))
assert "TCGA" not in s
(OUT / "data.json").write_text(s)
print("data.json", round(len(s) / 1e6, 2), "MB")
