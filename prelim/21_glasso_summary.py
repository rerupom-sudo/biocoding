# %% 21_glasso_summary.py — R7 확장 결과 정리: SGL·GL·EN, GAIN-L, XGB(+SHAP), 안정성 선택
# 출력(glasso/summary_*.csv)과 화면 요약. 성능은 반복마다 669명 OOF 로 계산 후 3반복 평균 ± SD.
import os, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr
sys.path.insert(0, os.path.dirname(__file__))
import gainx as gx

R = gx.ROOT / "prelim/results/brca_prelim"; G, L = R / "glasso", R / "gainl"
P = [f"p_{c}" for c in gx.CLASSES]
PAM50 = set(open(gx.ROOT / "prelim/08_pam50_ceiling.py").read().split('"""')[1].split())
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)

# %% 1. 성능
o1 = pd.read_csv(G / "oof.csv"); o1["key"] = o1.model + "|" + o1.rep
o2 = pd.read_csv(L / "oof.csv"); o2["key"] = o2.model + "|R7"
o3 = pd.read_csv(G / "oof_xgb.csv"); o3["key"] = "XGB|channels"
oof = pd.concat([o1, o2, o3], ignore_index=True)
pid = np.sort(oof.patient.unique())
y = oof[oof.key == oof.key.iloc[0]].drop_duplicates("patient").set_index("patient").loc[pid].y_true.values.astype(int)
PROB = {(k, r): g.set_index("patient").loc[pid, P].values for (k, r), g in oof.groupby(["key", "repeat"])}
per = pd.DataFrame([dict(key=k, repeat=r, **gx.full_metrics(y, Pr)) for (k, r), Pr in PROB.items()])
MET = ["f1_macro", "accuracy", "mcc", "auroc_macro", "auprc_macro", "auprc_HER2E", "log_loss", "brier", "ece", "f1_HER2E"]
perf = per.groupby("key")[MET].agg(["mean", "std"]); perf.columns = [f"{a}_{b}" for a, b in perf.columns]
perf = perf.sort_values("f1_macro_mean", ascending=False).reset_index()
perf.to_csv(G / "summary_performance.csv", index=False)
per.to_csv(G / "summary_performance_repeat.csv", index=False)
print(perf[["key"] + [f"{m}_mean" for m in MET] + ["f1_macro_std"]].round(3).to_string(index=False))

# %% 2. 대조 (환자 단위 층화 짝지은 bootstrap, Holm)
pred = lambda k: {r: [PROB[(k, r)].argmax(1)] for r in range(3)}
C = [("SGL|channels", "SGL|channels_shuffled"), ("GL|channels", "GL|channels_shuffled"), ("EN|channels", "EN|channels_shuffled"),
     ("gainl|R7", "gainl_shuffled|R7"), ("gainl|R7", "linear_expr|R7"), ("SGL|channels", "EN|channels"),
     ("SGL|channels", "GL|channels"), ("SGL|channels", "XGB|channels"), ("gainl|R7", "SGL|channels")]
con = pd.DataFrame([dict(a=a, b=b, **dict(zip(["diff", "lo", "hi", "p"], gx.bootstrap_contrast(y, pred(a), pred(b), n=2000))))
                    for a, b in C])
con["p_holm"] = gx.holm(con.p.values)
con.to_csv(G / "summary_contrasts.csv", index=False)
print("\n대조 (macro-F1 차이)\n", con.round(4).to_string(index=False))

# %% 3. SGL 계수 해석 (외부 15겹 적합)
coef = pd.read_csv(G / "coef.csv"); sel = pd.read_csv(G / "selection.csv")
print("\n선택된 벌점·비영 계수 수\n", sel.groupby(["model", "rep"]).agg(best_med=("best", "median"), nnz=("n_nonzero", "median"),
                                                              nfeat=("n_features", "median")).to_string())
ch_share = (coef.groupby(["model", "rep", "split", "channel"]).size().unstack(fill_value=0)
            .pipe(lambda d: d.div(d.sum(1), axis=0)).groupby(["model", "rep"]).mean())
ch_share.rename_axis(columns=None).reset_index().to_csv(G / "summary_channel_share.csv", index=False)
print("\n비영 계수의 채널 몫\n", ch_share.round(3).to_string())

s = coef[(coef.model == "SGL") & (coef.rep == "channels")]
gsel = s.groupby(["cls", "gene", "split"]).coef.apply(lambda c: np.sqrt((c ** 2).sum())).reset_index(name="norm")
freq = gsel.groupby(["cls", "gene"]).agg(freq=("split", "nunique"), norm=("norm", "mean")).reset_index()
chm = s.pivot_table(index=["cls", "gene"], columns="channel", values="coef", aggfunc=lambda c: c.sum() / 15).fillna(0)
chf = s.pivot_table(index=["cls", "gene"], columns="channel", values="coef", aggfunc="count").fillna(0)
sgn = s.groupby(["cls", "gene", "channel"]).coef.apply(lambda c: abs(np.sign(c).mean())).unstack().fillna(np.nan)
tab = freq.set_index(["cls", "gene"]).join(chm.add_prefix("b_")).join(chf.add_prefix("n_")).join(sgn.add_prefix("signcons_")).reset_index()
tab["pam50"] = tab.gene.isin(PAM50)
tab = tab.sort_values(["cls", "freq", "norm"], ascending=[True, False, False])
tab.to_csv(G / "summary_sgl_genes.csv", index=False)
for c in gx.CLASSES:
    print(f"\n[{c}] 15겹 중 선택 빈도 상위 12 (b_ = 표준화 1SD 당 log-odds, 15겹 평균·미선택 0)")
    print(tab[tab.cls == c].head(12)[["gene", "freq", "norm", "b_expression", "b_miRNA", "b_CpG", "n_miRNA", "n_CpG", "pam50"]]
          .round(3).to_string(index=False))

# 겹 간 선택 유전자 Jaccard, 안정 집합(≥ 12/15), PAM50 회수
def jacc(sets):
    return np.mean([len(a & b) / len(a | b) for i, a in enumerate(sets) for b in sets[i + 1:] if a | b])
stab = []
for (m, rep), d in coef.groupby(["model", "rep"]):
    sets = [set(g.gene) for _, g in d.groupby("split")]
    f = d.groupby("gene").split.nunique()
    stab.append(dict(model=m, rep=rep, genes_per_fit=np.mean([len(x) for x in sets]), jaccard=jacc(sets),
                     stable_ge12=(f >= 12).sum(), pam50_in_stable=len(set(f[f >= 12].index) & PAM50)))
stab = pd.DataFrame(stab); stab.to_csv(G / "summary_stability_outer.csv", index=False)
print("\n외부 겹 간 안정성 (유전자, 아형 무관)\n", stab.round(3).to_string(index=False))

# %% 4. XGBoost TreeSHAP 와 비교 (아형별 상위 K 유전자)
if (G / "shap_gene_importance.csv").exists():
    sh = pd.read_csv(G / "shap_gene_importance.csv")
    rows = []
    for c in gx.CLASSES:
        top_sh = [set(g.nlargest(50, "importance").gene) for _, g in sh[sh.cls == c].groupby("split")]
        top_sg = [set(g.nlargest(50, "norm").gene) for _, g in gsel[gsel.cls == c].groupby("split")]
        msh = sh[sh.cls == c].groupby("gene").importance.sum() / 15
        f = freq[freq.cls == c].set_index("gene").freq.reindex(msh.index).fillna(0)
        top_sh_all, top_sg_all = set(msh.nlargest(50).index), set(freq[freq.cls == c].nlargest(50, ["freq", "norm"]).gene)
        rows.append(dict(cls=c, jacc_top50_SHAP=jacc(top_sh), jacc_top50_SGL=jacc(top_sg),
                         overlap_top50=len(top_sh_all & top_sg_all), spearman_shap_vs_sglfreq=spearmanr(msh, f)[0],
                         pam50_top50_SHAP=len(top_sh_all & PAM50), pam50_top50_SGL=len(top_sg_all & PAM50)))
    cmp_ = pd.DataFrame(rows); cmp_.to_csv(G / "summary_shap_vs_sgl.csv", index=False)
    print("\nSHAP vs SGL (상위 50 유전자)\n", cmp_.round(3).to_string(index=False))
    w = sh.assign(w=sh.importance)
    shs = {ch: (w[f"share_{ch}"] * w.w).sum() / w.w.sum() for ch in ["expression", "miRNA", "CpG"]}
    print("SHAP 중요도의 채널 몫:", {k: round(v, 3) for k, v in shs.items()})

# %% 5. 안정성 선택 (전체 자료 부표본 100회)
if (G / "stability.csv").exists():
    st = pd.read_csv(G / "stability.csv")
    out = []
    for thr in [0.6, 0.8]:
        for rep, d in st.groupby("rep"):
            k = d[d.pi >= thr]
            out.append(dict(rep=rep, thr=thr, n_features=len(k), n_genes=k.gene.nunique(),
                            **{f"n_{ch}": (k.channel == ch).sum() for ch in ["expression", "miRNA", "CpG"]},
                            pam50=len(set(k.gene) & PAM50), sign_consistent=(np.maximum(k.sign_pos, 1 - k.sign_pos) >= .95).mean()))
    out = pd.DataFrame(out); out.to_csv(G / "summary_stability_selection.csv", index=False)
    print("\n안정성 선택 (π ≥ 임계값)\n", out.round(3).to_string(index=False))

# %% 6. GAIN-L 게이트
if (L / "gate_surface.csv").exists():
    gs = pd.read_csv(L / "gate_surface.csv")
    fl = pd.read_csv(L / "fit_log.csv")
    print("\nGAIN-L 학습 기록 (평균)\n", fl.groupby("model")[["epochs", "best_val_loss", "test_macroF1"]].mean().round(3).to_string())
    sl = []
    for (m, k, e), d in gs.groupby(["model", "split", "e"]):
        X = np.c_[np.ones(len(d)), d.u, d.v]; b = np.linalg.lstsq(X, d.h, rcond=None)[0]
        sl.append(dict(model=m, split=k, e=e, slope_u=b[1], slope_v=b[2], range_h=d.h.max() - d.h.min()))
    sl = pd.DataFrame(sl); sl.to_csv(L / "summary_gate_slopes.csv", index=False)
    print("\n게이트 h 의 기울기 (e = 0, 15겹 평균 ± SD; 논문 δ 는 u·v 모두 음의 방향으로 고정)\n",
          sl[sl.e == 0].groupby("model")[["slope_u", "slope_v", "range_h"]].agg(["mean", "std", lambda x: (x < 0).mean()]).round(3).to_string())

# %% 7. 채널 열의 유전자 간 공선성 (전체 자료 분산 상위 5,000 유전자, 해석 단서)
Dd = gx.load(gx.ROOT / "data/brca"); PRE = gx.precompute(Dd, [1])
Gi = gx.top_var(Dd["logE"], np.arange(len(Dd["y"])), 5000); col = []
for name, M in [("expression", Dd["logE"]), ("miRNA", PRE["U"]), ("CpG", PRE["V"])]:
    X = M[:, Gi]; X = X[:, X.std(0) > 1e-12]; Z = (X - X.mean(0)) / X.std(0)
    Cm = np.abs(Z.T @ Z / len(Z)); np.fill_diagonal(Cm, 0); mx = Cm.max(1)
    col.append(dict(channel=name, n_cols=X.shape[1], median_max_r=np.median(mx), frac_r90=(mx > .9).mean(), frac_r99=(mx > .99).mean()))
col = pd.DataFrame(col); col.to_csv(G / "summary_channel_collinearity.csv", index=False)
print("\n채널 열의 유전자 간 최대 |r|\n", col.round(3).to_string(index=False))
