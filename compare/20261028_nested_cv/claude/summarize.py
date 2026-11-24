# %% summarize.py — claude/parts/*.csv 를 브리프 요구 형식으로 묶는다
import sys, pathlib
import numpy as np, pandas as pd
HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "prelim"))
import gainx as gx
P = [f"p_{c}" for c in gx.CLASSES]
BRIEF = ["LR_paper", "Ridge", "ElasticNet", "RF", "XGBoost", "DNN"]

oof = pd.concat([pd.read_csv(f) for f in sorted((HERE / "parts").glob("oof_*.csv"))], ignore_index=True)
sel = pd.concat([pd.read_csv(f) for f in sorted((HERE / "parts").glob("selection_*.csv"))], ignore_index=True)
pid = np.sort(oof.patient.unique())

rows = []
for (des, rep, clf, r), g in oof.groupby(["design", "representation", "classifier", "repeat"]):
    g = g.set_index("patient").loc[pid]
    assert len(g) == 669
    rows.append(dict(design=des, representation=rep, classifier=clf, repeat=r,
                     **gx.full_metrics(g.y_true.values.astype(int), g[P].values)))
res = pd.DataFrame(rows)
fixed = res[res.design == "fixed"].drop(columns="design")
nested = res[res.design == "nested"].drop(columns=["design", "representation"])
fixed.to_csv(HERE / "results_fixed_all.csv", index=False)
nested.to_csv(HERE / "results_nested_all.csv", index=False)
fixed[fixed.classifier.isin(BRIEF)].to_csv(HERE / "results_fixed.csv", index=False)
nested[nested.classifier.isin(BRIEF)].to_csv(HERE / "results_nested.csv", index=False)
oof[oof.design == "fixed"].drop(columns="design").to_csv(HERE / "oof_fixed.csv", index=False)
oof[oof.design == "nested"].drop(columns="design").to_csv(HERE / "oof_nested.csv", index=False)
ns = sel[sel.design == "nested"][["classifier", "outer_split", "repeat", "fold", "representation", "hyperparameter"]]
ns.sort_values(["classifier", "outer_split"]).to_csv(HERE / "nested_selection.csv", index=False)

M = [c for c in res.columns if c not in ("design", "representation", "classifier", "repeat")]
fa = fixed.groupby(["classifier", "representation"])[M].agg(["mean", "std"])
fa.columns = [f"{a}_{b}" for a, b in fa.columns]; fa = fa.reset_index()
nb = nested.groupby("classifier")[M].agg(["mean", "std"])
nb.columns = [f"{a}_{b}" for a, b in nb.columns]; nb = nb.reset_index()
cnt = ns.groupby(["classifier", "representation"]).size().unstack(fill_value=0)
fa.to_csv(HERE / "summary_fixed.csv", index=False); nb.to_csv(HERE / "summary_nested.csv", index=False)

fmt = lambda m, s: f"{m:.3f} ± {s:.3f}"
lines = ["# Claude 구현 요약 (공통 브리프)", "", "## 설계 A — 표현 고정 (macro-F1 / macro AUROC / macro AUPRC, 3반복 평균 ± SD)", "",
         "| 분류기 | 표현 | macro-F1 | AUROC | AUPRC |", "|---|---|---|---|---|"]
for _, x in fa[fa.classifier.isin(BRIEF)].iterrows():
    lines.append(f"| {x.classifier} | {x.representation} | {fmt(x.f1_macro_mean, x.f1_macro_std)} | "
                 f"{fmt(x.auroc_macro_mean, x.auroc_macro_std)} | {fmt(x.auprc_macro_mean, x.auprc_macro_std)} |")
lines += ["", "## 설계 B — 중첩 교차검증 (표현·하이퍼파라미터를 내부 3겹에서 선택)", "",
          "| 분류기 | macro-F1 | 정확도 | MCC | AUROC | AUPRC | HER2 AUPRC | log loss | Brier | ECE | 선택된 표현 (15겹) |",
          "|---|---|---|---|---|---|---|---|---|---|---|"]
for _, x in nb.sort_values("f1_macro_mean", ascending=False).iterrows():
    c = cnt.loc[x.classifier] if x.classifier in cnt.index else {}
    pick = ", ".join(f"{k} {v}" for k, v in c.items() if v)
    lines.append(f"| {x.classifier} | {fmt(x.f1_macro_mean, x.f1_macro_std)} | {x.accuracy_mean:.3f} | {x.mcc_mean:.3f} | "
                 f"{x.auroc_macro_mean:.3f} | {x.auprc_macro_mean:.3f} | {x.auprc_HER2E_mean:.3f} | {x.log_loss_mean:.3f} | "
                 f"{x.brier_mean:.3f} | {x.ece_mean:.3f} | {pick} |")
(HERE / "summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
print("\n".join(lines))
