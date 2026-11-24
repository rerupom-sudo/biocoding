# %% [markdown]
# # A1 · (Python 부록) 신경망 — GAIN-BRCA DNN 과 GAIN-L
#
# R 노트북에는 keras/TensorFlow 가 없어 신경망 학습은 Python(TensorFlow 2.18, CPU)으로 했다. 이 부록은 **학습 코드의 구조와 저장된 결과**를 정리한다. R 노트북(01·04)은 여기서 만든 OOF 예측 파일을 읽어 R 지표 함수로 다시 계산한다.
#
# | 모형 | 코드 | 결과 파일 | 쓰인 곳 |
# |---|---|---|---|
# | 공개 코드 그대로 (E0, 역사적 재현) | `prelim/03_ann.py code_faithful` | `e0_folds.csv` | 01 |
# | δ + DNN, 클래스 가중 (E4) | `prelim/03_ann.py` | `oof_predictions_ann.csv` | 01 |
# | DNN 논문 설정, 표현 4종 고정·중첩 | `compare/20261028_nested_cv/claude/run_dnn.py` | `oof_fixed.csv`, `oof_nested.csv` | 01·04·05·07 |
# | GAIN-L (학습형 조절 게이트) | `prelim/19_gainl.py` | `gainl/oof.csv` 등 | 이 부록 |
#
# 다시 학습하려면 아래 `RUN = True` 로 바꾼다(프로젝트 `.venv` 의 Python 이 필요하다. 8코어 CPU 에서 DNN 중첩 약 1시간, GAIN-L 약 12분).

# %%
# ==========================================================================
# 0. 환경 설정
# ==========================================================================
import json, pathlib, subprocess
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from sklearn.metrics import f1_score, accuracy_score, roc_auc_score
plt.style.use("ggplot")
ROOT = pathlib.Path.cwd().parent
PY = ROOT / "prelim" / "results" / "brca_prelim"
CMP = ROOT / "compare" / "20261028_nested_cv" / "claude"
FIG = pathlib.Path.cwd() / "output" / "figures"
CLASSES = ["LumA", "LumB", "HER2E", "Basal"]
RUN = False
if RUN:
    subprocess.run([str(ROOT / ".venv/bin/python"), str(CMP / "run_dnn.py")], check=True)
    subprocess.run([str(ROOT / ".venv/bin/python"), str(ROOT / "prelim/19_gainl.py")], check=True)

def pooled(oof):
    """반복마다 669명 OOF 로 macro-F1·정확도·AUROC 를 계산하고 3반복 평균."""
    P = [f"p_{c}" for c in CLASSES]
    out = []
    for r, g in oof.groupby("repeat"):
        pr = g[P].values / g[P].values.sum(1, keepdims=True)
        out.append(dict(f1_macro=f1_score(g.y_true, pr.argmax(1), average="macro"), accuracy=accuracy_score(g.y_true, pr.argmax(1)),
                        auroc=roc_auc_score(g.y_true, pr, multi_class="ovr", average="macro")))
    return pd.DataFrame(out).mean()

# %% [markdown]
# ## 1. GAIN-BRCA 의 DNN
#
# 구조는 논문·공개 코드와 같다.
#
# ```python
# model = keras.Sequential([
#     keras.Input((n_features,)),
#     keras.layers.Dense(300, activation="relu"),
#     keras.layers.Dense(100, activation="relu"),
#     keras.layers.Dense(25, activation="relu"),
#     keras.layers.Dense(4, activation="softmax"),
# ])
# model.compile(optimizer="adam", loss="sparse_categorical_crossentropy")
# # 논문 설정: 클래스 가중 없음, 고정 epoch. 클래스 가중판(E4)은 class_weight="balanced" 에 해당하는 가중을 준다.
# ```
#
# - **공개 코드 그대로(E0)**: 전체 자료로 MinMax 척도를 맞춘 뒤 10겹 × 5반복. 시험 겹 정보가 척도에 들어가는 누수가 있어 비교에 쓰지 않는다.
# - **같은 조건 재평가**: 공통 분할 5겹 × 3반복, 표준화는 훈련 겹 안에서. TensorFlow 의 간헐적 Adam 오류는 `clear_session()`, `jit_compile=False`, 실패 시 3회 재시도로 막았다.

# %%
# ==========================================================================
# 1-1. 결과 요약
# ==========================================================================
e0 = pd.read_csv(PY / "e0_folds.csv")
fx = pd.read_csv(CMP / "oof_fixed.csv")
ann = pd.read_csv(PY / "oof_predictions_ann.csv")
rows = [dict(setting="공개 코드 그대로 (E0, 50겹)", f1_macro=np.nan, accuracy=e0.accuracy.mean(), auroc=np.nan)]
rows.append(dict(setting="delta + DNN, 클래스 가중 (E4)", **pooled(ann[(ann.rep == "delta") & (ann.model == "ANN")])))
for rep in ["delta", "mrna", "concat", "channels"]:
    rows.append(dict(setting=f"DNN 논문 설정 · {rep}", **pooled(fx[(fx.representation == rep) & (fx.classifier == "DNN")])))
summary = pd.DataFrame(rows).round(3)
summary

# %%
# ==========================================================================
# 1-2. DNN 중첩 교차검증에서 고른 표현
# ==========================================================================
sel = pd.read_csv(CMP / "nested_selection.csv")
sel[sel.classifier == "DNN"].representation.value_counts().rename("15겹 중 선택 횟수").to_frame()

# %% [markdown]
# ## 2. GAIN-L — 학습형 조절 게이트 (시제품)
#
# GAIN-BRCA 의 고정 공식 대신, 유전자마다 z = e + h(e, u, v) 로 발현을 보정하는 작은 신경망 h 를 **모든 유전자가 공유**하게 해 데이터에서 배우게 했다. 그 위에 L1·L2 벌점 선형 분류층.
#
# ```python
# x = keras.Input((n_genes, 3))                            # 채널: e = log(1+E), u, v (훈련 겹 표준화)
# e = keras.layers.Lambda(lambda t: t[..., 0])(x)
# h = keras.layers.Dense(8, activation="tanh")(x)          # 유전자마다 같은 가중치
# h = keras.layers.Dense(1)(h)
# z = keras.layers.Add()([e, keras.layers.Reshape((n_genes,))(h)])
# z = keras.layers.Dropout(0.3)(z)
# out = keras.layers.Dense(4, activation="softmax", kernel_regularizer=keras.regularizers.L1L2(1e-4, 1e-3))(z)
# ```
#
# 변형: 실제 연결 · 섞은 연결(u, v 의 조절자 대응을 섞음) · 게이트 없음(같은 분류층에 발현만).

# %%
# ==========================================================================
# 2-1. 성능
# ==========================================================================
gl = pd.read_csv(PY / "gainl" / "oof.csv")
gtab = pd.DataFrame({m: pooled(g) for m, g in gl.groupby("model")}).T.round(3)
gtab.index = gtab.index.map({"gainl": "GAIN-L 실제 연결", "gainl_shuffled": "GAIN-L 섞은 연결", "linear_expr": "게이트 없음 (발현만)"})
gtab

# %%
# ==========================================================================
# 2-2. 게이트가 배운 방향: e = 0 에서 h 의 u·v 기울기 (논문 δ 는 둘 다 음으로 고정)
# ==========================================================================
gs = pd.read_csv(PY / "gainl" / "gate_surface.csv")
sl = []
for (m, k), d in gs[gs.e == 0].groupby(["model", "split"]):
    X = np.c_[np.ones(len(d)), d.u, d.v]
    b = np.linalg.lstsq(X, d.h, rcond=None)[0]
    sl.append(dict(model=m, split=k, slope_u=b[1], slope_v=b[2]))
sl = pd.DataFrame(sl)
out = sl.groupby("model").agg(slope_u_mean=("slope_u", "mean"), slope_u_neg=("slope_u", lambda x: (x < 0).mean()),
                              slope_v_mean=("slope_v", "mean"), slope_v_neg=("slope_v", lambda x: (x < 0).mean())).round(3)
out

# %%
# ==========================================================================
# 2-3. 그림: 겹별 기울기
# ==========================================================================
fig, ax = plt.subplots(1, 2, figsize=(9, 3.4))
for a, col, lab in [(ax[0], "slope_u", "miRNA channel (u)"), (ax[1], "slope_v", "CpG channel (v)")]:
    for i, (m, d) in enumerate(sl.groupby("model")):
        a.scatter(np.full(len(d), i) + np.random.default_rng(0).uniform(-0.1, 0.1, len(d)), d[col], s=18, alpha=0.7)
    a.axhline(0, color="black", lw=0.8, ls="--")
    a.set_xticks(range(sl.model.nunique()), ["GAIN-L", "GAIN-L shuffled"])
    a.set_title(f"Learned gate slope: {lab}", fontsize=10)
plt.tight_layout()
plt.savefig(FIG / "A1_gainl_slopes.png", dpi=150)
plt.show()

# %% [markdown]
# ## 정리
# - GAIN-BRCA(δ + DNN, 논문 설정)는 같은 조건에서 macro-F1 0.785, 정확도 0.833. 같은 DNN 에 mRNA 만 넣어도 비슷하고, R7 채널을 넣으면 오른다.
# - GAIN-L 은 GAIN-BRCA 보다 높고 게이트 없는 같은 분류층보다도 높지만, 조절 짝을 섞은 대조와 차이가 없다. 학습된 게이트의 방향도 겹마다 달라(음수 비율 약 절반), "조절자가 많으면 발현을 줄인다"는 일관된 규칙을 배우지 못했다.
# - 그래서 최종 구도에서는 GAIN-L 을 쓰지 않고, 예측은 XGBoost, 해석은 sparse group lasso 로 정했다(05~07).
