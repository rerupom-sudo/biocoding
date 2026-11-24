# %% 19_gainl.py — GAIN-L 시제품: 학습형 조절 게이트 (R7 채널 → 공유 게이트 → 희소 선형 분류층)
# 유전자 g, 환자 i:  z_ig = e_ig + h(e_ig, u_ig, v_ig),  h = 모든 유전자에 공유되는 작은 MLP (3 → 8 tanh → 1)
#   e = log(1+발현), u = 연결 miRNA log 평균, v = 연결 CpG 중앙값 (훈련 겹 표준화, 조절자 없으면 0)
#   GAIN-BRCA 의 δ 는 log 공간에서 h 를 식으로 고정한 특수한 경우 → GAIN-L 은 h 를 데이터에서 학습
# 분류층: z (유전자 5,000개) → Dense(4, softmax), L1·L2 벌점 → 유전자·아형별 가중치로 해석
# 변형: gainl(실제 조절 관계) · gainl_shuffled(조절자–프로필 대응을 섞은 u, v) · linear_expr(게이트 없음, 같은 분류층)
# 외부 5겹 × 3반복(공통 분할), 각 외부 훈련 집합의 15%를 조기 종료용 검증으로 사용.
import os
os.environ["TF_CPP_MIN_LOG_LEVEL"] = "2"
import sys, time, json
import numpy as np, pandas as pd
import tensorflow as tf
from tensorflow import keras
from sklearn.model_selection import train_test_split
from sklearn.utils.class_weight import compute_class_weight
tf.config.threading.set_intra_op_parallelism_threads(2); tf.config.threading.set_inter_op_parallelism_threads(1)
sys.path.insert(0, os.path.dirname(__file__))
import gainx as gx

TOP = 5000
OUT = gx.ROOT / "prelim/results/brca_prelim/gainl"
D = gx.load(gx.ROOT / "data/brca"); PRE = gx.precompute(D, [1]); Y = D["y"]; GENES = np.array(D["genes"])
pidx = {p: i for i, p in enumerate(D["pid"])}
spl = pd.read_csv(gx.ROOT / "compare/20261028_nested_cv/splits_outer.csv")
SPLITS = [(r, f, np.setdiff1d(np.arange(len(Y)), np.sort(g.patient.map(pidx).values)), np.sort(g.patient.map(pidx).values))
          for (r, f), g in spl.groupby(["repeat", "fold"])]


def tensor(variant, tr, idx_list):
    """훈련 행으로 유전자 선택·표준화 → (n, G, 3) 텐서들."""
    G = gx.top_var(D["logE"], tr, TOP)
    U, V = (PRE["U_s"], PRE["V_s"]) if variant == "gainl_shuffled" else (PRE["U"], PRE["V"])
    mats = [D["logE"][:, G], U[:, G], V[:, G]]
    out = []
    for idx in idx_list:
        chans = []
        for M in mats:
            mu, sd = M[tr].mean(0), M[tr].std(0)
            Z = np.where(sd > 1e-12, (M[idx] - mu) / np.where(sd > 1e-12, sd, 1), 0.0)
            chans.append(Z)
        out.append(np.stack(chans, -1).astype("float32"))
    return out, G


def build(n_genes, gate=True, seed=0, l1=1e-4, l2=1e-3):
    keras.backend.clear_session(); tf.keras.utils.set_random_seed(seed)
    x = keras.Input((n_genes, 3))
    e = keras.layers.Lambda(lambda t: t[..., 0])(x)
    if gate:
        h = keras.layers.Dense(8, activation="tanh", name="gate_hidden")(x)       # 유전자마다 같은 가중치(마지막 축에 적용)
        h = keras.layers.Dense(1, name="gate_out")(h)
        z = keras.layers.Add()([e, keras.layers.Reshape((n_genes,))(h)])
    else:
        z = e
    z = keras.layers.Dropout(0.3)(z)
    out = keras.layers.Dense(4, activation="softmax", name="head",
                             kernel_regularizer=keras.regularizers.L1L2(l1=l1, l2=l2))(z)
    m = keras.Model(x, out)
    m.compile(optimizer=keras.optimizers.Adam(1e-3), loss="sparse_categorical_crossentropy", jit_compile=False)
    return m


def gate_surface(m):
    """학습된 게이트 h 를 e = 0 에서 u, v ∈ [−2, 2] 격자로 평가 (유전자 하나짜리 입력으로 근사)."""
    W1, b1 = m.get_layer("gate_hidden").get_weights(); W2, b2 = m.get_layer("gate_out").get_weights()
    grid = np.linspace(-2, 2, 9)
    rows = []
    for e0 in [-1.0, 0.0, 1.0]:
        for u in grid:
            for v in grid:
                hval = (np.tanh(np.array([e0, u, v]) @ W1 + b1) @ W2 + b2).item()
                rows.append(dict(e=e0, u=u, v=v, h=hval))
    return rows


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    variants = sys.argv[1:] or ["gainl", "gainl_shuffled", "linear_expr"]
    oofs, logs, heads, gates, t0 = [], [], [], [], time.time()
    for k, (r, f, tr, te) in enumerate(SPLITS):
        a, val = train_test_split(tr, test_size=0.15, stratify=Y[tr], random_state=500 + k)
        for variant in variants:
            (Xa, Xv, Xte), G = tensor(variant, a, [a, val, te])
            cw = dict(enumerate(compute_class_weight("balanced", classes=np.arange(4), y=Y[a])))
            m = build(len(G), gate=(variant != "linear_expr"), seed=100 + k)
            es = keras.callbacks.EarlyStopping(monitor="val_loss", patience=20, restore_best_weights=True)
            h = m.fit(Xa, Y[a], validation_data=(Xv, Y[val]), epochs=300, batch_size=32, verbose=0,
                      class_weight=cw, callbacks=[es])
            P = m.predict(Xte, verbose=0)
            oofs += [dict(patient=D["pid"][i], repeat=r, fold=f, model=variant, y_true=int(Y[i]),
                          **{f"p_{c}": P[j, n] for n, c in enumerate(gx.CLASSES)}) for j, i in enumerate(te)]
            Wh = m.get_layer("head").get_weights()[0]                       # (유전자, 4)
            top = np.argsort(-np.abs(Wh).max(1))[:200]
            heads += [dict(model=variant, split=k, gene=GENES[G[g]], cls=gx.CLASSES[c], weight=float(Wh[g, c]))
                      for g in top for c in range(4)]
            if variant != "linear_expr":
                gates += [dict(model=variant, split=k, **row) for row in gate_surface(m)]
            logs.append(dict(model=variant, split=k, epochs=len(h.history["loss"]),
                             best_val_loss=float(min(h.history["val_loss"])),
                             test_macroF1=float(gx.macro_f1(Y[te], P.argmax(1))[0])))
            print(f"split {k} {variant:15s} F1 {logs[-1]['test_macroF1']:.3f} epochs {logs[-1]['epochs']} "
                  f"경과 {(time.time() - t0) / 60:.1f}분", flush=True)
    pd.DataFrame(oofs).to_csv(OUT / "oof.csv", index=False)
    pd.DataFrame(logs).to_csv(OUT / "fit_log.csv", index=False)
    pd.DataFrame(heads).to_csv(OUT / "head_weights_top200.csv", index=False)
    pd.DataFrame(gates).to_csv(OUT / "gate_surface.csv", index=False)
    print("완료", round((time.time() - t0) / 60, 1), "분")
