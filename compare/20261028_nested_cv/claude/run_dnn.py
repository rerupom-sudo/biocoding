# %% run_dnn.py — 공통 브리프 DNN(300-100-25, 클래스 가중 없음, 훈련 행 MinMax) 설계 A·B. 순차 실행(TensorFlow).
# 설계 B 의 DNN 은 튜닝 격자가 없으므로 내부 3겹으로 표현만 고른다.
import os
os.environ["TF_CPP_MIN_LOG_LEVEL"] = "2"
import sys, time, pathlib
import numpy as np, pandas as pd
import tensorflow as tf
from tensorflow import keras
from sklearn.preprocessing import MinMaxScaler
from sklearn.model_selection import StratifiedKFold
tf.config.threading.set_intra_op_parallelism_threads(2); tf.config.threading.set_inter_op_parallelism_threads(1)
HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "prelim"))
import gainx as gx
REPS = ["mrna", "concat", "delta", "channels"]
D = gx.load(ROOT / "data/brca"); PRE = gx.precompute(D, [1]); Y = D["y"]
pid_index = {p: i for i, p in enumerate(D["pid"])}
spl = pd.read_csv(HERE.parent / "splits_outer.csv")
SPLITS = [(r, k, np.setdiff1d(np.arange(len(Y)), np.sort(g.patient.map(pid_index).values)), np.sort(g.patient.map(pid_index).values))
          for (r, k), g in spl.groupby(["repeat", "fold"])]
RETRY = []


def dnn_fit_predict(Xtr, ytr, Xte, seed):
    sc = MinMaxScaler().fit(Xtr); Xtr, Xte = sc.transform(Xtr), np.clip(sc.transform(Xte), 0, 1)
    for attempt in range(3):
        keras.backend.clear_session(); tf.keras.utils.set_random_seed(seed + 100000 * attempt)
        m = keras.Sequential([keras.Input((Xtr.shape[1],)), keras.layers.Dense(300, activation="relu"),
                              keras.layers.Dense(100, activation="relu"), keras.layers.Dense(25, activation="relu"),
                              keras.layers.Dense(4, activation="softmax")])
        m.compile(optimizer="adam", loss="sparse_categorical_crossentropy", jit_compile=False)
        try:
            m.fit(Xtr, ytr, epochs=20, batch_size=10, verbose=0)
            if attempt: RETRY.append(seed)
            return m.predict(Xte, verbose=0)
        except Exception as e:
            if "Incompatible shapes" not in str(e) or attempt == 2:
                raise


def rep_xy(r, a, b):
    rp = gx.Rep(r, D, PRE).fit(a)
    return rp.transform(a), rp.transform(b)


rows, sels, t0 = [], [], time.time()
for k, (r_i, f_i, tr, te) in enumerate(SPLITS):
    for rep in REPS:                                                    # 설계 A
        Xtr, Xte = rep_xy(rep, tr, te)
        P = dnn_fit_predict(Xtr, Y[tr], Xte, seed=10 * k + REPS.index(rep))
        rows += [["fixed", D["pid"][j], r_i, f_i, rep, "DNN", int(Y[j]), *P[n]] for n, j in enumerate(te)]
    sc = {r: [] for r in REPS}                                          # 설계 B: 내부 3겹으로 표현 선택
    for itr, iva in StratifiedKFold(3, shuffle=True, random_state=1000 + k).split(tr, Y[tr]):
        a, b = tr[itr], tr[iva]
        for rep in REPS:
            Xa, Xb = rep_xy(rep, a, b)
            sc[rep].append(gx.macro_f1(Y[b], dnn_fit_predict(Xa, Y[a], Xb, seed=5000 + 10 * k + REPS.index(rep)).argmax(1))[0])
    best = max(REPS, key=lambda r: (round(np.mean(sc[r]), 10), -REPS.index(r)))
    Xtr, Xte = rep_xy(best, tr, te)
    P = dnn_fit_predict(Xtr, Y[tr], Xte, seed=9000 + k)
    rows += [["nested", D["pid"][j], r_i, f_i, "nested", "DNN", int(Y[j]), *P[n]] for n, j in enumerate(te)]
    sels.append(dict(design="nested", classifier="DNN", outer_split=k, repeat=r_i, fold=f_i, representation=best,
                     hyperparameter="{}", converged=True, inner_noconv=0, seconds=None,
                     **{f"inner_f1_{r}": round(np.mean(v), 4) for r, v in sc.items()}))
    print(f"split {k + 1}/15 선택 {best} 경과 {(time.time() - t0) / 60:.1f}분", flush=True)
(HERE / "parts").mkdir(exist_ok=True)
cols = ["design", "patient", "repeat", "fold", "representation", "classifier", "y_true"] + [f"p_{c}" for c in gx.CLASSES]
pd.DataFrame(rows, columns=cols).to_csv(HERE / "parts/oof_DNN.csv", index=False)
pd.DataFrame(sels).to_csv(HERE / "parts/selection_DNN.csv", index=False)
print("retries", RETRY, "완료", round((time.time() - t0) / 60, 1), "분", flush=True)
