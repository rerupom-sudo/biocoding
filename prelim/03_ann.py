# %% 03_ann.py — E0 공개 코드 재현 기준점 + E4 원 구조 ANN (TensorFlow)
# 사용: .venv/bin/python prelim/03_ann.py prelim/config_brca.yaml
# E0: 공개 코드 동작(정확한 이름 일치, 누적 변수 이월, 재귀 평균, IS 미사용, 전체 MinMax, 10겹)을 따른 δ 로 원 ANN.
#     공개 함수는 유전자마다 DataFrame 을 이어 붙여 2만 4천 유전자에서 매우 느리므로, 같은 동작을 순차 numpy 로 재현하고
#     처음 300개 유전자에서 원 함수와 값이 같은지 먼저 확인한다.
# E4: 설계서 프로토콜(5×3 외부 CV, 훈련 겹 적합, 클래스 가중)에서 R1·R4·R5 × 원 구조 ANN.
import os, sys, io, json, time, contextlib, math
import numpy as np, pandas as pd, yaml
sys.path.insert(0, os.path.dirname(__file__))
import gainx as gx

cfg = yaml.safe_load(open(sys.argv[1]))
OUT = gx.ROOT / "prelim/results" / cfg["run_id"]
OUT.mkdir(parents=True, exist_ok=True)
DD = gx.ROOT / cfg["data_dir"]


# %% 공개 코드 δ 동작 재현
def code_faithful(expr, reg, inter, col):
    """공개 코드 int_Delta1/int_Delta2 의 동작을 그대로 따른다 (유전자 순서대로, 누적 변수 df 이월)."""
    f = lambda x: 1 / math.e ** (1.5 * np.log2(x + 1))
    groups = inter.groupby(level=0, sort=False)[col].apply(list).to_dict()
    reg_set = set(reg.index)
    out = np.empty(expr.shape)
    df = None
    for gi, g in enumerate(expr.index):
        m = expr.values[gi]
        if g in groups:
            for r in groups[g]:
                if r in reg_set:
                    term = f(reg.loc[r].values) * m
                    df = term if df is None else (df + term) / 2      # concat 후 mean(axis=1)
                # 맞는 조절자가 없으면 df 는 직전 유전자의 값 그대로
        else:
            df = m
        out[gi] = df
    return out


def check_faithful(mrna, mirna, meth, i1, i2, n=300):
    sys.path.insert(0, str(gx.ROOT / "GAIN-BRCA-main/GAIN_BRCA"))
    from GAIN_BRCA_modules import delta_integration as di
    sub = mrna.iloc[:n]
    with contextlib.redirect_stdout(io.StringIO()):
        o1 = di.int_Delta1(mirna, sub, i1).T.values
        o2 = di.int_Delta2(meth, sub, i2).T.values
    e1 = code_faithful(sub, mirna, i1, "Mirna"); e2 = code_faithful(sub, meth, i2, "CpG")
    return float(np.max(np.abs(o1 - e1))), float(np.max(np.abs(o2 - e2)))


def ann(input_dim, seed):
    import tensorflow as tf
    from tensorflow import keras
    keras.backend.clear_session()          # 모형을 수십 개 만들 때 옵티마이저 상태가 꼬이지 않도록
    tf.keras.utils.set_random_seed(seed)
    m = keras.Sequential([keras.Input((input_dim,)),
                          keras.layers.Dense(300, activation="relu"), keras.layers.Dense(100, activation="relu"),
                          keras.layers.Dense(25, activation="relu"), keras.layers.Dense(4, activation="softmax")])
    m.compile(optimizer="adam", loss="sparse_categorical_crossentropy", metrics=["accuracy"], jit_compile=False)
    return m


RETRIES = []


def fit_retry(input_dim, seed, X, y, **kw):
    """TF 2.18/Keras 3 에서 드물게 나는 옵티마이저 모양 오류(Incompatible shapes) 대비: 새 모형으로 최대 3번 재시도."""
    for attempt in range(3):
        m = ann(input_dim, seed + 100000 * attempt)
        try:
            h = m.fit(X, y, **kw)
            if attempt:
                RETRIES.append(dict(seed=seed, attempts=attempt + 1))
            return m, h
        except Exception as e:
            if "Incompatible shapes" not in str(e) or attempt == 2:
                raise


if __name__ == "__main__":
    from sklearn.preprocessing import MinMaxScaler
    from sklearn.model_selection import StratifiedKFold, RepeatedStratifiedKFold
    from sklearn.utils.class_weight import compute_class_weight
    t0 = time.time()
    # 공개 코드와 같게 읽기 (소수 셋째 자리 반올림, 행 = 특징)
    mrna = round(pd.read_csv(DD / "mRNA_NormCount.csv", index_col=0), 3)
    mirna = round(pd.read_csv(DD / "miRNA_NormCount.csv", index_col=0), 3)
    meth = round(pd.read_csv(DD / "methyl_NormBeta.csv", index_col=0), 3)
    i1 = pd.read_csv(DD / "miRNA_mRNA_interaction.csv", index_col=0)
    i2 = pd.read_csv(DD / "CpG_mRNA_interaction.csv", index_col=0)
    y = pd.read_csv(DD / "dependent_variables.csv", index_col=0)["Label"].values

    err = check_faithful(mrna, mirna, meth, i1, i2)
    print(f"[E0] 재현 함수 vs 공개 함수(처음 300 유전자) 최대 절대 차이: δ1 {err[0]:.2e}, δ2 {err[1]:.2e}", flush=True)
    assert max(err) < 1e-6
    cache = OUT / "e0_X0_cache.npy"                                   # 공개 코드 δ 계산은 약 9분 → 캐시
    if cache.exists():
        X0 = np.load(cache)
    else:
        d1 = code_faithful(mrna, mirna, i1, "Mirna"); d2 = code_faithful(mrna, meth, i2, "CpG")
        X0 = ((d1 + d2) / 2).T                                        # 환자 × 유전자
        np.save(cache, X0)
    used_mi = sorted(set(i1["Mirna"]) & set(mirna.index))
    print(f"[E0] 공개 코드에서 실제 쓰인 miRNA {len(used_mi)}개: {used_mi}", flush=True)

    # E0: 원 설정 — 전체 자료로 MinMax, 층화 10겹, 20 epoch, batch 10, 클래스 가중 없음
    X0s = MinMaxScaler().fit_transform(X0)
    n_loops = cfg.get("e0_loops", 5)
    e0 = []
    for loop in range(n_loops):
        for k, (tr, te) in enumerate(StratifiedKFold(10, shuffle=True, random_state=100 + loop).split(X0s, y)):
            m, _ = fit_retry(X0s.shape[1], 1000 * loop + k, X0s[tr], y[tr], epochs=20, batch_size=10, verbose=0)
            acc = float(np.mean(m.predict(X0s[te], verbose=0).argmax(1) == y[te]))
            e0.append(dict(loop=loop, fold=k, accuracy=acc))
        pd.DataFrame(e0).to_csv(OUT / "e0_folds.csv", index=False)          # 반복마다 저장
        print(f"  E0 loop {loop + 1}/{n_loops} 경과 {(time.time() - t0) / 60:.1f}분", flush=True)
    e0 = pd.DataFrame(e0); e0.to_csv(OUT / "e0_folds.csv", index=False)
    print(f"[E0] 겹 정확도 평균 {e0.accuracy.mean():.3f} ± {e0.accuracy.std():.3f}, 최대 {e0.accuracy.max():.3f} "
          f"(겹 {len(e0)}개)", flush=True)

    # E4: 설계서 프로토콜, 원 구조 ANN
    D = gx.load(DD); PRE = gx.precompute(D, cfg["representation"]["shuffle_seeds"])
    cv = cfg["cv"]
    splits = list(RepeatedStratifiedKFold(n_splits=cv["folds"], n_repeats=cv["repeats"],
                                          random_state=cv["seed"]).split(D["y"], D["y"]))
    rows, logs = [], []
    for kind in cfg.get("e4_reps", ["mrna", "concat", "delta"]):
        for k, (tr, te) in enumerate(splits):
            t1 = time.time()
            rp = gx.Rep(kind, D, PRE, cfg["representation"]["top_genes"], cfg["representation"]["top_cpg"]).fit(tr)
            sc = MinMaxScaler().fit(rp.transform(tr))
            Xtr, Xte = sc.transform(rp.transform(tr)), np.clip(sc.transform(rp.transform(te)), 0, 1)
            cw = compute_class_weight("balanced", classes=np.arange(4), y=D["y"][tr])
            m, h = fit_retry(Xtr.shape[1], 7000 + k, Xtr, D["y"][tr], epochs=20, batch_size=10, verbose=0,
                             class_weight=dict(enumerate(cw)))
            P = m.predict(Xte, verbose=0)
            r_i, f_i = divmod(k, cv["folds"])
            rows += [[D["pid"][i], r_i, f_i, kind, None, "ANN", int(D["y"][i]), *P[j]] for j, i in enumerate(te)]
            logs.append(dict(rep=kind, model="ANN", split=k, n_features=Xtr.shape[1],
                             final_train_loss=round(float(h.history["loss"][-1]), 4), seconds=round(time.time() - t1, 1)))
        print(f"  E4 {kind} 완료, 경과 {(time.time() - t0) / 60:.1f}분", flush=True)
    cols = ["patient", "repeat", "fold", "rep", "shuffle_seed", "model", "y_true"] + [f"p_{c}" for c in gx.CLASSES]
    pd.DataFrame(rows, columns=cols).to_csv(OUT / "oof_predictions_ann.csv", index=False)
    pd.DataFrame(logs).to_csv(OUT / "fit_log_ann.csv", index=False)
    import tensorflow as tf
    json.dump(dict(tensorflow=tf.__version__, fit_retries=RETRIES, e0_loops=n_loops, e0_check_max_abs_diff=err,
                   e0_mirna_used=used_mi, minutes=round((time.time() - t0) / 60, 1)),
              open(OUT / "manifest_ann.json", "w"), ensure_ascii=False, indent=1)
