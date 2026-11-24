# %% 20_stability.py — SGL 안정성 선택 (Meinshausen–Bühlmann): 전체 669명에서 층화 절반 부표본 100회
# 벌점 = 17_group_lasso 외부 겹에서 고른 값의 중앙값(표현별). 계수 ≠ 0 인 (아형, 유전자, 채널) 비율 = 선택 확률.
# 해석용 분석이며 성능 평가가 아니다(전체 자료 사용). 출력: glasso/stability.csv
import os
for v in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"]:
    os.environ[v] = "1"
import sys, importlib.util, multiprocessing as mp
import numpy as np, pandas as pd
from sklearn.model_selection import StratifiedShuffleSplit
sys.path.insert(0, os.path.dirname(__file__))
spec = importlib.util.spec_from_file_location("gl", os.path.join(os.path.dirname(__file__), "17_group_lasso.py"))
gl = importlib.util.module_from_spec(spec); spec.loader.exec_module(gl)

B = 100
sel = pd.read_csv(gl.OUT / "selection.csv")
LAM = sel[sel.model == "SGL"].groupby("rep").best.median().to_dict()
SUBS = list(StratifiedShuffleSplit(B, train_size=0.5, random_state=7).split(gl.Y, gl.Y))


def job(args):
    kind, b = args
    a = np.sort(SUBS[b][0])
    Xa, _, ptr, gname, chname = gl.design(kind, a, a[:1])
    W, _ = gl.fit_ovr("SGL", LAM[kind], Xa, gl.Y[a], ptr)
    return [(kind, gl.gx.CLASSES[c], gname[j], chname[j], np.sign(W[c, j])) for c in range(4) for j in np.flatnonzero(W[c])]


if __name__ == "__main__":
    print("벌점:", LAM, flush=True)
    jobs = [(k, b) for k in ["channels", "channels_shuffled"] for b in range(B)]
    with mp.get_context("fork").Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 8) as pool:
        rows = [r for out in pool.imap_unordered(job, jobs) for r in out]
    df = pd.DataFrame(rows, columns=["rep", "cls", "gene", "channel", "sign"])
    st = df.groupby(["rep", "cls", "gene", "channel"]).agg(pi=("sign", lambda s: len(s) / B), sign_pos=("sign", lambda s: (s > 0).mean()))
    st.reset_index().to_csv(gl.OUT / "stability.csv", index=False)
    print("완료", len(st), flush=True)
