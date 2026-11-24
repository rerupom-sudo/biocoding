# export_splits.py — Python(scikit-learn) 난수로 만든 분할을 CSV 로 내보내 R 노트북이 같은 겹을 쓰게 한다.
# 출력(input/): splits_outer.csv(복사) · splits_inner.csv(외부 15겹 × 내부 3겹, random_state 1000+k)
#               stability_subsamples.csv(전체 669명 층화 절반 100회, random_state 7)
# 환자 ID 대신 행 번호(0부터)를 쓴다. 노션·외부로 보내지 않는다.
import pathlib, sys
import numpy as np, pandas as pd
from sklearn.model_selection import StratifiedKFold, StratifiedShuffleSplit
ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "prelim"))
import gainx as gx
OUT = pathlib.Path(__file__).resolve().parents[1] / "input"
D = gx.load(ROOT / "data/brca"); Y = D["y"]; pidx = {p: i for i, p in enumerate(D["pid"])}
spl = pd.read_csv(ROOT / "compare/20261028_nested_cv/splits_outer.csv")
outer, inner = [], []
for k, ((r, f), g) in enumerate(spl.groupby(["repeat", "fold"])):
    te = np.sort(g.patient.map(pidx).values); tr = np.setdiff1d(np.arange(len(Y)), te)
    outer += [dict(split=k, repeat=r, fold=f, row=int(i)) for i in te]
    for j, (_, iva) in enumerate(StratifiedKFold(3, shuffle=True, random_state=1000 + k).split(tr, Y[tr])):
        inner += [dict(split=k, inner_fold=j, row=int(i)) for i in tr[iva]]
pd.DataFrame(outer).to_csv(OUT / "splits_outer_rows.csv", index=False)
pd.DataFrame(inner).to_csv(OUT / "splits_inner_rows.csv", index=False)
sub = [dict(b=b, row=int(i)) for b, (a, _) in enumerate(StratifiedShuffleSplit(100, train_size=0.5, random_state=7).split(Y, Y)) for i in a]
pd.DataFrame(sub).to_csv(OUT / "stability_subsamples_rows.csv", index=False)
print("외부", len(outer), "내부", len(inner), "부표본", len(sub))

# 섞은 대조 순열 (gainx.precompute 와 같은 난수: default_rng(s) 로 miRNA 순열 → CpG 순열, 0부터)
#   delta_shuffled 시드 s 와 channels_shuffled(시드 1)는 모두 이 순열을 쓴다.
import json
perms = {}
for s in [1, 2, 3, 4, 5]:
    rng = np.random.default_rng(s)
    perms[str(s)] = dict(mi=rng.permutation(D["MI"].shape[1]).tolist(), cg=rng.permutation(D["CG"].shape[1]).tolist())
(OUT / "shuffle_perms.json").write_text(json.dumps(perms))
print("순열", list(perms))
