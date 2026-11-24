#!/usr/bin/env python3
"""Independent, leakage-controlled TCGA-BRCA comparison; see README.md."""
from __future__ import annotations

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent
# Set before importing numeric libraries. Only one explicitly selected backend
# (including the independent ElasticNet candidate pool) uses four workers.
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
            "NUMEXPR_NUM_THREADS", "OMP_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"
os.environ.update(CUDA_VISIBLE_DEVICES="-1", TF_CPP_MIN_LOG_LEVEL="2",
                  TF_NUM_INTRAOP_THREADS="2", TF_NUM_INTEROP_THREADS="1",
                  MPLCONFIGDIR=str(ROOT / ".cache/matplotlib"),
                  KERAS_HOME=str(ROOT / ".cache/keras"),
                  XDG_CACHE_HOME=str(ROOT / ".cache"),
                  PYTHONPYCACHEPREFIX=str(ROOT / ".cache/pycache"))

import argparse
import gc
import hashlib
import importlib.metadata
import json
import pickle
import re
import sys
import time
import traceback
import warnings
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager
from datetime import datetime, timezone

import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (accuracy_score, average_precision_score,
    balanced_accuracy_score, cohen_kappa_score, f1_score, log_loss,
    matthews_corrcoef, roc_auc_score)
from sklearn.model_selection import StratifiedKFold, train_test_split
from sklearn.multiclass import OneVsRestClassifier
from sklearn.preprocessing import MinMaxScaler, StandardScaler
from sklearn.utils.class_weight import compute_sample_weight
from threadpoolctl import threadpool_limits
from xgboost import XGBClassifier

DATA = ROOT.parents[2] / "data/brca"
REPS = ["mrna", "concat", "delta", "channels"]
MODELS = ["LR_paper", "Ridge", "ElasticNet", "RF", "XGBoost", "DNN"]
GRID = {"LR_paper": [None], "Ridge": [0.001, 0.01, 0.1, 1.0],
        "ElasticNet": [0.01, 0.1, 1.0, 10.0, 100.0],
        "RF": [None], "XGBoost": [None], "DNN": [None]}
SEED = 20261028
CLASSES = np.arange(4)
LABEL_NAMES = ["Luminal A", "Luminal B", "HER2-enriched", "Basal-like"]
TF = None
ELASTIC_POOL = None


def log(message):
    print(f"[{datetime.now().astimezone().isoformat(timespec='seconds')}] {message}", flush=True)


def atomic_json(path, value):
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
    tmp.replace(path)


def atomic_csv(frame, path):
    tmp = path.with_suffix(path.suffix + ".tmp")
    frame.to_csv(tmp, index=False)
    tmp.replace(path)


def normalize_mirna(value):
    return re.sub(r"-?[53]p$", "", str(value).lower())


class Dataset:
    def __init__(self, out, sample_size=None):
        self.out = out
        self.interaction_report = {}
        frames = []
        for filename in ["mRNA_NormCount.csv", "miRNA_NormCount.csv", "methyl_NormBeta.csv"]:
            frame = pd.read_csv(DATA / filename, index_col=0)
            assert frame.index.is_unique and frame.columns.is_unique
            assert np.isfinite(frame.to_numpy()).all()
            frames.append(frame)
        genes, mirnas, cpgs = [f.index.astype(str).to_numpy() for f in frames]
        patients = frames[0].columns.to_numpy()
        assert all(np.array_equal(f.columns.to_numpy(), patients) for f in frames)
        labels = pd.read_csv(DATA / "dependent_variables.csv", index_col=0)
        assert labels.index.is_unique and set(labels.index) == set(patients)
        self.y = labels.loc[patients, "Label"].to_numpy(dtype=int)
        assert dict(zip(*np.unique(self.y, return_counts=True))) == {0: 393, 1: 124, 2: 38, 3: 114}
        self.patients = patients
        self.E, self.M, self.B = [np.ascontiguousarray(f.to_numpy(dtype=np.float64).T) for f in frames]
        assert (self.E >= 0).all() and (self.M >= 0).all()
        assert ((self.B >= 0) & (self.B <= 1)).all()
        self.genes, self.mirnas, self.cpgs = genes, mirnas, cpgs
        assert self.E.shape == (669, 24117) and self.M.shape == (669, 328) and self.B.shape == (669, 17694)
        self.splits = pd.read_csv(ROOT.parent / "splits_outer.csv")
        assert set(self.splits.columns) == {"patient", "repeat", "fold"}
        assert self.splits.groupby(["repeat", "patient"]).size().eq(1).all()
        assert set(self.splits["repeat"]) == {0, 1, 2}
        for _, s in self.splits.groupby("repeat"):
            assert set(s.patient) == set(patients) and set(s.fold) == set(range(5))
        self._build_interactions()
        if sample_size:
            keep, _ = train_test_split(np.arange(len(self.y)), train_size=sample_size,
                                      stratify=self.y, random_state=SEED)
            keep.sort()
            self.patients, self.y = self.patients[keep], self.y[keep]
            self.E, self.M, self.B = self.E[keep], self.M[keep], self.B[keep]
            self.splits = self.splits[self.splits.patient.isin(self.patients)].copy()
        # All the following are patient-local transforms using fixed external
        # interaction annotations, with no fitted population quantities.
        self.logE, self.logM = np.log1p(self.E), np.log1p(self.M)
        self.u = np.asarray(self.logM @ self.mirna_map)
        d1 = np.asarray(np.exp(-1.5 * np.log2(1 + self.M)) @ self.mirna_map)
        d2 = np.asarray(np.exp(-1.5 * np.log2(1 + self.B)) @ self.cpg_map)
        d1[:, self.no_mirna] = 1
        d2[:, self.no_cpg] = 1
        self.deltaE = np.log1p(self.E * (d1 + d2) / 2)
        self.v = np.zeros_like(self.E)
        for gi, indices in self.cpg_by_gene.items():
            self.v[:, gi] = np.median(self.B[:, indices], axis=1)
        self.report = {"n_patients": len(self.y), "n_genes": len(genes),
                       "n_mirnas": len(mirnas), "n_cpgs": len(cpgs),
                       "class_counts": {str(k): int(v) for k, v in zip(*np.unique(self.y, return_counts=True))},
                       "interactions": self.interaction_report}
        atomic_json(out / "data_report.json", self.report)
        log(f"DATA {json.dumps(self.report, ensure_ascii=False)}")

    def _build_interactions(self):
        gi = {v: i for i, v in enumerate(self.genes)}
        normalized = [normalize_mirna(v) for v in self.mirnas]
        assert len(set(normalized)) == len(normalized), "Ambiguous normalized expression miRNA IDs"
        mi = {v: i for i, v in enumerate(normalized)}
        ci = {v: i for i, v in enumerate(self.cpgs)}
        m = pd.read_csv(DATA / "miRNA_mRNA_interaction.csv")
        m["normalized_mirna"] = m.Mirna.map(normalize_mirna)
        eligible = m[m.Gene.isin(gi) & m.normalized_mirna.isin(mi)]
        m_keep = eligible.drop_duplicates(["Gene", "normalized_mirna"])
        c = pd.read_csv(DATA / "CpG_mRNA_interaction.csv")
        c_eligible = c[c.Gene.isin(gi) & c.CpG.isin(ci)]
        c_keep = c_eligible.drop_duplicates(["Gene", "CpG"])
        assert c_keep.groupby("CpG").Gene.nunique().le(1).all()
        def mean_map(frame, regulator_col, index, n_regulators):
            gx = frame.Gene.map(gi).to_numpy(dtype=int)
            rx = frame[regulator_col].map(index).to_numpy(dtype=int)
            counts = np.bincount(gx, minlength=len(gi))
            mat = sparse.csr_matrix((1.0 / counts[gx], (rx, gx)),
                                    shape=(n_regulators, len(gi)))
            return mat, counts == 0
        self.mirna_map, self.no_mirna = mean_map(m_keep, "normalized_mirna", mi, len(mi))
        self.cpg_map, self.no_cpg = mean_map(c_keep, "CpG", ci, len(ci))
        self.cpg_by_gene = {gi[g]: np.array([ci[v] for v in group.CpG], dtype=int)
                            for g, group in c_keep.groupby("Gene", sort=False)}
        self.interaction_report = {
            "mirna_input_pairs": len(m), "mirna_eligible_before_deduplication": len(eligible),
            "mirna_retained_pairs": len(m_keep), "mirna_retained_mirnas": m_keep.normalized_mirna.nunique(),
            "mirna_retained_genes": m_keep.Gene.nunique(),
            "mirna_duplicate_pairs_removed": len(eligible) - len(m_keep),
            "cpg_input_pairs": len(c), "cpg_retained_pairs": len(c_keep),
            "cpg_retained_cpgs": c_keep.CpG.nunique(), "cpg_retained_genes": c_keep.Gene.nunique(),
            "cpg_duplicate_pairs_removed": len(c_eligible) - len(c_keep)}
        atomic_csv(m_keep[["Gene", "Mirna", "normalized_mirna"]], self.out / "matched_mirna_pairs.csv")
        atomic_csv(c_keep, self.out / "matched_cpg_pairs.csv")

    def representation(self, rep, train, top_k):
        g = np.argsort(-np.var(self.logE[train], axis=0), kind="stable")[:top_k]
        c = np.array([], dtype=int)
        mask = None
        if rep == "mrna":
            X = self.logE[:, g]
        elif rep == "concat":
            c = np.argsort(-np.var(self.B[train], axis=0), kind="stable")[:top_k]
            X = np.column_stack([self.logE[:, g], self.logM, self.B[:, c]])
        elif rep == "delta":
            X = self.deltaE[:, g]
        elif rep == "channels":
            X = np.stack([self.logE[:, g], self.u[:, g], self.v[:, g]], axis=2).reshape(len(self.y), -1)
            mask = np.ptp(X[train], axis=0) > 0
            X = X[:, mask]
        else:
            raise ValueError(rep)
        assert np.isfinite(X).all()
        feature_info = {"genes": self.genes[g].tolist(), "cpgs": self.cpgs[c].tolist(),
                        "n_features": X.shape[1],
                        "channel_mask": mask.tolist() if mask is not None else None,
                        "training_patient_sha256": hashlib.sha256("\n".join(self.patients[train]).encode()).hexdigest()}
        standard = StandardScaler().fit(X[train]).transform(X)
        minmax = MinMaxScaler().fit(X[train]).transform(X).astype(np.float32)
        return standard, minmax, feature_info


@contextmanager
def capture_warnings(out, context):
    with warnings.catch_warnings(record=True) as records:
        warnings.simplefilter("always")
        yield
    if records:
        with (out / "warnings.jsonl").open("a") as handle:
            for item in records:
                handle.write(json.dumps({"context": context, "category": item.category.__name__,
                                         "message": str(item.message)}) + "\n")


def tensorflow():
    global TF
    if TF is None:
        import tensorflow as tf
        tf.config.set_visible_devices([], "GPU")
        tf.config.threading.set_intra_op_parallelism_threads(2)
        tf.config.threading.set_inter_op_parallelism_threads(1)
        tf.config.experimental.enable_op_determinism()
        TF = tf
    return TF


def fit_predict(model_name, param, X_train, y_train, X_test, seed, out, context):
    start = time.monotonic()
    info = {}
    with capture_warnings(out, context):
        if model_name == "DNN":
            tf = tensorflow()
            # A small private tf.data pool prevents Keras from creating a
            # machine-sized input-pipeline pool. Two intra-op + one inter-op
            # + one input worker, with no concurrent estimator fits.
            options = tf.data.Options()
            options.threading.private_threadpool_size = 1
            options.threading.max_intra_op_parallelism = 1
            def build():
                tf.keras.backend.clear_session()
                tf.keras.utils.set_random_seed(seed)
                model = tf.keras.Sequential([
                    tf.keras.Input(shape=(X_train.shape[1],)),
                    tf.keras.layers.Dense(300, activation="relu"),
                    tf.keras.layers.Dense(100, activation="relu"),
                    tf.keras.layers.Dense(25, activation="relu"),
                    tf.keras.layers.Dense(4, activation="softmax")])
                model.compile(optimizer=tf.keras.optimizers.Adam(),
                              loss="sparse_categorical_crossentropy", jit_compile=False)
                return model
            def training_data():
                return (tf.data.Dataset.from_tensor_slices((X_train.astype(np.float32), y_train))
                        .shuffle(len(y_train), seed=seed, reshuffle_each_iteration=True)
                        .batch(10).with_options(options))
            model = build()
            try:
                history = model.fit(training_data(), epochs=20, verbose=0, shuffle=False)
            except (tf.errors.InvalidArgumentError, ValueError) as exc:
                if "Incompatible shapes" not in str(exc):
                    raise
                with (out / "warnings.jsonl").open("a") as handle:
                    handle.write(json.dumps({"context": context, "category": "TensorFlowRetry",
                                             "message": str(exc)}) + "\n")
                model = build()
                history = model.fit(training_data(), epochs=20, verbose=0, shuffle=False)
            # Direct inference avoids another tf.data pipeline/thread pool.
            p = model(X_test.astype(np.float32), training=False).numpy().astype(np.float64)
            info["final_training_loss"] = float(history.history["loss"][-1])
            del model, history
            tf.keras.backend.clear_session()
        else:
            if model_name == "LR_paper":
                # multi_class was removed in sklearn 1.9. Explicit OvR wrapper
                # preserves four independent default binary logistic models.
                model = OneVsRestClassifier(LogisticRegression(), n_jobs=1)
            elif model_name == "Ridge":
                model = LogisticRegression(C=param, solver="lbfgs", l1_ratio=0.0,
                                           class_weight="balanced", max_iter=2000,
                                           random_state=seed)
            elif model_name == "ElasticNet":
                model = LogisticRegression(C=param, solver="saga", l1_ratio=0.5,
                                           class_weight="balanced", max_iter=2000,
                                           random_state=seed)
            elif model_name == "RF":
                model = RandomForestClassifier(n_estimators=500, max_features="sqrt",
                                                class_weight="balanced", random_state=seed, n_jobs=4)
            elif model_name == "XGBoost":
                model = XGBClassifier(n_estimators=300, max_depth=4, learning_rate=0.1,
                                      subsample=0.8, colsample_bytree=0.5,
                                      objective="multi:softprob", num_class=4,
                                      eval_metric="mlogloss", tree_method="hist",
                                      random_state=seed, n_jobs=4, device="cpu")
            else:
                raise ValueError(model_name)
            kwargs = {"sample_weight": compute_sample_weight("balanced", y_train)} if model_name == "XGBoost" else {}
            with threadpool_limits(limits=4 if model_name in ("LR_paper", "Ridge") else 1, user_api="blas"):
                model.fit(X_train, y_train, **kwargs)
                p = model.predict_proba(X_test).astype(np.float64)
            assert np.array_equal(model.classes_, CLASSES)
            if hasattr(model, "n_iter_"):
                info["n_iter"] = model.n_iter_.tolist()
            if hasattr(model, "estimators_") and model_name == "LR_paper":
                info["n_iter"] = [e.n_iter_.tolist() for e in model.estimators_]
            del model
    assert p.shape == (len(X_test), 4) and np.isfinite(p).all() and (p >= 0).all()
    # Float32 softmax sums may differ from 1 by a few ulps.
    p = p / p.sum(axis=1, keepdims=True)
    info["seconds"] = time.monotonic() - start
    with (out / "fit_timings.jsonl").open("a") as handle:
        handle.write(json.dumps({"context": context, **info}) + "\n")
    return p


def score_metrics(y, p):
    predicted = p.argmax(axis=1)
    one_hot = np.eye(4)[y]
    confidence = p.max(axis=1)
    correct = (predicted == y).astype(float)
    bins = np.minimum((confidence * 10).astype(int), 9)
    ece = sum(np.mean(bins == b) * abs(correct[bins == b].mean() - confidence[bins == b].mean())
              for b in range(10) if np.any(bins == b))
    result = {"macro_f1": f1_score(y, predicted, average="macro", labels=CLASSES, zero_division=0),
              "balanced_accuracy": balanced_accuracy_score(y, predicted),
              "accuracy": accuracy_score(y, predicted), "mcc": matthews_corrcoef(y, predicted),
              "cohen_kappa": cohen_kappa_score(y, predicted),
              "macro_ovr_auroc": roc_auc_score(y, p, labels=CLASSES, multi_class="ovr", average="macro"),
              "macro_auprc": average_precision_score(one_hot, p, average="macro"),
              "her2_auprc": average_precision_score(one_hot[:, 2], p[:, 2]),
              "log_loss": log_loss(y, p, labels=CLASSES),
              "brier_score": np.mean(np.sum((p - one_hot) ** 2, axis=1)), "ece_10": ece}
    result.update({f"f1_class_{i}": v for i, v in enumerate(f1_score(y, predicted, labels=CLASSES,
                                                                 average=None, zero_division=0))})
    return {k: float(v) for k, v in result.items()}


def pkey(param):
    return "none" if param is None else f"C={param:g}"


def run_rep(data, rep, outer_train, outer_test, inner_splits, repeat, fold, args, out):
    checkpoint = out / "checkpoints" / f"r{repeat}_f{fold}_{rep}.pkl"
    if checkpoint.exists():
        with checkpoint.open("rb") as handle:
            result = pickle.load(handle)
        assert result["signature"] == args.signature
        log(f"RESUME r{repeat} f{fold} {rep}")
        return result
    scores = {name: {pkey(p): [] for p in GRID[name]} for name in MODELS}
    inner_records, feature_records = [], []
    for inner_fold, (train, val) in enumerate(inner_splits):
        standard, minmax, features = data.representation(rep, train, args.top_k)
        feature_records.append({"stage": "inner", "inner_fold": inner_fold, **features})
        for name in MODELS:
            X = minmax if name == "DNN" else standard
            # Independent saga fits each use one CPU; nothing else fits until
            # all five candidates complete. Other estimators use the parent.
            futures = {}
            if name == "ElasticNet":
                for param in GRID[name]:
                    context = {"repeat": repeat, "fold": fold, "representation": rep,
                               "stage": "inner", "inner_fold": inner_fold, "classifier": name,
                               "hyperparameter": pkey(param)}
                    seed = SEED + 1000 * repeat + 100 * fold + inner_fold
                    futures[pkey(param)] = ELASTIC_POOL.submit(
                        fit_predict, name, param, X[train], data.y[train], X[val], seed, out, context)
            for param in GRID[name]:
                context = {"repeat": repeat, "fold": fold, "representation": rep,
                           "stage": "inner", "inner_fold": inner_fold, "classifier": name,
                           "hyperparameter": pkey(param)}
                seed = SEED + 1000 * repeat + 100 * fold + inner_fold
                p = (futures[pkey(param)].result() if futures else
                     fit_predict(name, param, X[train], data.y[train], X[val], seed, out, context))
                score = float(f1_score(data.y[val], p.argmax(axis=1), labels=CLASSES,
                                       average="macro", zero_division=0))
                scores[name][pkey(param)].append(score)
                inner_records.append({**context, "macro_f1": score, "n_train": len(train), "n_validation": len(val)})
                log(f"INNER r{repeat} f{fold} {rep} i{inner_fold} {name} {pkey(param)} f1={score:.5f}")
        del standard, minmax
        gc.collect()
    best = {}
    for name in MODELS:
        means = [float(np.mean(scores[name][pkey(p)])) for p in GRID[name]]
        idx = int(np.argmax(means))
        best[name] = {"param": GRID[name][idx], "inner_macro_f1": means[idx]}
    standard, minmax, features = data.representation(rep, outer_train, args.top_k)
    feature_records.append({"stage": "outer", **features})
    predictions = {}
    for name in MODELS:
        X = minmax if name == "DNN" else standard
        context = {"repeat": repeat, "fold": fold, "representation": rep,
                   "stage": "outer", "classifier": name,
                   "hyperparameter": pkey(best[name]["param"])}
        seed = SEED + 1000 * repeat + 100 * fold + 99
        predictions[name] = fit_predict(name, best[name]["param"], X[outer_train], data.y[outer_train],
                                        X[outer_test], seed, out, context)
        log(f"OUTER r{repeat} f{fold} {rep} {name} selected={context['hyperparameter']}")
    result = {"signature": args.signature, "repeat": repeat, "fold": fold, "representation": rep,
              "patients": data.patients[outer_test], "y": data.y[outer_test],
              "predictions": predictions, "best": best, "inner_records": inner_records,
              "feature_records": feature_records}
    tmp = checkpoint.with_suffix(".tmp")
    with tmp.open("wb") as handle:
        pickle.dump(result, handle, protocol=pickle.HIGHEST_PROTOCOL)
    tmp.replace(checkpoint)
    del standard, minmax
    gc.collect()
    return result


def assemble(results, out):
    fixed, nested, selection, tuning, fixed_selection = [], [], [], [], []
    groups = {}
    for result in results:
        r, f, rep = result["repeat"], result["fold"], result["representation"]
        groups.setdefault((r, f), {})[rep] = result
        tuning.extend(result["inner_records"])
        for name in MODELS:
            fixed_selection.append({"classifier": name, "repeat": r, "fold": f, "representation": rep,
                                    "chosen_hyperparameter": pkey(result["best"][name]["param"]),
                                    "inner_macro_f1": result["best"][name]["inner_macro_f1"]})
            frame = pd.DataFrame({"patient": result["patients"], "repeat": r, "fold": f,
                                  "representation": rep, "classifier": name, "true_label": result["y"]})
            for i in CLASSES:
                frame[f"prob_{i}"] = result["predictions"][name][:, i]
            fixed.append(frame)
    for (r, f), by_rep in sorted(groups.items()):
        assert set(by_rep) == set(REPS)
        for name in MODELS:
            # Stable ties choose representation order, then the first/smallest C.
            rep = max(REPS, key=lambda value: by_rep[value]["best"][name]["inner_macro_f1"])
            result = by_rep[rep]
            selection.append({"classifier": name, "outer_split": f"r{r}_f{f}", "repeat": r, "fold": f,
                              "chosen_representation": rep,
                              "chosen_hyperparameter": pkey(result["best"][name]["param"]),
                              "inner_macro_f1": result["best"][name]["inner_macro_f1"]})
            frame = pd.DataFrame({"patient": result["patients"], "repeat": r, "fold": f,
                                  "representation": "nested", "classifier": name, "true_label": result["y"]})
            for i in CLASSES:
                frame[f"prob_{i}"] = result["predictions"][name][:, i]
            nested.append(frame)
    fixed, nested = pd.concat(fixed, ignore_index=True), pd.concat(nested, ignore_index=True)
    atomic_csv(fixed, out / "oof_fixed.csv")
    atomic_csv(nested, out / "oof_nested.csv")
    atomic_csv(pd.DataFrame(selection), out / "nested_selection.csv")
    atomic_csv(pd.DataFrame(tuning), out / "inner_scores.csv")
    atomic_csv(pd.DataFrame(fixed_selection), out / "fixed_selection.csv")
    tables = []
    for frame, filename in [(fixed, "results_fixed.csv"), (nested, "results_nested.csv")]:
        rows = []
        for (rep, name, repeat), group in frame.groupby(["representation", "classifier", "repeat"], sort=False):
            assert group.patient.is_unique
            p = group[[f"prob_{i}" for i in CLASSES]].to_numpy()
            rows.append({"representation": rep, "classifier": name, "repeat": int(repeat),
                         "n_patients": len(group), **score_metrics(group.true_label.to_numpy(), p)})
        table = pd.DataFrame(rows)
        atomic_csv(table, out / filename)
        tables.append(table)
    counts = (pd.DataFrame(selection).groupby(["classifier", "chosen_representation"]).size()
              .unstack(fill_value=0).reindex(index=MODELS, columns=REPS, fill_value=0))
    atomic_csv(counts.reset_index(), out / "nested_selection_counts.csv")
    return tables[0], tables[1], counts


def fmt(group, metric):
    return f"{group[metric].mean():.4f} ± {group[metric].std(ddof=1):.4f}"


def make_summary(fixed, nested, counts, out, elapsed, smoke):
    lines = ["# TCGA-BRCA PAM50 representation comparison", "",
             "SMOKE TEST ONLY: reduced sample/features and one outer split.\n" if smoke else
             "Metrics pool all 669 out-of-fold patients separately within each repeat. Values are mean ± sample SD across the three repeats.\n",
             "## Design A — fixed representation", "",
             "| Representation | Classifier | Macro-F1 | Macro OvR AUROC | Macro AUPRC |",
             "|---|---|---:|---:|---:|"]
    for rep in REPS:
        for name in MODELS:
            group = fixed[(fixed.representation == rep) & (fixed.classifier == name)]
            lines.append(f"| {rep} | {name} | {fmt(group, 'macro_f1')} | {fmt(group, 'macro_ovr_auroc')} | {fmt(group, 'macro_auprc')} |")
    metrics = list(score_metrics(np.array([0, 1, 2, 3]), np.eye(4)).keys())
    lines += ["", "## Design B — representation and hyperparameters selected inside CV", "",
              "| Classifier | " + " | ".join(metrics) + " | Selection counts (mrna / concat / delta / channels) |",
              "|---|" + "---:|" * (len(metrics) + 1)]
    for name in MODELS:
        group = nested[nested.classifier == name]
        values = " | ".join(fmt(group, metric) for metric in metrics)
        selection = " / ".join(str(int(counts.loc[name, rep])) for rep in REPS)
        lines.append(f"| {name} | {values} | {selection} |")
    if not smoke:
        means = fixed.groupby(["representation", "classifier"]).macro_f1.mean().sort_values(ascending=False)
        best_rep, best_name = means.index[0]
        b_means = nested.groupby("classifier").macro_f1.mean().sort_values(ascending=False)
        gain = fixed[(fixed.representation == "delta") & (fixed.classifier == "DNN")]
        lines += ["", "## Interpretation", "",
                  f"The highest observed fixed-representation mean macro-F1 was {means.iloc[0]:.4f} ({best_rep} × {best_name}). "
                  "This ranking is descriptive: choosing the best of 24 cells after examining outer results is not an unbiased estimate of a selection procedure.", "",
                  f"For the representation-selection procedure, {b_means.index[0]} had the highest observed nested macro-F1 ({b_means.iloc[0]:.4f}). "
                  f"GAIN-BRCA (delta × DNN) achieved fixed macro-F1 {fmt(gain, 'macro_f1')}, "
                  f"macro AUROC {fmt(gain, 'macro_ovr_auroc')}, and macro AUPRC {fmt(gain, 'macro_auprc')}.", "",
                  "Selection counts describe variation across outer training sets. The three repeats reuse patients and are correlated; "
                  "their SDs are descriptive variability, not standard errors or evidence of statistical significance. "
                  "These results concern internal prediction of the supplied PAM50 labels, not independent external validation."]
        selected = nested[nested.classifier == "DNN"].macro_f1.mean()
        delta_mean = gain.macro_f1.mean()
        lines += ["", f"The nested DNN mean macro-F1 differs from fixed GAIN-BRCA by {selected - delta_mean:+.4f}. "
                  "This compares the specified representation-selection procedure with a prespecified representation; it is not a paired significance test."]
    lines += ["", f"Wall time for this invocation: {elapsed / 3600:.3f} hours. "
              "See ASSUMPTIONS.md, warnings.jsonl, fit_timings.jsonl, data_report.json, and validation.json for details.", ""]
    (out / "summary.md").write_text("\n".join(lines))


ASSUMPTIONS = """# Assumptions, rejected alternatives, and execution notes

## Scope and provenance
- Implementation is independent. Only `../brief.md`, `../splits_outer.csv`, the six specified data CSVs, and files in this directory are read as project inputs. No other implementation or external project code is read. Installed packages are used through their public APIs.
- Inputs are read-only; all implementation, checkpoints, logs, caches, and generated outputs are placed inside this directory (smoke outputs are in `smoke/`). The exact supplied interpreter is used. No paper-specific choices beyond the explicit brief are imported.
- The brief's formulas and settings take precedence over possible settings in the cited paper. Looking up or adapting another implementation was rejected to preserve the requested independent analysis.

## Data and interaction mapping
- CSV feature IDs and patient IDs are treated as exact strings. The mRNA patient order is canonical; labels are explicitly aligned to it. Numeric matrices are float64, except DNN inputs are float32. All input values, expected shapes, patient identity/order, class counts, and splits are checked.
- miRNA normalization lowercases and removes a terminal `5p`/`3p`, optionally preceded by a hyphen, on both annotation and expression IDs. No punctuation stripping, fuzzy matching, family merging, or mature/precursor inference is added. Ambiguous normalized expression IDs cause an error rather than silent merging; there are none in these inputs.
- Interaction pairs are filtered to available matrix features and deduplicated after normalization. CpG pairs are also deduplicated to avoid annotation multiplicity acting as a weight; the input's one-CpG-to-one-gene property is checked. Counts are in data_report.json and retained pairs are saved for inspection.
- Score is ignored. Every distinct regulator contributes equally within its gene. Missing regulator sets contribute 1 to their delta component and 0 to the corresponding channels component. Missing annotations are not interpreted as missing data requiring imputation.
- Patient-local log transforms, regulator means/medians, and delta values can be precomputed on all rows: they use no estimates across patients, labels, or held-out distributions. Data-dependent feature selection, constant-column filtering, and scaling are fitted separately on every inner and outer training partition.
- Natural logarithm is used for every `log(1+x)`; only the explicitly specified delta exponent uses log2. Replacing `exp(-1.5*log2(1+x))` with a power using base 2, applying f after regulator averaging, using a median for delta methylation, and selecting genes using transformed delta variance were rejected because they change the given formula.

## Representations and preprocessing
- Exactly the top 2,000 training log-mRNA variances select G for all representations, including delta. concat independently selects top 2,000 training beta variances and retains every miRNA. Variance uses ddof=0; ddof=1 would give the same ranking. Stable ties retain original matrix feature order; arbitrary sorting by feature name was rejected.
- channels interleaves mRNA/u/v for each selected gene and drops only columns with exactly zero training range. It does not remove merely correlated, repeated, or near-constant columns. No other representation drops columns; StandardScaler safely handles constant columns.
- StandardScaler uses training means and population SDs. DNN MinMaxScaler uses training extrema and its default [0,1] target, with clip=False. Held-out values outside [0,1] are retained; clipping would add an unspecified transform. Scaling applies to tree models too, as required.
- No batch correction, additional normalization, feature screening by labels, synthetic balancing, calibration, or probability threshold tuning is applied.

## Cross-validation and selection
- The supplied 0-based repeat/fold IDs are preserved. Every outer test set is exactly the listed patients and every outer train set is its complement. Inner CV is StratifiedKFold(3, shuffle=True, random_state=20261028 + 1000*repeat + 100*fold), shared by all representations/classifiers for that outer split.
- Candidate quality is the unweighted arithmetic mean of the three validation macro-F1 scores, with argmax probability labels. Pooling inner predictions before scoring and selecting by accuracy/AUROC were rejected because the requested tuning objective is inner-CV macro-F1.
- Design A tunes C within each fixed representation. Design B searches the Cartesian product of representation and that classifier's C grid. Untuned classifiers still need inner CV to select their representation.
- Exact ties select the first representation in mrna, concat, delta, channels order and the first/smallest C in the stated ascending grid. No held-out outer scores influence ties or selection.
- Identical candidate fits and final fits are shared between designs. For nested inference the chosen representation's fitted outer model from Design A is reused, since it has the same training data, selected C, preprocessing, and random seed. Running duplicate models with different random realizations was rejected because it adds noise and cost without changing the procedure.
- Stochastic model seeds are 20261028 + 1000*repeat + 100*fold + inner_fold (0,1,2), or +99 for outer refits, shared across representations and C values for comparability. No repeated seed search or warm-starting across C values is used.

## Classifiers and software compatibility
- sklearn 1.9 removed LogisticRegression multi_class. LR_paper is OneVsRestClassifier(LogisticRegression()) with n_jobs=1: four default L2, C=1, lbfgs, tol=1e-4, max_iter=100 binary models without class weights. OvR normalizes independent positive-class probabilities to sum to one. Native default multinomial logistic was rejected for this explicitly OvR baseline.
- Ridge is LogisticRegression(solver='lbfgs', l1_ratio=0, class_weight='balanced'), and ElasticNet uses solver='saga', l1_ratio=0.5 and balanced weights. Native sklearn multinomial behavior applies for these four-class models. l1_ratio replaces the deprecated penalty argument in sklearn 1.9. Their unspecified iteration limit is set to 2,000 with default tol=1e-4 to improve convergence. LR_paper retains its specified defaults. Warning messages and realized iteration counts are recorded; warnings do not silently change the estimator or remove a candidate.
- RF uses 500 trees, sqrt features, balanced class weights, default remaining sklearn settings, and n_jobs=4. Balanced means global training-label inverse-frequency weights, not balanced_subsample.
- XGBoost uses 300 depth-4 trees, learning_rate=.1, subsample=.8, colsample_bytree=.5, multi:softprob, num_class=4, CPU histogram tree construction, and 4 threads. All other booster parameters retain package defaults. Balanced sample weights are computed separately from each fit's training labels; global weights and scale_pos_weight were rejected for this multiclass setting.
- DNN uses the exact specified hidden sizes/activations and softmax output, default Keras initializers and Adam settings, sparse cross-entropy, 20 epochs, batches of 10 including a final partial batch, reshuffling each epoch, and no weights, dropout, validation split, early stopping, or architecture tuning. Each fit constructs a fresh model and optimizer. TensorFlow determinism is enabled on CPU. jit_compile=False is used proactively; an incompatible-shapes failure triggers the specified rebuild/retry and is recorded.
- A tf.data pipeline explicitly limits its private pool to one worker, with two TensorFlow intra-op workers and one inter-op thread (four in total). Its Dataset handles epoch shuffling explicitly; Keras's otherwise unused array-shuffle flag is disabled. Only the five independent inner-CV ElasticNet candidates run concurrently, using four spawned worker processes with one CPU thread each. The parent waits for all five before starting any other estimator. BLAS/OpenMP default to one thread; only logistic lbfgs fits raise BLAS to four, RF uses four threads, and XGBoost uses four threads. These backends never fit concurrently. Idle runtime/helper threads/processes may exist, but no concurrent analysis uses more than four CPU workers. Unrestricted parallel CV and nested backend parallelism were rejected to respect the 4-CPU limit. Serial ElasticNet candidates were tested, then replaced with this equivalent scheduling after full-size timing showed them to dominate runtime.
- Package versions and input SHA-256 checksums are recorded in run_manifest.json. Checkpoints have a script/input/config signature and are reused only for an identical run configuration. No trained candidate is shared across distinct folds or representations.

## Probabilities, metrics, and reporting
- Class probabilities always follow labels 0,1,2,3. Float32 probabilities are converted to float64 and renormalized rowwise to remove rounding drift; no calibration, class-prior correction, or manual clipping is applied. sklearn log_loss applies its own numeric clipping. Predicted labels are argmax, with smallest class index breaking exact ties.
- Metrics are computed once on all 669 OOF rows per repeat, never averaged over outer-fold scores. Macro metrics weight the four classes equally. Macro AUROC is one-vs-rest, macro AUPRC is the arithmetic mean of four noninterpolated average precisions, and HER2 AP uses class 2. Trapezoidal PR area was rejected because the brief asks for average precision.
- Multiclass Brier score is mean(sum over four classes of squared probability error), not divided by four. Top-label ECE weights each bin by patient fraction and compares accuracy to mean maximum probability. Bins are [0,.1),...,[.9,1], and empty bins contribute zero.
- Reported SD is sample SD (ddof=1) across the three repeat-level metrics. No confidence interval or significance claim is inferred from three correlated repeats. Selecting the globally best fixed cell is descriptive; nested CV estimates the specified selection procedure. This is internal validation for supplied labels, without external validation or causal claims.
- The smoke run uses a fixed stratified subset of 120 patients and top_k=100, retaining exact model grids/tree counts/epochs, all representations, one supplied outer split, and all three inner folds. It validates plumbing and numerical formulas, not performance. Full outputs always use all 669 patients, top_k=2000, and all 15 supplied outer splits.

## Checks, warnings, and runtime
Runtime and observed warning/convergence summaries are appended below automatically. warnings.jsonl retains every captured warning with fit context; fit_timings.jsonl retains per-fit durations and iteration counts. Terminal validation checks every required output, metric recomputation, complete OOF coverage, matching supplied splits, selection optimality, shared-model identity between designs, and probability validity.
"""


def write_assumptions(out, elapsed=None):
    text = ASSUMPTIONS
    report = out / "data_report.json"
    if report.exists():
        counts = json.loads(report.read_text())["interactions"]
        text += "\nObserved interaction counts:\n\n```json\n" + json.dumps(counts, indent=2) + "\n```\n"
    warning_file = out / "warnings.jsonl"
    if warning_file.exists():
        records = [json.loads(line) for line in warning_file.read_text().splitlines() if line]
        from collections import Counter
        counter = Counter((r["category"], r["message"]) for r in records)
        text += f"\nCaptured warnings: {len(records)}.\n\n"
        for (category, message), count in counter.items():
            text += f"- {category} ({count} occurrences): {message}\n"
        conv = [r for r in records if r["category"] == "ConvergenceWarning"]
        if conv:
            counts = Counter((r["context"]["classifier"], r["context"]["stage"]) for r in conv)
            text += "\nConvergence warnings by classifier/stage:\n"
            for (name, stage), count in sorted(counts.items()):
                text += f"- {name}, {stage}: {count}.\n"
            text += "\nIteration-cap estimates are retained as specified above. Nonconvergence is a material numerical limitation, especially for weak regularization; see per-fit records.\n"
    else:
        text += "\nNo captured Python warnings to date.\n"
    if elapsed is not None:
        text += f"\nWall time for final invocation: {elapsed:.2f} seconds ({elapsed / 3600:.4f} hours).\n"
        timings = out / "fit_timings.jsonl"
        if timings.exists():
            records = [json.loads(line) for line in timings.read_text().splitlines() if line]
            text += f"Completed model fits recorded: {len(records)}; aggregate fit time: {sum(r['seconds'] for r in records):.2f} seconds.\n"
    (out / "ASSUMPTIONS.md").write_text(text)


def self_checks(data):
    # Independent scalar evaluation of a handful of mapped/unmapped genes.
    chosen = list(np.flatnonzero(~data.no_mirna)[:4]) + list(np.flatnonzero(data.no_mirna)[:2])
    for g in chosen:
        mi = data.mirna_map[:, g].nonzero()[0]
        ci = data.cpg_map[:, g].nonzero()[0]
        for i in [0, len(data.y) // 2, len(data.y) - 1]:
            a = np.exp(-1.5 * np.log2(1 + data.M[i, mi])).mean() if len(mi) else 1
            b = np.exp(-1.5 * np.log2(1 + data.B[i, ci])).mean() if len(ci) else 1
            np.testing.assert_allclose(data.deltaE[i, g], np.log1p(data.E[i, g] * (a + b) / 2), rtol=1e-12)
            np.testing.assert_allclose(data.u[i, g], np.log1p(data.M[i, mi]).mean() if len(mi) else 0, rtol=1e-12)
            np.testing.assert_allclose(data.v[i, g], np.median(data.B[i, ci]) if len(ci) else 0, rtol=1e-12)
    y = np.arange(4)
    perfect = score_metrics(y, np.eye(4))
    assert perfect["macro_f1"] == 1 and perfect["ece_10"] == 0 and perfect["brier_score"] == 0
    uniform = score_metrics(y, np.full((4, 4), 0.25))
    np.testing.assert_allclose(uniform["brier_score"], .75)
    np.testing.assert_allclose(uniform["log_loss"], np.log(4))
    np.testing.assert_allclose(uniform["ece_10"], 0)
    # Perturb held-out rows severely: selected features and every transformed
    # training value must be unchanged for all four representations.
    train = np.arange(len(data.y) - 1)
    arrays = [data.logE, data.logM, data.B, data.deltaE, data.u, data.v]
    for rep in REPS:
        a, b, features = data.representation(rep, train, 100)
        originals = [array[-1].copy() for array in arrays]
        try:
            for array in arrays:
                array[-1] += 1e8
            c, d, changed_features = data.representation(rep, train, 100)
            assert features == changed_features
            np.testing.assert_array_equal(a[train], c[train])
            np.testing.assert_array_equal(b[train], d[train])
            np.testing.assert_allclose(a[train].mean(axis=0), 0, atol=1e-10)
            assert np.all(b[train] >= -1e-6) and np.all(b[train] <= 1 + 1e-6)
        finally:
            for array, original in zip(arrays, originals):
                array[-1] = original
    log("SELF-CHECK scalar delta/channels, hand-calculated metrics, and held-out perturbation invariance passed")


def validate(out, data, smoke=False):
    fixed, nested = [pd.read_csv(out / f"oof_{design}.csv") for design in ["fixed", "nested"]]
    selection = pd.read_csv(out / "nested_selection.csv")
    fixed_sel = pd.read_csv(out / "fixed_selection.csv")
    repeats = [0] if smoke else [0, 1, 2]
    expected_n = None
    checks = {}
    for frame, design, combinations in [(fixed, "fixed", 24), (nested, "nested", 6)]:
        if smoke:
            n = data.splits.query("repeat == 0 and fold == 0").shape[0]
        else:
            n = 669 * 3
        assert len(frame) == n * combinations
        assert not frame.duplicated(["patient", "repeat", "representation", "classifier"]).any()
        merged = frame.merge(data.splits, on=["patient", "repeat"], suffixes=("", "_supplied"), validate="many_to_one")
        assert len(merged) == len(frame) and merged.fold.eq(merged.fold_supplied).all()
        expected_labels = dict(zip(data.patients, data.y))
        assert frame.true_label.eq(frame.patient.map(expected_labels)).all()
        p = frame[[f"prob_{i}" for i in CLASSES]].to_numpy()
        assert np.isfinite(p).all() and (p >= 0).all() and (p <= 1).all()
        np.testing.assert_allclose(p.sum(axis=1), 1, atol=1e-7)
        table = pd.read_csv(out / f"results_{design}.csv")
        assert len(table) == combinations * len(repeats)
        for row in table.to_dict("records"):
            group = frame[(frame.representation == row["representation"]) &
                          (frame.classifier == row["classifier"]) & (frame.repeat == row["repeat"])]
            if not smoke:
                assert set(group.patient) == set(data.patients) and len(group) == 669
            measured = score_metrics(group.true_label.to_numpy(), group[[f"prob_{i}" for i in CLASSES]].to_numpy())
            for metric, value in measured.items():
                np.testing.assert_allclose(value, row[metric], atol=1e-12)
        checks[f"{design}_oof_rows"] = len(frame)
        checks[f"{design}_metric_rows"] = len(table)
    assert len(selection) == (6 if smoke else 90)
    for row in selection.to_dict("records"):
        candidates = fixed_sel[(fixed_sel.classifier == row["classifier"]) &
                               (fixed_sel.repeat == row["repeat"]) & (fixed_sel.fold == row["fold"])]
        assert np.isclose(row["inner_macro_f1"], candidates.inner_macro_f1.max())
        a = fixed[(fixed.classifier == row["classifier"]) & (fixed.repeat == row["repeat"]) &
                  (fixed.fold == row["fold"]) & (fixed.representation == row["chosen_representation"])].sort_values("patient")
        b = nested[(nested.classifier == row["classifier"]) & (nested.repeat == row["repeat"]) &
                   (nested.fold == row["fold"])].sort_values("patient")
        assert np.array_equal(a.patient.to_numpy(), b.patient.to_numpy())
        np.testing.assert_array_equal(a[[f"prob_{i}" for i in CLASSES]].to_numpy(),
                                      b[[f"prob_{i}" for i in CLASSES]].to_numpy())
    required = ["results_fixed.csv", "results_nested.csv", "nested_selection.csv", "oof_fixed.csv",
                "oof_nested.csv", "summary.md", "ASSUMPTIONS.md"]
    assert all((out / filename).stat().st_size > 0 for filename in required)
    checks.update(status="passed", required_outputs=required, nested_selection_rows=len(selection),
                  supplied_outer_splits_verified=True, metrics_recomputed=True,
                  nested_model_identity_verified=True, completed_utc=datetime.now(timezone.utc).isoformat())
    atomic_json(out / "validation.json", checks)
    log(f"VALIDATION {json.dumps(checks)}")
    return checks


def manifest(args):
    files = [ROOT / "analysis.py", ROOT.parent / "brief.md", ROOT.parent / "splits_outer.csv"]
    files += [DATA / f for f in ["mRNA_NormCount.csv", "miRNA_NormCount.csv", "methyl_NormBeta.csv",
                               "miRNA_mRNA_interaction.csv", "CpG_mRNA_interaction.csv", "dependent_variables.csv"]]
    hashes = {}
    for path in files:
        h = hashlib.sha256()
        with path.open("rb") as handle:
            for chunk in iter(lambda: handle.read(2 ** 20), b""):
                h.update(chunk)
        hashes[str(path)] = h.hexdigest()
    config = {"mode": args.mode, "top_k": args.top_k, "sample_size": 120 if args.mode == "smoke" else 669,
              "seed": SEED, "grid": GRID, "max_cpu_workers": 4}
    signature = hashlib.sha256(json.dumps({"hashes": hashes, "config": config}, sort_keys=True).encode()).hexdigest()
    return {"signature": signature, "config": config, "input_sha256": hashes, "python": sys.version,
            "executable": sys.executable,
            "packages": {name: importlib.metadata.version(name) for name in
                         ["numpy", "pandas", "scipy", "scikit-learn", "xgboost", "tensorflow", "keras", "threadpoolctl"]},
            "started_utc": datetime.now(timezone.utc).isoformat()}


def main():
    global ELASTIC_POOL
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["smoke", "full"], default="full")
    parser.add_argument("--validate-only", action="store_true")
    args = parser.parse_args()
    args.top_k = 100 if args.mode == "smoke" else 2000
    out = ROOT / "smoke" if args.mode == "smoke" else ROOT
    out.mkdir(exist_ok=True)
    (out / "checkpoints").mkdir(exist_ok=True)
    start = time.monotonic()
    run_info = manifest(args)
    args.signature = run_info["signature"]
    if not args.validate_only:
        old_manifest = out / "run_manifest.json"
        if old_manifest.exists():
            previous = json.loads(old_manifest.read_text())
            assert previous["signature"] == args.signature, "Existing output has another script/input/config signature; use a fresh output directory."
        else:
            atomic_json(old_manifest, run_info)
    log(f"START mode={args.mode} python={sys.executable} signature={args.signature}")
    data = Dataset(out, sample_size=120 if args.mode == "smoke" else None)
    self_checks(data)
    if args.validate_only:
        validate(out, data, args.mode == "smoke")
        return
    write_assumptions(out)
    ELASTIC_POOL = ProcessPoolExecutor(max_workers=8, mp_context=mp.get_context("spawn"))
    all_results = []
    split_keys = [(0, 0)] if args.mode == "smoke" else [(r, f) for r in range(3) for f in range(5)]
    for repeat, fold in split_keys:
        patients = set(data.splits.query("repeat == @repeat and fold == @fold").patient)
        test = np.flatnonzero(np.isin(data.patients, list(patients)))
        train = np.flatnonzero(~np.isin(data.patients, list(patients)))
        assert len(test) == len(patients) and set(data.y[test]) == set(CLASSES)
        splitter = StratifiedKFold(3, shuffle=True, random_state=SEED + 1000 * repeat + 100 * fold)
        inner_splits = [(train[a], train[b]) for a, b in splitter.split(train, data.y[train])]
        for rep in REPS:
            atomic_json(out / "status.json", {"status": "running", "repeat": repeat, "fold": fold,
                                             "representation": rep, "completed_rep_splits": len(all_results),
                                             "total_rep_splits": len(split_keys) * 4,
                                             "elapsed_seconds": time.monotonic() - start})
            log(f"REP START r{repeat} f{fold} {rep} n_train={len(train)} n_test={len(test)}")
            result = run_rep(data, rep, train, test, inner_splits, repeat, fold, args, out)
            all_results.append(result)
            write_assumptions(out, time.monotonic() - start)
    ELASTIC_POOL.shutdown(wait=True)
    ELASTIC_POOL = None
    fixed, nested, counts = assemble(all_results, out)
    elapsed = time.monotonic() - start
    make_summary(fixed, nested, counts, out, elapsed, args.mode == "smoke")
    write_assumptions(out, elapsed)
    checks = validate(out, data, args.mode == "smoke")
    run_info.update(completed_utc=datetime.now(timezone.utc).isoformat(), elapsed_seconds=elapsed,
                    validation=checks)
    atomic_json(out / "run_manifest.json", run_info)
    atomic_json(out / "status.json", {"status": "complete", "completed_rep_splits": len(all_results),
                                     "total_rep_splits": len(split_keys) * 4, "elapsed_seconds": elapsed})
    log(f"DONE mode={args.mode} elapsed_seconds={elapsed:.2f}; all required outputs exist and validate")


if __name__ == "__main__":
    try:
        main()
    except Exception:
        log("FAILED\n" + traceback.format_exc())
        raise
    finally:
        if ELASTIC_POOL is not None:
            ELASTIC_POOL.shutdown(wait=True, cancel_futures=True)
