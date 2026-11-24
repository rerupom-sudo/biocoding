#!/usr/bin/env python3
"""Independently audit complete grids, selection, fit coverage, and provenance."""
import os
for key in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
from pathlib import Path
from collections import Counter
import hashlib
import json
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
reps = ["mrna", "concat", "delta", "channels"]
grids = {"LR_paper": ["none"], "Ridge": ["C=0.001", "C=0.01", "C=0.1", "C=1"],
         "ElasticNet": ["C=0.01", "C=0.1", "C=1", "C=10", "C=100"],
         "RF": ["none"], "XGBoost": ["none"], "DNN": ["none"]}
inner = pd.read_csv(root / "inner_scores.csv")
fixed = pd.read_csv(root / "fixed_selection.csv")
nested = pd.read_csv(root / "nested_selection.csv")
assert len(inner) == 2340 and len(fixed) == 360 and len(nested) == 90
key = ["repeat", "fold", "representation", "classifier", "hyperparameter", "inner_fold"]
assert not inner.duplicated(key).any()
for repeat in range(3):
    for fold in range(5):
        for rep in reps:
            for name, parameters in grids.items():
                candidates = inner[(inner.repeat == repeat) & (inner.fold == fold) &
                                   (inner.representation == rep) & (inner.classifier == name)]
                assert set(candidates.hyperparameter) == set(parameters)
                scores = {}
                for param in parameters:
                    subset = candidates[candidates.hyperparameter == param].sort_values("inner_fold")
                    assert subset.inner_fold.tolist() == [0, 1, 2]
                    scores[param] = subset.macro_f1.to_numpy().mean()
                selected = fixed[(fixed.repeat == repeat) & (fixed.fold == fold) &
                                 (fixed.representation == rep) & (fixed.classifier == name)]
                assert len(selected) == 1
                selected = selected.iloc[0]
                np.testing.assert_allclose(selected.inner_macro_f1, scores[selected.chosen_hyperparameter], atol=1e-12)
                assert scores[selected.chosen_hyperparameter] >= max(scores.values()) - 1e-12
        for name in grids:
            candidates = fixed[(fixed.repeat == repeat) & (fixed.fold == fold) & (fixed.classifier == name)]
            chosen = nested[(nested.repeat == repeat) & (nested.fold == fold) & (nested.classifier == name)]
            assert len(chosen) == 1
            chosen = chosen.iloc[0]
            selected = candidates[candidates.representation == chosen.chosen_representation].iloc[0]
            assert selected.chosen_hyperparameter == chosen.chosen_hyperparameter
            assert selected.inner_macro_f1 >= candidates.inner_macro_f1.max() - 1e-12
            np.testing.assert_allclose(selected.inner_macro_f1, chosen.inner_macro_f1, atol=1e-12)

timings = [json.loads(line) for line in (root / "fit_timings.jsonl").read_text().splitlines()]
assert len(timings) == 2700
context_keys = ["repeat", "fold", "representation", "classifier", "hyperparameter", "stage", "inner_fold"]
identities = [tuple(item["context"].get(k) for k in context_keys) for item in timings]
assert len(set(identities)) == 2700
assert sum(item["context"]["stage"] == "inner" for item in timings) == 2340
assert sum(item["context"]["stage"] == "outer" for item in timings) == 360
assert len(list((root / "checkpoints").glob("*.pkl"))) == 60
manifest = json.loads((root / "run_manifest.json").read_text())
for filename, expected in manifest["input_sha256"].items():
    h = hashlib.sha256()
    with Path(filename).open("rb") as handle:
        for chunk in iter(lambda: handle.read(2 ** 20), b""):
            h.update(chunk)
    assert h.hexdigest() == expected, f"Changed input/source: {filename}"

warnings = ([json.loads(line) for line in (root / "warnings.jsonl").read_text().splitlines()]
            if (root / "warnings.jsonl").exists() else [])
conv = [item for item in warnings if item["category"] == "ConvergenceWarning"]
outer_conv = {tuple(item["context"].get(k) for k in context_keys) for item in conv
              if item["context"]["stage"] == "outer"}
report = {"status": "passed", "inner_score_rows": len(inner), "outer_selected_models": len(fixed),
          "nested_selections": len(nested), "unique_model_fits": len(set(identities)),
          "checkpoint_count": 60, "all_grids_complete": True, "selection_optimality_verified": True,
          "input_and_analysis_source_hashes_unchanged": True,
          "convergence_warning_records": len(conv),
          "selected_outer_fits_with_convergence_warning": len(outer_conv),
          "selected_outer_convergence_by_classifier": dict(Counter(identity[3] for identity in outer_conv)),
          "warnings_by_category": dict(Counter(item["category"] for item in warnings))}
(root / "audit_validation.json").write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps(report))
