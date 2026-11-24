#!/usr/bin/env python3
"""Verify that parallel candidate scheduling reproduces the serial smoke run."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
from pathlib import Path
import json
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
report = {}
for filename in ["oof_fixed.csv", "oof_nested.csv", "results_fixed.csv", "results_nested.csv", "nested_selection.csv"]:
    a, b = [pd.read_csv(root / directory / filename) for directory in ["smoke_serial", "smoke"]]
    pd.testing.assert_frame_equal(a, b, check_exact=True)
    report[filename] = {"identical": True, "rows": len(a)}
report["status"] = "passed"
(root / "smoke_equivalence.json").write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps(report))
