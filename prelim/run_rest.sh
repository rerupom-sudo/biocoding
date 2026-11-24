#!/bin/bash
# 남은 실험을 순서대로: E6 종료 대기 → E0·E4 (TensorFlow) → E7 분류기 패널
cd "$(dirname "$0")/.."
until grep -q "^exit" prelim/results/run_e6.log 2>/dev/null; do sleep 20; done
.venv/bin/python -W ignore prelim/03_ann.py prelim/config_brca.yaml > prelim/results/run_ann.log 2>&1; echo "exit $?" >> prelim/results/run_ann.log
.venv/bin/python -W ignore prelim/09_panel.py prelim/config_brca.yaml > prelim/results/run_e7.log 2>&1; echo "exit $?" >> prelim/results/run_e7.log
echo "ALL DONE $(date)" > prelim/results/run_rest.done
