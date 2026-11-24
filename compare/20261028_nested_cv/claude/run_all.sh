#!/bin/bash
cd "$(dirname "$0")/../../.."
C=compare/20261028_nested_cv/claude
.venv/bin/python -W ignore $C/run_dnn.py > $C/run_dnn.log 2>&1 &
.venv/bin/python -W ignore $C/run_brief.py 5 > $C/run_brief.log 2>&1
.venv/bin/python -W ignore $C/run_brief.py 5 KNN_paper RF_paper LR_PCA50 Lasso SCAD MCP Bagging AdaBoost GBM > $C/run_ext.log 2>&1
wait
date > $C/ALL_DONE
