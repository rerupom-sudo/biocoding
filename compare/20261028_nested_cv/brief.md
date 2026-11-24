# Common brief — PAM50 subtype classification from TCGA-BRCA multi-omics: fixed-representation CV and nested CV

You are implementing this analysis independently. Another analyst implements the same brief separately; results will be compared. Do not look for or read any other implementation in this project (in particular do not read `../claude/`, `../../prelim/`, or any `*.py` outside your own directory).

## 1. Purpose
Compare input representations and classifiers for 4-class breast cancer PAM50 subtype prediction, including the GAIN-BRCA model (Patel et al., Bioinformatics Advances 2025, doi:10.1093/bioadv/vbaf116). Two evaluation designs:
- **Design A (fixed representation)**: every (representation × classifier) pair evaluated by the same outer cross-validation.
- **Design B (nested)**: for each classifier, the representation AND hyperparameters are chosen inside the inner CV of each outer training set, so the reported performance includes the selection step (no optimistic post-hoc choice of representation).

## 2. Data (read-only): `data/brca/` (project root)
All matrices: rows = features, columns = 669 patients (TCGA barcodes). Column order is identical across files; no missing values.
| file | content |
|---|---|
| `mRNA_NormCount.csv` | 24,117 genes, DESeq2-normalized counts (not log-transformed) |
| `miRNA_NormCount.csv` | 328 miRNAs, DESeq2-normalized counts; names lower case e.g. `hsa-mir-1`, `hsa-let-7a` |
| `methyl_NormBeta.csv` | 17,694 promoter CpGs, beta values in [0,1] |
| `miRNA_mRNA_interaction.csv` | columns Gene, Mirna, Score; 34,012 predicted pairs; Mirna names use mixed case e.g. `hsa-miR-1`, `hsa-let-7i5p` |
| `CpG_mRNA_interaction.csv` | columns Gene, CpG; each CpG maps to one gene |
| `dependent_variables.csv` | index = patient, column Label: 0 = Luminal A (393), 1 = Luminal B (124), 2 = HER2-enriched (38), 3 = Basal-like (114) |

**miRNA name matching**: match interaction-table miRNA names to expression names case-insensitively after removing a trailing `5p`/`3p` (with or without a preceding hyphen). Keep only pairs whose gene exists in the mRNA matrix and whose miRNA exists in the miRNA matrix; drop duplicate (gene, miRNA) pairs. Report how many pairs/miRNAs/genes remain. Keep CpG pairs whose gene and CpG both exist.

## 3. Outer splits (use exactly these)
`../splits_outer.csv` (columns patient, repeat, fold): 3 repeats × 5 stratified folds. For repeat r and fold k, the test set is the patients with (repeat = r, fold = k); the training set is all other patients. Every evaluation in Design A and Design B must use these outer splits. Inner CV: stratified 3-fold on the outer training set, with your own fixed seed.

## 4. Representations (fit every data-dependent step on training rows only — including inner-CV training rows)
Let E = mRNA counts, G = the 2,000 genes with the largest variance of log(1+E) computed on the training rows.
| code | representation |
|---|---|
| `mrna` | log(1+E) restricted to G |
| `concat` | `mrna` + log(1+miRNA) (all 328) + beta of the 2,000 CpGs with the largest variance on training rows |
| `delta` | log(1 + δ·E) on G, where for gene g and patient i: f(x) = exp(−1.5·log2(1+x)); δ1 = mean over g's matched miRNAs of f(miRNA count) (δ1 = 1 if g has none); δ2 = mean over g's CpGs of f(beta) (δ2 = 1 if none); δ = (δ1+δ2)/2. This is the GAIN-BRCA transformation with the interaction Score not used, each gene computed independently, simple average over regulators. |
| `channels` | for each gene in G three columns: log(1+E), u = mean of log(1+miRNA count) over g's matched miRNAs (0 if none), v = median beta over g's CpGs (0 if none); then drop columns that are constant on the training rows |
After building the representation, standardize each column with training-row mean/SD (for the DNN use min–max scaling fitted on training rows instead).

## 5. Classifiers
| name | specification | tuning (inner 3-fold, macro-F1) |
|---|---|---|
| `LR_paper` | scikit-learn LogisticRegression defaults (L2, C=1), one-vs-rest, no class weights | none |
| `Ridge` | multinomial logistic, L2, class_weight balanced | C ∈ {0.001, 0.01, 0.1, 1} |
| `ElasticNet` | multinomial logistic, elastic-net l1_ratio 0.5, saga, class_weight balanced | C ∈ {0.01, 0.1, 1, 10, 100} |
| `RF` | random forest, 500 trees, max_features sqrt, class_weight balanced | none |
| `XGBoost` | 300 trees, max_depth 4, learning_rate 0.1, subsample 0.8, colsample_bytree 0.5, balanced sample weights | none |
| `DNN` | Keras Sequential: Dense 300 ReLU → 100 ReLU → 25 ReLU → softmax(4); Adam; sparse categorical cross-entropy; 20 epochs; batch size 10; no class weights | none |
**GAIN-BRCA = `delta` × `DNN`.** A Python 3.11 environment with numpy, pandas, scikit-learn 1.9, xgboost 3.2, tensorflow 2.18 (CPU) can be installed from `requirements.txt` in the project root. If a TensorFlow fit fails with an "Incompatible shapes" optimizer error, compile with `jit_compile=False`, rebuild the model and retry. Use at most 4 CPU threads/processes in total (another job is running on the machine).

## 6. Metrics (per outer repeat: pool the out-of-fold predictions of all 669 patients, then compute; report mean and SD over the 3 repeats)
macro-F1, balanced accuracy, accuracy, MCC, Cohen's kappa, macro one-vs-rest AUROC, macro AUPRC (one-vs-rest average precision, averaged over classes), HER2-enriched AUPRC, multiclass log loss, multiclass Brier score (sum over classes of squared error, averaged over patients), top-label ECE with 10 equal-width bins, per-class F1.
For Design B also report, per classifier, how often each representation was selected across the 15 outer folds.

## 7. Required outputs (in your own directory)
- `results_fixed.csv`: one row per (representation, classifier, repeat) with all metrics. 4 × 6 × 3 = 72 rows.
- `results_nested.csv`: one row per (classifier, repeat) with all metrics; plus `nested_selection.csv` (classifier, outer split, chosen representation, chosen hyperparameter).
- `oof_fixed.csv` and `oof_nested.csv`: patient, repeat, fold, representation (or "nested"), classifier, true label, 4 class probabilities.
- `summary.md`: two tables (Design A: macro-F1 / macro AUROC / macro AUPRC mean ± SD for all 24 cells; Design B: all metrics per classifier) and a short interpretation.
- `ASSUMPTIONS.md`: every assumption you made, alternatives you rejected and why, warnings, convergence problems, runtime.
- All code that produced these files, runnable end to end.
