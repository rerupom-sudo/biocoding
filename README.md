# BRCA 캡스톤

TCGA-BRCA 669명의 mRNA·miRNA·CpG 메틸화 데이터를 이용해 PAM50 유방암 아형 네 가지를 분류하고, GAIN-BRCA 재현과 멀티오믹스 입력 표현 및 분류기를 비교한 연구다. 고정 표현 비교와 중첩 교차검증을 수행했으며 조절 연결의 가정, R7 채널 표현과 변수 선택 안정성도 점검했다.

## 학생용 BRCA 대시보드

[BRCA_subtype_dashboard_student_model_comparison.html](BRCA_subtype_dashboard_student_model_comparison.html)을 내려받아 브라우저에서 연다. CSS, JavaScript, 화면용 집계 결과는 HTML에 포함되어 있어 별도 서버나 설치가 필요 없다.

```sh
open BRCA_subtype_dashboard_student_model_comparison.html
```

아형 분류 탭에는 브라우저 추론용 모델과 여러 표본의 평균으로 만든 가상 사례가 내장되어 있다. 모형 비교 화면을 다시 생성할 때는 연구 환경에서 `python prelim/25_dashboard_build_comparison.py`를 실행한다. 이 단계는 Node.js와 저장된 분할·OOF 예측 및 실험 결과가 필요하다. 배포 HTML을 여는 데는 이 파일들이 필요 없다.

## 폴더와 출처

| 경로 | 내용 |
| --- | --- |
| `prelim/` | Python 예비 분석과 R 그림 코드, 실험 설정 `config_brca.yaml` |
| `prelim/dashboard/`, `prelim/25_dashboard_build.py` | 교수님 제공 대시보드 원본 UI·공용 계산 엔진·검증 코드와 빌더 |
| `prelim/dashboard_student/`, `prelim/25_dashboard_build_student.py` | 학생이 추가한 화면 레이아웃·상호작용·가정 점검 표시와 별도 빌더. 교수님 계산 엔진과 검증 코드를 공유한다. |
| `prelim/presentation/`, `prelim/26_present_build.py` | 발표 자료 템플릿·빌더 |
| `notebooks_R/` | R 분석 노트북 9권, Python 부록 1권, 원본 스크립트와 공용 R 함수 |
| `compare/20261028_nested_cv/` | 중첩 CV 비교 분석 구현·방법·집계 결과 |
| `prelim/results/brca_prelim/`, `notebooks_R/output/` | 저장된 실제 분석의 집계표·그래프·완성 HTML 결과 뷰어 |

## 실제 결과와 예시

[완성된 집계 결과 뷰어](prelim/results/brca_prelim/report.html)를 내려받아 브라우저에서 열면 성능표, 혼동행렬, ROC 등을 볼 수 있다. 모델 파일이나 별도 설치가 필요 없다. R 분석에서 XGBoost의 평균 macro-F1은 [중첩 비교](notebooks_R/output/tables/04_nested_metrics.csv)에서 0.864, [R7 확장](notebooks_R/output/tables/05_r7_metrics.csv)에서 0.876이었다. 각 표의 평가 설정은 해당 노트북에서 확인할 수 있다.

원본·학생용 대시보드의 가상 환자 6건은 원자료를 평균해 구성한 시연용 입력이다. 기존 소스 배포에는 이 시연 데이터와 학습 모델을 별도 파일로 제공하지 않았다. 로컬 대시보드에서 가상 사례에 대한 예측과 실제 연구의 교차검증 집계 결과는 별도로 표시된다.

## 환경

Python 3.11, R 4.3 이상, Node.js가 필요하다. 저장된 예비 분석의 Python은 3.11.3이었다. Python 의존 목록은 `requirements.txt`, R 의존 목록은 `notebooks_R/install_packages.R`에 있다. 패키지 목록은 전체 환경의 버전 잠금 파일이 아니다.

```sh
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
Rscript notebooks_R/install_packages.R
```

## 연구실에서 받아 둘 자료

| 저장 위치 | 준비 방법 |
| --- | --- |
| `data/brca/` | [Zenodo 15175435](https://doi.org/10.5281/zenodo.15175435)에서 `mRNA_NormCount.csv`, `miRNA_NormCount.csv`, `methyl_NormBeta.csv`, `dependent_variables.csv`, `CpG_mRNA_interaction.csv`, `miRNA_mRNA_interaction.csv`를 받아 원래 파일명으로 둔다. |
| `compare/20261028_nested_cv/splits_outer.csv` | 연구실의 기존 외부 CV 분할을 같은 경로에 둔다. 동일한 분할과 데이터 열 순서가 재현에 필요하다. |
| `notebooks_R/input/` | 기존 분할과 데이터가 있으면 아래 분할 변환 도구로 만든다. 기존 연구실 버전의 `splits_outer_rows.csv`, `splits_inner_rows.csv`, `stability_subsamples_rows.csv`, `shuffle_perms.json`을 받아도 된다. |
| `notebooks_R/cache/`, `notebooks_R/output/models/` | 저장된 실행을 재현할 팀원은 승인된 내부 사본을 받는다. 캐시가 없으면 해당 노트북의 `RUN`을 켜고 선행 단계를 실행한다. |
| `prelim/results/brca_prelim/`, `compare/20261028_nested_cv/claude/` | 분석 재현과 그림 재생성에는 원래 상대 경로에 저장된 OOF 예측, `splits.csv`, 학습 로그와 단계별 중간 결과가 필요하다. 예시는 Python의 `oof_predictions*.csv`, `glasso/oof*.csv`, `gainl/oof.csv`, `assump_pairs_*.csv.gz`, 비교 분석의 `oof_fixed.csv`, `oof_nested.csv`, `nested_selection.csv`다. |
| `prelim/results/brca_prelim/dashboard/data.json` | 연구실에서 다음 UI 빌드에 필요한 기존 파일을 받는다. 학습 모델과 시연 입력이 함께 내장되어 있다. |

환자별 데이터·분할·예측, 별도 학습 모델 파일, 캐시, 노트북 출력, 인증 정보, 가상환경 및 중복 ZIP은 공유본에서 제외했다. 노트북에는 소스만 남겼다.

## 분석 실행 순서

1. 저장소 루트에서 `python prelim/01_data_check.py`로 입력을 점검한다. 예비 분석은 `02_run.py`(기본 비교) → `03_ann.py`, `09_panel.py`(추가 모델) → `04_stats.py`(집계) 순으로 실행한다. 이 네 스크립트에는 `prelim/config_brca.yaml`을 인자로 준다. 가정 점검과 추가 대비, 그림 스크립트의 입력 및 출력은 각 파일의 첫 주석을 참고한다.
2. 공통 분할로 중첩 비교를 재현할 때는 `compare/20261028_nested_cv/brief.md`의 평가 설계와 해당 폴더의 `run_all.sh` 또는 `codex/run_full.sh`를 참고한다. Python R7 확장은 `prelim/17_group_lasso.py` → `18_xgb_shap.py`, `19_gainl.py`, `20_stability.py` → `21_glasso_summary.py`, `23_r7_metrics_panel.py` 순이다.
3. R 쪽은 저장소 루트에서 `mkdir -p notebooks_R/input` 후 `python notebooks_R/tools/export_splits.py`로 변환한다. Jupyter에서 작업 디렉터리를 `notebooks_R/`로 두고 **00 → 01 → 02 → 03 → 05 → 06 → 04 → 07 → 08** 순으로 연다. 캐시가 없으면 해당 노트북의 실행 스위치를 켠다. `A1` Python 부록은 Python 분석 결과를 읽으므로 선행 결과를 준비한 뒤 실행한다. 공개된 표와 그림을 보는 데는 이 계산이 필요 없다.

## 교수님 UI와 학생용 UI 열기

승인된 `data.json`을 위 경로에 둔 후, 저장소 루트에서 원하는 빌더를 실행한다. Node.js가 PATH에 있어야 한다.

| UI | 빌드 명령 | 브라우저에서 열 파일 (`prelim/results/brca_prelim/dashboard/` 아래) |
| --- | --- | --- |
| 교수님 원본 | `python prelim/25_dashboard_build.py v1` | `BRCA_subtype_dashboard_v1.html` |
| 학생용 | `python prelim/25_dashboard_build_student.py` | `BRCA_subtype_dashboard_student.html` |

UI 빌더는 저장된 자료로 HTML을 조립하고 가상 사례를 검증한다. 학생용 가정 점검의 일부 지표에는 `assump_A3_elasticity.csv`, `assump_A4_r2.csv`, `oof_predictions.csv`, `oof_predictions_e3.csv`, `oof_predictions_e6.csv`가 쓰인다. OOF 파일이 없으면 해당 지표는 미검증으로 표시된다. 기존 `data.json`이 있는 팀원은 `24_dashboard_data.py`를 실행할 필요가 없다. 24번은 데이터 생성 중 모델을 학습한다.
