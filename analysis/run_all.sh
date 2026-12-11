#!/bin/bash
# run_all.sh - runs the whole analysis in order.
# Usage (from the analysis/ folder):  bash run_all.sh
# Needs the NHANES files in ../data (run ../data/download_nhanes.sh first), Python 3.10+ with the
# packages in ../requirements.txt, and R 4.x. Set PYTHON to use a specific interpreter, e.g.
#   PYTHON=../.venv/bin/python bash run_all.sh
# The full log goes to output/run_all.log.
set -eo pipefail
cd "$(dirname "$0")"
PY="${PYTHON:-python3}"
[ -d /opt/homebrew/bin ] && export PATH=/opt/homebrew/bin:$PATH
Rscript -e 'if (!requireNamespace("survey", quietly = TRUE)) install.packages("survey", repos = "https://cloud.r-project.org")'
mkdir -p output
step() { echo; echo "================ $1 ================"; date "+%H:%M:%S"; }
{
  step "Software versions"
  {
    echo "Run: $(date '+%Y-%m-%d %H:%M')  ($(uname -sm))"
    $PY -c "import platform, pandas, numpy, scipy, sklearn, xgboost, interpret, matplotlib, pyreadstat, docx
print('Python', platform.python_version())
for m in (pandas, numpy, scipy, sklearn, xgboost, interpret, matplotlib, pyreadstat, docx):
    print(m.__name__, m.__version__)"
    Rscript -e 'cat(R.version.string, "\nsurvey", as.character(packageVersion("survey")), "\n")'
  } | tee output/software_versions.txt
  step "01  Build analytic samples (both cycles)";            $PY 01_build_analytic.py
  step "02  Stage 1 main model: survey-weighted logistic";    Rscript 02_stage1_logistic.R
  step "03  EBM + XGBoost + model evaluation";                $PY -u 03_stage1_models.py
  step "04  Checkpoint 1: sample sizes and group counts";     Rscript 04_checkpoint1.R
  step "05  Checkpoint 2: dietary and lifestyle table";       Rscript 05_checkpoint2_diet_descriptives.R
  step "06  Stage 2: positive deviance, income, sensitivity"; Rscript 06_stage2_positive_deviance.R
  step "06b Stage 2 without energy (before/after comparison)"; Rscript 06_stage2_positive_deviance.R --no-energy
  step "07  Stage 2 figures";                                 $PY 07_stage2_figures.py
  step "08  Paper tables";                                    Rscript 08_paper_tables.R
  step "09  Paper figures (written to ../figures)";           $PY 09_paper_figures.py
  step "10  Word file of tables and figures (../reports)";    $PY 10_export_word.py
  step "11  Checks requested in the nutrition review";        Rscript 11_feedback_checks.R
  step "12  Further checks of the reference model";          $PY 12_model_checks.py
  step "ALL DONE"
} 2>&1 | tee output/run_all.log
