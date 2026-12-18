#!/usr/bin/env bash
# 创建并注册 notebook 运行环境（conda env: py-bio）
set -euo pipefail
cd "$(dirname "$0")"
conda env create -f environment.yml
"$(conda run -n py-bio which python)" -m ipykernel install --user \
    --name py-bio --display-name "Python (bio)"
echo "完成。运行 notebook: python -m jupyter nbconvert --to notebook --execute --inplace notebook/paper_repro.ipynb --ExecutePreprocessor.kernel_name=py-bio"
