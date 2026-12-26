#!/bin/sh
# From the repository root or the extracted study.
set -eu
D="${1:?Supply the private input directory}"
O="${2:?Supply a new output directory}"
P=experiments/third-listener
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir "$O"
python3 "$P/test_methods.py"
for analysis in social social_checks sources norway events peaks audit
do
  python3 "$P/$analysis.py" "$D" > "$O/$analysis.txt"
done
