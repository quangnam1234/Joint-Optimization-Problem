#!/bin/bash
# Full reproduction run. Launch detached:
#   nohup setsid bash scripts/run_all.sh > logs/run_all.log 2>&1 < /dev/null &
# Each job writes results/raw/<job_id>.json once (finished jobs are skipped on re-run).
set -u
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
NPROC=${NPROC:-14}
PY=.venv/bin/python
mkdir -p logs/jobs results/raw
echo "$(date '+%F %T') START  nproc=$NPROC  src_hash=$($PY -c 'import sys;sys.path[:0]=["experiments"];import run_job;print(run_job.src_hash())')"
$PY tests/run_tests.py > logs/tests.log 2>&1 || { echo "TESTS FAILED - abort"; exit 1; }
echo "$(date '+%F %T') tests: $(tail -1 logs/tests.log)"
$PY experiments/make_jobs.py
cat jobs/jobs.txt | xargs -P "$NPROC" -I{} bash -c '
  args="{}"; id=$(echo "$args" | sed "s/--//g; s/ \+/_/g")
  t0=$(date +%s); .venv/bin/python experiments/run_job.py $args > "logs/jobs/$id.log" 2>&1; rc=$?
  echo "$(date "+%F %T") exit=$rc $(( $(date +%s) - t0 ))s $args"'
echo "$(date '+%F %T') jobs finished: $(ls results/raw/*.json | wc -l) result files"
if [ -f experiments/make_figures.py ]; then
  $PY experiments/make_figures.py > logs/figures.log 2>&1 && echo "$(date '+%F %T') figures done"
fi
echo "$(date '+%F %T') ALL_DONE"
