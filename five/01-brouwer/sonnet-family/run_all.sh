#!/bin/bash
# Reproduce every computational check cited in paper.md.  Writes logs/*.log.  Total time ~1 min.
set -e
cd "$(dirname "$0")"
mkdir -p logs
{
  echo "certified.json sha256: $(shasum -a 256 ../certified.json | cut -d' ' -f1)"
  echo "runs files: $(ls ../runs/*.json | wc -l | tr -d ' ')"
  python3 --version
  python3 -c "import numpy, sympy, mpmath; print('numpy', numpy.__version__, 'sympy', sympy.__version__, 'mpmath', mpmath.__version__)"
} 2>&1 | tee logs/environment.log
python3 symbolic_blocks.py       2>&1 | tee logs/symbolic_blocks.log
python3 verify_spectrum.py       2>&1 | tee logs/verify_spectrum.log
python3 tight_threshold.py       2>&1 | tee logs/tight_threshold.log
: > logs/exhaustive_small.log
: > logs/classify_extremal.log
for n in 5 6 7 8; do
  python3 exhaustive_small.py $n 20 2>&1 | tee -a logs/exhaustive_small.log
  python3 classify_extremal.py $n    2>&1 | tee -a logs/classify_extremal.log
done
python3 decompose_certified.py   2>&1 | tee logs/decompose_certified.log
python3 old_snapshot_check.py    2>&1 | tee logs/old_snapshot_check.log
python3 check_runs.py            2>&1 | tee logs/check_runs.log
python3 gadget_calculus.py       2>&1 | tee logs/gadget_calculus.log
echo "ALL CHECKS PASSED" | tee logs/DONE.log
