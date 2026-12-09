#!/usr/bin/env bash
# Re-runs the fast exact checks and compares each output with the saved copy in this
# repository. About 4 minutes on one core. The two long n = 2 steps (the T0 expansion and
# the AM-GM certificate, about 25 minutes together) are listed in the README.
set -u
cd "$(dirname "$0")"
pass=0; fail=0
check () {  # check <script> <saved output> [args...]   (run from code/, as the scripts expect)
  local script=$1 saved=$2; shift 2
  local out; out=$(cd code && python3 "$script" "$@" 2>&1)
  if [ "$out" == "$(cat "$saved")" ]; then
    echo "PASS  code/$script $*"; pass=$((pass+1))
  else
    echo "FAIL  code/$script $*  (output differs from $saved)"; fail=$((fail+1))
  fi
}
# n = 2: no Hopf bifurcation (steps 1, 2, 4, 5 of the proof)
check n2_positivity.py  n2_positivity_output.txt
check n2_checker.py     n2_checker_output.txt
# n = 3: certified Hopf bifurcations
check hopf3_checker.py  hopf3_supercritical_checker_output.txt  ../hopf3_supercritical_certificate.json
check hopf3_checker.py  hopf3_checker_output.txt                ../hopf3_certificate.json
check hopf3_lyapunov.py hopf3_supercritical_lyapunov_50.txt     ../hopf3_supercritical_certificate.json 50
check hopf3_lyapunov.py hopf3_lyapunov_50.txt                   ../hopf3_certificate.json 50
find . -name __pycache__ -type d -prune -exec rm -rf {} +
echo "passed $pass, failed $fail"
[ "$fail" -eq 0 ]
