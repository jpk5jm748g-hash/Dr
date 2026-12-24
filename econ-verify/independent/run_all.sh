#!/usr/bin/env bash
# Proves the 33 statements of Chapter 58. Needs g++ (with quadmath), Python 3 and NumPy. Takes about half a minute.
set -euo pipefail
cd "$(dirname "$0")"; mkdir -p results bin
for p in test_tools yearly_actions optima minimum_dose feasibility contraction tax_gap model_growth lasting_growth; do
  g++ -O2 -ffp-contract=off -std=gnu++17 -w -include cstring $p.cpp -o bin/$p -lquadmath
  ./bin/$p data/sectors.csv | tee results/$p.txt
done
python3 compare_model.py | tee results/compare_model.txt; rm -f model_points.csv
python3 exact_checks.py data/sectors.csv data/gdp.csv | tee results/exact_checks.txt
python3 harmonic_forecast.py data/gdp.csv data/harmonic_archived.json | tee results/harmonic_forecast.txt
if grep -lE "OPEN|FAIL|closed 0|OPEN|hold 0|done 0|FAILED" results/*.txt; then echo "a check failed"; exit 1; fi
echo "all checks hold"
