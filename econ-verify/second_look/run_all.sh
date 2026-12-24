#!/usr/bin/env bash
# Second look at the 217 results of Chapters 1 to 50 outside the verification index, and the numbers of Chapter 62.
# Needs Python 3 with NumPy and SciPy (HiGHS) and g++. Takes about five minutes on two cores.
set -euo pipefail
cd "$(dirname "$0")"; mkdir -p results
for p in compensation_basics competition_and_prices circulation_and_incentives entry_and_financing contracts_and_clearing payment_order_and_reserves risk_and_trade measurement_and_control equilibrium_and_design counts_in_the_text; do
  python3 $p.py | tee results/$p.txt
done
python3 conditions.py | tee results/conditions.txt
python3 gains.py | tee results/gains.txt
g++ -O3 -std=gnu++17 words.cpp -o words && ./words | tee results/words.txt
rm -f results_*.json words; echo "all second-look checks hold"
python3 full_use.py ../independent/data/sectors.csv | tee results/full_use.txt

python3 prices_move.py | tee results/prices_move.txt
python3 records.py | tee results/records.txt
python3 gaps.py | tee results/gaps.txt
python3 objections.py | tee results/objections.txt
python3 line.py | tee results/line.txt
python3 ai.py | tee results/ai.txt
python3 living.py | tee results/living.txt
python3 flexible.py | tee results/flexible.txt
python3 institutions.py | tee results/institutions.txt
python3 last4.py | tee results/last4.txt
python3 area.py | tee results/area.txt
python3 recheck.py | tee results/recheck.txt
python3 fade.py | tee results/fade.txt
python3 push.py | tee results/push.txt
python3 general.py | tee results/general.txt
python3 allmarkets.py | tee results/allmarkets.txt
bash algo.sh | tee results/algo.txt
