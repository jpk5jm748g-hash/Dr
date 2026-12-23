#!/bin/bash
# usage: T441=<kelvin> ./run.sh      (runs in this directory)
set -euo pipefail
cd "$(dirname "$0")"
python3 findC.py | tee findC.log
CLO=$(python3 -c "import json;print(json.load(open('findC.json'))['Clo'])")
CHI=$(python3 -c "import json;print(json.load(open('findC.json'))['Chi'])")
python3 d441.py "$CLO" pos | tee d441_pos.out
python3 d441.py "$CHI" neg | tee d441_neg.out
python3 f441.py | tee f441.out
