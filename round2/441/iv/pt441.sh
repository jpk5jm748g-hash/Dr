#!/bin/bash
# one half of a 441 point certificate: T441=<K> ./pt441.sh pos|neg OUTDIR     (decimal interval version, ~12 min)
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"; want=$1; mkdir -p "$2"; out="$(cd "$2" && pwd)"   # absolute: the script cd's into a temp dir
w=$(mktemp -d); cp "$here"/*.py "$w"/; cd "$w"
python3 findC.py
if [ "$want" = pos ]; then C=$(python3 -c "import json;print(json.load(open('findC.json'))['Clo'])")
else C=$(python3 -c "import json;print(json.load(open('findC.json'))['Chi'])"); fi
timeout 900 python3 d441i.py "$C" "$want" | tee d441i_$want.out
mkdir -p "$out"; cp d441i_$want.json "$out/d441i_${want}_T${T441}.json"; cp findC.json "$out/findC_${want}_T${T441}.json"
