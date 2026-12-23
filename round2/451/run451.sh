#!/bin/bash
# 451: one case.  usage: run451.sh <APD_s> <Hs_m> <pretension_N> <h> <outdir>
set -u
TH=${T451:-1500}   # horizon (smoke tests may shorten it)
APD=$1; HS=$2; PRET=$3; H=$4; OUT=$5; D=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$OUT"; cd "$OUT"
echo "{\"APD_s\": $APD, \"Hs_m\": $HS, \"pretension_N\": $PRET, \"h\": $H}" > case.json
gcc -O3 -march=native -ffp-contract=off -o cert451 "$D/cert451.c" -lm || exit 2
python3 "$D/build451.py" "$APD" "$HS" "$PRET" model.txt | tee build.log
# pass 1: a priori error box 1 mm on both coordinates
./cert451 model.txt "$H" 1e-3 1e-3 pass1.json "$TH" 2> pass1.log; tail -2 pass1.log
python3 "$D/final451.py" model.txt pass1.json final1.json 0.005 > final1.log; r1=$?; grep -E '"verdict"|eps_q_closed|bootstrap' -A2 final1.log | head -12
if [ $r1 -ne 0 ]; then echo "pass 1 NOT CERTIFIED"; cp final1.json result.json; exit 1; fi
# pass 2: tighten the box to 1.25 x the closed bound (must close again with the new Lipschitz constants)
E0=$(python3 -c "import json;d=json.load(open('final1.json'));print(1.25*d['eps_q_closed'][0])")
E1=$(python3 -c "import json;d=json.load(open('final1.json'));print(1.25*d['eps_q_closed'][1])")
./cert451 model.txt "$H" "$E0" "$E1" pass2.json "$TH" 2> pass2.log; tail -2 pass2.log
python3 "$D/final451.py" model.txt pass2.json final2.json 0.005 > final2.log; r2=$?
if [ $r2 -eq 0 ]; then cp final2.json result.json; else cp final1.json result.json; fi
python3 -c "import json;d=json.load(open('result.json'));print(d['verdict']);print('line tension enclosures (N):',d['T_lines_enclosure_N']);print('sampled min/max (N):',d['sampled_min_max_N'])"
exit 0
