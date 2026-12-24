#!/usr/bin/env bash
# Usage: run_shard.sh <spec_dir> <out_dir> <shard>   shard = r31 | seg0 .. seg7
# Works on a scratch copy of src/, so the checked-in inputs are never modified.
set -uo pipefail
SPEC=$(cd "$1" && pwd); OUT=$(mkdir -p "$2" && cd "$2" && pwd); SHARD=$3
W=$(mktemp -d); cp -r "$SPEC/src/." "$W/"; mkdir -p "$W/R31/data" "$W/R32/data"
cd "$W"; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
start=$(date +%s); deadline=$((start+840))
left(){ echo $((deadline-$(date +%s))); }
echo "shard $SHARD start $(date -u)"; python3 -c "import numpy,scipy,mpmath,platform;print(platform.python_version(),numpy.__version__,scipy.__version__,mpmath.__version__)"
# 1. Regenerate the R31 refined orbit and its certificate from the R27/R30 inputs.
timeout $(left) python3 R31/code/certify_orbit.py > "$OUT/orbit_$SHARD.log" 2>&1; echo "orbit exit $?"
cp R31/data/R31_orbit_certificate.json "$OUT/orbit_certificate_$SHARD.json" 2>/dev/null
cp R31/data/R31_refined_orbit.npz "$OUT/refined_orbit_$SHARD.npz" 2>/dev/null
if [ "$SHARD" = r31 ]; then
  # 2. Pointwise R31 receiver enclosures at 0, 1 kHz, 100 kHz, 1 MHz (book Table 1).
  timeout $(left) python3 R31/code/certify_receiver.py > "$OUT/receiver.log" 2>&1; echo "receiver exit $?"
  cp R31/data/R31_receiver_certificate.json "$OUT/" 2>/dev/null
else
  j=${SHARD#seg}
  # 3. Polynomial adjoint certificate of segment j (128 cells) and its sharp rank/ASD pass.
  timeout $(left) python3 R32/code/certify_continuum.py "$j" > "$OUT/continuum_$j.log" 2>&1; echo "continuum exit $?"
  cp R32/data/band_segment_$(printf %02d $j).json "$OUT/" 2>/dev/null
  timeout $(left) python3 R32/code/certify_continuum_sharp.py "$j" > "$OUT/sharp_$j.log" 2>&1; echo "sharp exit $?"
  cp R32/data/band_sharp_$(printf %02d $j).json "$OUT/" 2>/dev/null
fi
echo "shard $SHARD done in $(( $(date +%s)-start )) s"
