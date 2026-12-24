#!/bin/bash
# usage: run_lean.sh SRC OUT ; checks every .lean of files.txt against Mathlib v4.19.0 (prebuilt cache), then #print axioms
set -u
SRC=$(realpath "$1"); OUT=$(realpath "$2")
curl -fsSL https://raw.githubusercontent.com/leanprover/elan/master/elan-init.sh | sh -s -- -y --default-toolchain none
export PATH="$HOME/.elan/bin:$PATH"
git clone -q --depth 1 --branch v4.19.0 https://github.com/leanprover-community/mathlib4.git /tmp/m
cd /tmp/m
timeout 480 lake exe cache get || echo "CACHE_INCOMPLETE"
for n in $(cat "$SRC/../files.txt"); do
  [ -f "$SRC/$n.lean" ] || continue
  cp "$SRC/$n.lean" "./$n.lean"
  if timeout 120 lake env lean "$n.lean" > "$OUT/lean_$n.txt" 2>&1; then echo "LEAN_OK $n"; else echo "LEAN_FAIL $n"; cat "$OUT/lean_$n.txt"; fi
  { cat "$n.lean"; echo; python3 "$SRC/../axioms.py" lean "$SRC" "$n"; } > "AX_$n.lean"
  timeout 120 lake env lean "AX_$n.lean" >> "$OUT/lean_axioms.txt" 2>&1 && echo "LEAN_AXIOMS_DONE $n"
done
