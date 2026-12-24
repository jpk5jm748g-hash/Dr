#!/bin/bash
# usage: run_coq.sh SRC OUT ; compiles every .v of files.txt in order with coqc, then prints the axioms of every lemma
set -u
SRC=$(realpath "$1"); OUT=$(realpath "$2")
for n in $(cat "$SRC/../files.txt"); do
  [ -f "$SRC/$n.v" ] || continue
  if coqc -Q "$SRC" AMS "$SRC/$n.v" > "$OUT/coq_$n.txt" 2>&1; then echo "COQ_OK $n"; else echo "COQ_FAIL $n"; cat "$OUT/coq_$n.txt"; fi
done
python3 "$SRC/../axioms.py" coq "$SRC" > "$SRC/AXQ.v"
coqc -Q "$SRC" AMS "$SRC/AXQ.v" > "$OUT/coq_axioms.txt" 2>&1 && echo "COQ_AXIOMS_DONE"
