#!/bin/bash
# usage: run_shard.sh INDEX OUTDIR ; internal deadline 15 min (900 s), partial result saved
set -u
i=$1; out=$2; mkdir -p "$out"
read tau wlo whi < <(python3 shards.py "$i")
./b8delay "$tau" "$wlo" "$whi" 90 0 840 > "$out/shard_$i.json" 2> "$out/shard_$i.err" || true
cat "$out/shard_$i.json"
