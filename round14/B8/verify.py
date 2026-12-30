"""Merge shard results. For each delay: PASS iff all omega slices complete with zero failures
and the tail checks (omega in [0,1] and omega >= 1e9) pass. Prints the largest certified delay."""
import json, glob, sys, subprocess, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from shards import shards, TAUS_US
d = sys.argv[1] if len(sys.argv) > 1 else "results"
res = {}
for f in glob.glob(os.path.join(d, "**", "shard_*.json"), recursive=True):
    i = int(os.path.basename(f)[6:-5])
    try:
        res[i] = json.load(open(f))
    except Exception:
        res[i] = None
S = shards(); best = None; lines = []
for t in TAUS_US:
    idx = [k for k, s in enumerate(S) if s[0] == t]
    ok = True; missing = 0; fails = 0; inc = 0
    for k in idx:
        r = res.get(k)
        if r is None: ok = False; missing += 1; continue
        if r["fails"]: ok = False; fails += r["fails"]
        if not r["complete"]: ok = False; inc += 1
    tail = subprocess.run(["./b8delay", repr(t * 1e-6), "1", "1e9", "60", "1"], capture_output=True, text=True)
    tj = json.loads(tail.stdout); ok = ok and tj["tails_ok"]
    lines.append(f"tau={t} us: {'PASS' if ok else 'NOT CERTIFIED'} (missing {missing}, failed cells {fails}, incomplete {inc}, tails {tj['tails_ok']})")
    if ok: best = t
print("\n".join(lines))
print("largest certified delay (us):", best if best is not None else "none above 5.0 (5.0 certified locally)")
open(os.path.join(d, "verify.txt"), "w").write("\n".join(lines) + f"\nlargest certified delay (us): {best}\n")
