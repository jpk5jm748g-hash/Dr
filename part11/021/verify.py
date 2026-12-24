# Collect all shard outputs; report min log2(rop) per instance and flag anything below 128.
import json, glob, collections
best = collections.defaultdict(lambda: (1e9, None)); n = 0
for f in glob.glob("results/**/out_*.json", recursive=True):
    d = json.load(open(f)); n += 1
    for a, v in d["result"].items():
        x = float(v["log2_rop"])
        if x < best[d["instance"]][0]: best[d["instance"]] = (x, a)
print("shards read:", n)
for k, (x, a) in sorted(best.items()):
    print(f"{k:12s} min log2 rop = {x:7.2f} ({a})  {'BELOW 128' if x < 128 else 'ok'}")
