"""Shard list: delays (microseconds) x omega slices of [1, 1e9] rad/s, refined near the critical band 1e5..2.5e5."""
import json, sys
TAUS_US = [5.655, 5.66, 5.663]
def slices():
    edges = [1.0, 1e3]
    edges += [10 ** (3 + 2 * k / 20) for k in range(1, 20)]          # 1e3 .. 1e5, 20 slices
    edges += [1e5 + (1.5e5) * k / 40 for k in range(0, 41)][0:]      # 1e5 .. 2.5e5, 40 slices
    edges = sorted(set(edges))
    edges += [10 ** (5.39794 + (9 - 5.39794) * k / 18) for k in range(1, 18)] + [1e9]
    return list(zip(edges[:-1], edges[1:]))
def shards():
    return [(t, a, b) for t in TAUS_US for (a, b) in slices()]
if __name__ == "__main__":
    if sys.argv[1:] == ["matrix"]:
        print(json.dumps({"i": list(range(len(shards())))}))
    else:
        t, a, b = shards()[int(sys.argv[1])]
        print(f"{t*1e-6!r} {a!r} {b!r}")
