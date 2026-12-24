"""Shard list: delays (microseconds) x log-spaced omega slices of [1, 1e9] rad/s."""
import math, json, sys
TAUS_US = [5.25, 5.5, 5.6, 5.65]
NW = 48
def slices():
    # dense log slices in [1e3, 1e7], plus two end slices
    edges = [1.0, 1e3] + [10 ** (3 + 4 * k / (NW - 2)) for k in range(1, NW - 2)] + [1e7, 1e9]
    return list(zip(edges[:-1], edges[1:]))
def shards():
    return [(t, a, b) for t in TAUS_US for (a, b) in slices()]
if __name__ == "__main__":
    if sys.argv[1:] == ["matrix"]:
        print(json.dumps({"i": list(range(len(shards())))}))
    else:
        t, a, b = shards()[int(sys.argv[1])]
        print(f"{t*1e-6!r} {a!r} {b!r}")
