"""Study 26 (integer torus covering): exact capacity of central hyperplanes.

For K and a height H, enumerate every primitive normal a with ||a||_inf = H
(modulo sign) and count the points of D_K = {nonzero primitive x in [-K,K]^4}/{+-1}
on the hyperplane a.x = 0.  Prints the maximum and the full histogram, and writes
the incidence rows of every hyperplane with at least MINCOV points.

usage: python3 torus_capacity.py K H [MINCOV]
"""
import sys, math, itertools, numpy as np

K = int(sys.argv[1]); H = int(sys.argv[2])
MINCOV = int(sys.argv[3]) if len(sys.argv) > 3 else 3


def prim_modsign(R, exact=None):
    out = []
    for v in itertools.product(range(-R, R + 1), repeat=4):
        if exact is not None and max(abs(x) for x in v) != exact:
            continue
        if not any(v):
            continue
        g = math.gcd(math.gcd(abs(v[0]), abs(v[1])), math.gcd(abs(v[2]), abs(v[3])))
        if g != 1:
            continue
        f = next(x for x in v if x)
        if f < 0:
            continue
        out.append(v)
    return np.array(out, dtype=np.int32)


D = prim_modsign(K)
A = prim_modsign(H, exact=H)
print(f"K={K} |D_K|={len(D)}  H={H} normals={len(A)}", flush=True)

mx = 0
hist = {}
rows = []
for i in range(0, len(A), 2000):
    M = (A[i:i + 2000] @ D.T) == 0
    c = M.sum(1)
    for j in np.where(c >= MINCOV)[0]:
        rows.append((tuple(int(t) for t in A[i + j]), int(c[j])))
    for v in c:
        hist[int(v)] = hist.get(int(v), 0) + 1
    if len(c):
        mx = max(mx, int(c.max()))

print(f"RESULT K={K} H={H} max_capacity={mx} kept={len(rows)}", flush=True)
top = sorted(hist.items(), reverse=True)[:12]
print("histogram (capacity, count):", top, flush=True)
with open(f"capacity_K{K}_H{H}.txt", "w") as f:
    f.write(f"K {K} H {H} maxcap {mx} normals {len(A)}\n")
    for a, c in sorted(rows, key=lambda t: -t[1])[:5000]:
        f.write("%d %d %d %d %d\n" % (a[0], a[1], a[2], a[3], c))
