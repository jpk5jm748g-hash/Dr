"""Study 26: build the covering instance for D_K and all primitive normals of height <= HMAX.

Writes sets.bin, the input of torus_cover.c:
   int32 NP, int32 NS, int32 height[NS], int32 capacity[NS], uint64 bitset[NS][ceil(NP/64)]

usage: python3 torus_sets.py K HMAX [MINCOV]
"""
import sys, math, itertools, struct
import numpy as np

K = int(sys.argv[1]); HMAX = int(sys.argv[2])
MINCOV = int(sys.argv[3]) if len(sys.argv) > 3 else 3


def prim(R, exact=None):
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


D = prim(K)
NP = len(D); W = (NP + 63) // 64; pad = W * 64 - NP
print(f"|D_{K}| = {NP}", flush=True)

heights, caps, rows = [], [], []
for H in range(1, HMAX + 1):
    A = prim(H, exact=H)
    mx = 0
    for i in range(0, len(A), 2000):
        M = (A[i:i + 2000] @ D.T) == 0
        c = M.sum(1)
        for j in np.where(c >= MINCOV)[0]:
            B = np.concatenate([M[j].astype(np.uint8), np.zeros(pad, dtype=np.uint8)])
            rows.append(np.packbits(B, bitorder='little').view('<u8'))
            heights.append(H); caps.append(int(c[j]))
        if len(c):
            mx = max(mx, int(c.max()))
    print(f"H={H} normals={len(A)} max_capacity={mx} kept={len(rows)}", flush=True)

S = np.array(rows, dtype='<u8')
with open("sets.bin", "wb") as f:
    f.write(struct.pack('<ii', NP, len(S)))
    f.write(np.array(heights, dtype='<i4').tobytes())
    f.write(np.array(caps, dtype='<i4').tobytes())
    f.write(np.ascontiguousarray(S).tobytes())
print(f"wrote sets.bin with {len(S)} hyperplanes, {W} words per row", flush=True)
