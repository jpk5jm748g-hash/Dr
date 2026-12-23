# 156 — singular-cell (static 1/d) Galerkin diagonal entry, n = 128 (and 256, 512) φ-subintervals

**What is certified.** The (0,0) Galerkin diagonal entry `2π ∫_0^{2π} a ρ(φ) I(φ) dφ` of the static singular cell
(circular torus R = 27 mm, a = 1 mm, N = 4096 cells, h = π/N) is enclosed using the round-2 algorithm of `s156c.py`
(unchanged) with n φ-subintervals instead of 64. The mode-remainder bounds for (m,q) = (1,1), (8,8), (48,48) are
recomputed in the merge step. Entries with m ≠ m' vanish exactly (round-2 text).

**Not included: q-off-diagonal (oscillatory) entries.** `s156c.py` only implements diagonal entries; the oscillatory
off-diagonal quadrature is not in the available code, so it is not run here.

**Rigour label: exact** (rational arithmetic; π enclosed by [3.14159265358979, 3.14159265358980]; ln by atanh series
with tail; isqrt square roots). The only change from round 2: after each subinterval the running sums are rounded
outward (lower sum down, upper sum up) to denominator 10^60, which keeps the fractions small and is rigorous.

**Runtime.** n = 128: about 25 s on 2 cores locally (16 shards). n = 512: a few minutes per shard at most.

**Acceptance (`verify.py n K dir`).** Every subinterval j = 0..n−1 present exactly once across shards, lower ≤ upper,
and the enclosure is not wider than the round-2 n = 64 enclosure [1.2941694495e-9, 1.3026862717e-9] m³.

**Local result (n = 128, smoke test of the full run):** (0,0) entry ∈ [1.2962676255e-9, 1.3005776686e-9] m³
(width 4.31e-12, half the n = 64 width).

**Output.** `cert-156-n<n>-merge/merged_156.json` and the merge log.
