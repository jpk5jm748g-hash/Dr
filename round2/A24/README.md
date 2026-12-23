# A24: half-power connectedness for the whole 37-variable box (211), frozen 52-rail core

**Claim certified (if green):** for every point of box (211) (|δf_j| ≤ 0.001 MHz, |δt_j|, |δκ| ≤ 1e-5 relative,
Q_j ∈ [40000, 65000]) the half-power set H = {f : |S21|² ≥ peak²/2} of the R19 front + frozen core
(`r19_design.core_s`) is one interval.
**Proof structure:** outside W = [f0 − 25.72, f0 + 26.11] MHz, |S21|² < 0.9441²/2 for any passive rear (Theorem I.A24);
the core is passive (`psd24.py`: Re(LIN) SPD by exact rational LDLᵀ; every branch impedance has Re ≥ 0). Inside W the
axis is covered by cells, each evaluated with all 37 parameters as intervals:
front via the resolvent identity of Theorem 55 (A = A0 + E, |A^{-1} − A0^{-1}| ≤ (I − M)^{-1} M B, verified A0^{-1}),
d/df A^{-1} = −2πi A^{-2}; core (52×52 complex nodal solve) and its f-derivative by a verified preconditioned solve
(`a24c check`: agrees with the author's core_s to 2e-14). Labels: O (sup g < p0²/2, p0 = certified lower bound of
|S21(f0)| = 0.94612 > 0.9441), IN (inf g ≥ THR = 0.455, and every cell has sup g ≤ 2·THR ⇒ peak²/2 ≤ THR),
T+ (Re S21'/S21 > 0), T− (< 0). `merge24.py` requires [O|T+]* IN+ [O|T−]* over the whole window ⇒ H connected.
Note: the response has two in-band dips (inf g ≈ 0.4684 near −11.15 MHz, ≈ 0.4577 near +11.2 MHz) just above
peak²/2 ≤ 0.4513, hence THR = 0.455 and fine cells there.
**Sharding:** 1024 window pieces (exact decimals), 4 per job in parallel, 8-min deadline each.
**Local smoke:** pieces 0–1 (O), piece 727 (right dip, IN, 15 s), [−12.6, −12] (T+ then IN, 49 s); core check OK.
Constants: `extract24.py` (author's modules, binary64) → `core24.json` → `mkheader24.py` → `core24.h`.
