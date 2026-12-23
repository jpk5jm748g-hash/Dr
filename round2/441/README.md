# 441 — certified maximum core field at 149, 149.5, 150, 150.5 and 151 K

**What is certified.** For each listed temperature T (an exact decimal), the round-2 time-map certificate of the
R20/R23 one-dimensional incomplete-ionisation p-i-n equilibrium (R22 total thickness 51.84241765564262 µm) is run
unchanged: it pins C* ∈ (C−, C+) from certified signs h(C−) > 0 > h(C+) of the core-time defect, encloses φ1*, φ2*,
and gives a two-sided enclosure of max_core |E| (attained at the donor-side core edge).

**Scope.** These are point certificates at the five temperatures. They do not by themselves cover every T in the
continuum [149, 151] K (that would need a bound on the T-dependence, which is not in the available material).

**Rigour label: interval (50-digit Decimal).** Correctly rounded Decimal + − × / sqrt exp ln (the round-1/2
assumption), 1e-25 relative widening and margins; convexity/concavity of each quadrature cell certified from monotone
bounds of G, G', G''. The float code (`e441f.py`, `e441g.py`, `findC.py`) only proposes C− , C+ and φ guesses; it is
not part of the proof.

**Runtime.** About 1 min per temperature.

**Acceptance (`verify.py T`).** `f441_T<T>.json` exists, both sign certificates passed (asserted in f441.py),
and the enclosure is ordered.

**Local result (T = 149 K):** max core |E| ∈ [374613.476, 374613.749] V/m, C* ∈ (2.65300e8, 2.65450e8).
(Round 2 at 150 K: [376106.630, 376106.811] V/m.)
