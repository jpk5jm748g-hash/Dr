# 441 point-certificate grid 149.0, 149.1, ..., 151.0 K (round2e item 441g)

Code: the decimal interval version (`c441i.py`, `d441i.py`, `f441i.py`: 50-digit Decimal with ROUND_FLOOR/ROUND_CEILING,
exp/ln/sqrt widened by ten ulps; no margin argument), float `findC.py`/`e441*.py` only propose C± and φ guesses.
One job per (T, sign): `pt441.sh pos|neg` (~12 min); `merge441.py` runs `f441i.py` on both halves and writes
`grid_441.json`. These are POINT certificates; they do not certify the continuum between grid points.

**Why no band certificate.** A band over [T_a, T_b] needs either a bound on the T-dependence (Lipschitz/monotone
argument; none is available in the material) or an interval-in-T evaluation. The latter was tested with `T` an
interval in `c441i.py`: for T ∈ [149, 149.01] the enclosures widen to relative width 3.2e-3 (n_i), 1.5e-4 (φ_R) and
5.7e-3 (n(0.48)), against a certified core-time margin of only 8.6e-5 relative (4.4e-9 m of L_c); at width 1e-4 K the
widths are 3.2e-5..5.7e-5, i.e. about 2e4 subintervals × 2 jobs of 12 min. Float sensitivities (e441g):
dC*/dT ≈ −1.83e6 per K, ∂h/∂T ≈ −1.67e-7 m per K. A mean-value (first-order Taylor in T) form would reduce the width
to O(w^2) and make w ≈ 0.01 K feasible; it is not implemented here.
