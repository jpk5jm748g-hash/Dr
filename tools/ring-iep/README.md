# Eight-node ring inverse eigenvalue problem: executed feasibility counts

K(d) = diag(d) + E, E the 8-cycle with entries −1/8; b_i = (i+1)²;
G_ij = 2^(−2·dist_C8(i,j)²)  (row sum 6476038145/2³², matching §21);
P = { u : ‖u‖∞ ≤ 8, d = b + Gu, d_i ≥ 3 }.

`N(s)` counts distinct real feasible diagonals with spectral moment vector `s`.
Chapter 17 §54.1 expresses it as 3¹⁸ Hermite signatures on a 40320-dimensional
algebra — exact but not executable. For separated spectra (min gap > 2ε = 1/2)
the fibre is parametrised by permutations (§33 contraction), so

    N(s) = #{ π ∈ S₈ : d^π ∈ P },

which is 8! contractions and 18 affine tests — about 10⁶ operations.

* `iep2.py`  — Weyl prefilter + contraction solve + feasibility count; prints the
  label table along the segment from λ(K(b)) to the §33-excluded target
  (4,9,16,25,36,49,64,91).
* `walls.py` — bisects the two walls and names the binding constraint.

Executed result: N = 2 at λ(K(b)) (identity command u = 0 and the transposition
(1 2)); N drops to 1 at t = 0.694276701220 and to 0 at t = 0.860380101093, both
times because a solution reaches the command-box face u₈ = 8; N = 0 at the
excluded target, reproving its exclusion without resultants or CAD.
