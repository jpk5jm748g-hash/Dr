# Certified lower bound for the Chapter-1 jump quasipotential

Model (Chapter 1, Table 1 rates): `j = v = 1/2000, d = 1/10, u = 551/500, b = 1, c = 9, r = 1/1000`,
H(z,p) = Σ_ν ℓ_ν(z)(e^{p·ν} − 1) with the eight channels of §21.

    W = inf { I_T(φ) : T>0, φ(0)=z₊, φ(T) ∈ {x=y} },   z₊ = (0.99974993748, 0.00025006253)

**Result.**  `0.406683 < W < 0.42161199`  (published: `0.10649345 < W < 0.42161199`).
The upper bound is the archived eighteen-segment path certificate, unchanged.
The lower bound is new: a factor 3.82 improvement; the enclosure width falls 0.3151 → 0.0149.

## Method
Subsolution duality in band form (Lemma C.10 of Appendix C.3):
if U ∈ C¹(B), U(z₊)=0, U ≥ c₁ on the outer boundary of B and on the diagonal, and
H(z,∇U(z)) ≤ 0 on the band R = {ε ≤ U ≤ c₁−ε}, then W ≥ c₁ − 2ε.

U is a tensor-product uniform cubic B-spline in the chart x = 2.5 ξ, y = 1.3(e^{3.5η}−1)/(e^{3.5}−1)
on a 140×84 mesh (12441 coefficients, `tools/certified_U_140x84.npy`).

## Files
| file | role |
|---|---|
| `tools/sub.py` | model, B-spline bases, gradient/value matrices, cell tables |
| `tools/qp3.c` | 16-neighbour Dijkstra on the Finsler metric θ (candidate generation only) |
| `tools/repair3.py` | projection of a smoothed HJB solution into `H + κ|p|² ≤ 0` |
| `tools/repair4.py` | projection into the band constraint `H ≤ −m₀` |
| `tools/verify3.py` | per-cell derivative bounds; exact maximisation of Σ ℓ_ν(z) Ê_ν over a box |
| `tools/verify4.py` | adaptive interval verification (the proof-carrying step) |

Candidate generation (Dijkstra, smoothing, projection) is numerical and carries no weight in
the proof; only the final check does.

## Reproducing the certificate
```bash
python3 -I tools/verify4.py tools/certified_U_140x84.npy 140 84 0.0025 16 5
```
Expected output:
```
diag 0.411683 ring 0.438252 c1 0.411683 eps 0.0025 m 16
  level 0: boxes   3010560  failing   171123  worst 1.149e-02
  level 1: boxes   2737968  failing   537822  worst 9.919e-04
  level 2: boxes   8605152  failing   236145  worst 1.242e-04
  level 3: boxes   3778320  failing        0  worst -6.823e-05
CERTIFIED  W >= 0.406683
```
Runtime ≈ 10 min on two cores, ≈ 6 GB peak. A coarser certificate
(`certified_U_100x60.npy`, 100×60, ε = 0.004) gives `W ≥ 0.397691` in about 3 minutes.

The last line of the verification is the proof obligation: every sub-box meeting the band has a
rigorously enclosed `H ≤ −6.8·10⁻⁵`, eleven orders of magnitude above the double-precision
rounding level of the evaluation.

## Suggested CI
`.github/workflows/qp-lower-bound.yml` can run the coarse certificate on every push
(3 min, 2 GB) and the fine one on a schedule.
