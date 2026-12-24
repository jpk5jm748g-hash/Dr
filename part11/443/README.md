# Part 11, item 443 (Wardenclyffe study R5/R6): interval enclosure of the Sommerfeld port integrals

Manuscript item (book p. 5382): the R5/R6 100 kHz values "are reproducible with the supplied
double-precision script but are not certified using outward-rounded interval quadrature of the
original Sommerfeld integral" (also p. 5380).

What the job does. `sommerfeld_arb.py` evaluates Eq. (60) (p. 5379) for Z11 and Z21(D),
D = 5, 10, 20, 40 m, with the R5 data of p. 5379 (f = 100 kHz, s = 1 m, 2 <= z <= 12 m,
(10, 0.001 S/m, 20 m), (15, 0.02 S/m)), by Arb's rigorous integrator (`acb.integral`,
python-flint), split exactly as in the manuscript: q = k0 sin(theta) below the light line,
q^2 = k0^2 + t^2 above it, cut at q = Q = 9 m^-1. The cut-off tail is added as a ball of radius
1.2231e-28 Ohm, i.e. Theorem 17.1 with R_Q <= 1.0111715, which was certified separately in exact
rational interval arithmetic (book Part 11, block 443, pass 2). From the enclosures it derives
the R5 resistive optimum (Theorem 9.1) and the R6 complex optimum (Theorem 19.1). Each of the 8
shards (4 separations x 2 conventions for mu0: 4*pi*1e-7 exact, CODATA 2018) is one job of at
most 10 minutes; `verify.py` checks every printed decimal of Tables 6 and 7.

Pre-check (non-rigorous). The same model code run through a double-precision Gauss-Legendre
backend (`mocktest.py`, `mock3.py`) reproduces every printed entry of Tables 6 and 7 to the
printed digits, so a FAIL would indicate a rounding-level issue, not a model mismatch.

Run: copy this folder to `part11/443/` of the Dr repository and `workflow.yml` to
`.github/workflows/part11-443.yml`; dispatch; read artifact `part11-443-verify`.
PASS establishes: every printed decimal of Tables 6 and 7 is correctly rounded for the stated
Galerkin model (Arb ball arithmetic; no libm assumption). It does not certify the physical tower.
