# round12/041 — Arb-ball enclosure of Table 14 (MicroLED R13, pp. 7602-7603)
slabcert.py encloses, with python-flint acb.integral (rigorous Gauss-Legendre with analytic-continuation error bounds),
the source work on [0,16] (+ the proved tail 9e-54 of Eq. 64), the two-face escape on [0,1], absorption = difference,
escape fraction and NA 0.5 fraction. The branch points kappa=1 are cut out by +-1e-24 and bounded by width x ball sup.
Out-of-real-axis Re(.) is avoided: Pin is holomorphic, Pout uses f(k)*conj(f(conj k)) built from conj(eps1).
Local logic test: python3 -I slabcert.py --float (scipy) gives 0.010763367400 / 0.003081431765 / 0.007681935635 / 0.2862888212.
verify.py: interval width < 1e-12 and agreement with the order-512 row of Table 14 to its 10 displayed digits.
Copy to round12/041, workflow.yml to .github/workflows/round12-041.yml. Expected: a few minutes, one job, timeout 20 min.
