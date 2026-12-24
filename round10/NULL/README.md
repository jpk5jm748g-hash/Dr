# round10/NULL — exact (e,H) certificate margins from the official MMS CDFs

Inputs: the four public MMS FGM Level-2 burst CDFs v4.18.0 of 2015-09-19 07:40:24 (data/, checked by SHA256SUMS).
1. sync.py re-derives, with PyPI cdflib 1.3.16, the synchronised arrays by the rules printed on p. 9231
   (MMS1 grid, zero quality flags, field brackets <= 20 ms, ephemeris brackets <= 60 s, no extrapolation; linear and cubic positions; GSE and GSM).
2. margins.py recomputes, in exact rational arithmetic, for each tetrahedron-internal affine root: beta (boundary lower bound),
   sigma_min(J) lower bound, S upper bound, D^2, and the largest Hessian bound H* that still satisfies Eq. (62) with e = 0.2 nT.
3. verify.py checks: 38306 epochs, 51 internal roots (48 positive, 3 negative index), 28 with min(beta, sigma/S) > 0.2 nT.
Expected run time: about 1 min (single job, timeout 20 min). Copy this folder to round10/NULL and workflow.yml to .github/workflows/round10-NULL.yml.
Local test of the fit stage: python3 sync.py --from-npz mission_fit_arrays_r10.npz t.npz && python3 -I margins.py t.npz t.json
